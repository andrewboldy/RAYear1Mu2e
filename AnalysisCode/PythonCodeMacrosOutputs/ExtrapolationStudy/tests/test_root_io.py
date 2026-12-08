#----------------------------------------------------------------------------------
#
# test_root_io.py
#
# Purpose:
#   Write small synthetic analyzer ROOT files and read them through the actual
#   analysis entry points. Cover supported and missing schema metadata, required
#   branches, event consistency, completed-job summaries, and command-line JSON.
#
# Test conventions:
#   The file builder starts from consistent synthetic track/event fixtures and
#   can remove metadata or branches, corrupt one flag, or alter summary totals.
#   Tests exercise reader compatibility rather than ART product serialization
#   or physics performance on a generated sample.
#
# Usage from the package directory:
#   python3 -m unittest discover -s tests -p test_root_io.py -v
#
#   Requires uproot, awkward, and numpy from requirements.txt. The test class is
#   skipped when uproot or awkward is unavailable. ROOT files and JSON outputs
#   live in temporary directories that are removed when each test finishes.
#
#----------------------------------------------------------------------------------

"""Synthetic ROOT I/O tests, independent of ART serialization and real physics."""
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analyze_production_foil_match as reader
from test_tools import event, track


#============================================================================
# Synthetic ROOT File Builder
#============================================================================

@unittest.skipUnless(importlib.util.find_spec('uproot') and importlib.util.find_spec('awkward'),
                     'requires uproot and awkward')
class RootIO(unittest.TestCase):
    def write_file(self, path, version='1', omit=(), summary=True, mismatch=False,
                   corrupt_event=False, omit_summary=()):
        # Import optional dependencies after the class skip condition. The
        # rest of the standard-library test suite can run without ROOT readers.
        import awkward as ak
        import numpy as np
        import uproot

        # Four events cover empty selection, partial matching with unresolved
        # truth, an evaluable nonmatch, and a fully matched selected event.
        rows = [event([]), event([track(saved=2, usable=1), track(status=7)]),
                event([track(saved=0)]), event([track(saved=1)])]
        expected = reader.empty_result()
        for row in rows:
            reader.accumulate_event(row, expected)
        if corrupt_event:
            # Corrupt after computing expected totals to isolate event-flag
            # validation from the independently written summary.
            rows[1]['pft_any_matched'] = 0
        module = 'ProductionFoilTruthRecoMatch'
        with uproot.recreate(path) as f:
            if version is not None:
                # Match the analyzer's TNamed metadata representation, rather
                # than writing a different ROOT string object with the same text.
                named = uproot.models.TNamed.Model_TNamed.empty()
                named._bases = [uproot.models.TObject.Model_TObject.empty()]
                named._members = {'fName': 'schema_version', 'fTitle': version}
                f[module + '/schema_version'] = named
            types, values = {}, {}
            for key in rows[0]:
                if key in omit:
                    continue
                if isinstance(rows[0][key], list):
                    # Explicit variable-length branch types keep empty-event
                    # vectors aligned with populated events in the same TTree.
                    kind = 'float64' if key == 'pft_mc_active_fraction' else 'int64'
                    types[key] = 'var * ' + kind
                    values[key] = ak.Array([r[key] for r in rows])
                else:
                    types[key] = 'int64'
                    values[key] = np.array([r[key] for r in rows], dtype=np.int64)
            f.mktree(module + '/events', types).extend(values)
            if summary:
                # Use report-counter names here, as the C++ summary tree does;
                # these differ from the scalar branch names in the events tree.
                counts = {k: np.array([expected['counts'][k]], dtype=np.uint64)
                          for k in ['events', 'zeroSelected', *reader.SCALAR_COUNTS]
                          if k not in omit_summary}
                if mismatch:
                    counts['matched'][0] += 1
                f.mktree(module + '/summary', {k: 'uint64' for k in counts}).extend(counts)
        return expected

    #========================================================================
    # Schema Compatibility and Event/Branch Validation
    #========================================================================

    def test_round_trip_and_legacy_schema(self):
        # The same event payload must count identically with schema version 1
        # and with legacy missing metadata; only the metadata warning differs.
        with tempfile.TemporaryDirectory() as tmp:
            for version in ('1', None):
                with self.subTest(version=version):
                    path = Path(tmp) / 'synthetic.root'
                    expected = self.write_file(path, version=version)
                    with contextlib.redirect_stderr(io.StringIO()) as err:
                        actual = reader.analyze([path])
                    self.assertEqual(actual['counts'], expected['counts'])
                    self.assertEqual(actual['integrity_issues'], [])
                    self.assertEqual(actual['saved_entry_multiplicity'], {0: 1, 1: 1, 2: 1})
                    self.assertEqual(len(actual['metadata_warnings']), int(version is None))
                    self.assertEqual('schema_version missing' in err.getvalue(), version is None)
                    self.assertEqual(actual['event_categories']['no_selected_tracks_matched'], 1)
                    self.assertEqual(actual['proportions']['no_match_over_selected_events']['denominator'], 3)
                    self.assertEqual(actual['proportions']['no_match_over_all_events']['numerator'], 2)

    def test_schema_and_branch_validation(self):
        # Missing metadata permits compatibility checks, not bypassing them.
        # Explicit unsupported versions and malformed payloads remain errors.
        cases = [
            ({'version': '2'}, 'unsupported schema_version'),
            ({'version': None, 'omit': ('pft_n_saved',)}, 'missing event branches'),
            ({'version': '1', 'omit': ('n_tracks',)}, 'missing event branches'),
            ({'version': None, 'omit_summary': ('anyMatched',)}, 'missing summary branches'),
            ({'version': None, 'corrupt_event': True}, 'Inconsistent event match flags'),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'synthetic.root'
            for options, message in cases:
                with self.subTest(options=options):
                    self.write_file(path, **options)
                    with contextlib.redirect_stderr(io.StringIO()):
                        with self.assertRaisesRegex(ValueError, message):
                            reader.analyze([path])

    #========================================================================
    # Command-Line JSON and Completed-Job Integrity Status
    #========================================================================

    def test_summary_checks_and_cli_json(self):
        # First exercise the full successful CLI path, then require exit code 2
        # for summary mismatches and files lacking a completed-job summary.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'synthetic.root'
            output = Path(tmp) / 'summary.json'
            self.write_file(path, version=None)
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(reader.main([str(path), '--json', str(output)]), 0)
            data = json.loads(output.read_text())
            self.assertEqual(data['event_categories']['with_selected_tracks'], 3)
            self.assertEqual(data['proportions']['no_match_over_selected_events']['numerator'], 1)
            self.assertEqual(data['proportions']['any_match_over_all_events']['denominator'], 4)
            for options, message in [({'mismatch': True}, 'summary mismatch for matched'),
                                     ({'summary': False}, 'no completed-job summary')]:
                with self.subTest(options=options):
                    self.write_file(path, **options)
                    actual = reader.analyze([path])
                    self.assertTrue(any(message in issue for issue in actual['integrity_issues']))
                    with contextlib.redirect_stdout(io.StringIO()):
                        self.assertEqual(reader.main([str(path)]), 2)


if __name__ == '__main__':
    unittest.main()


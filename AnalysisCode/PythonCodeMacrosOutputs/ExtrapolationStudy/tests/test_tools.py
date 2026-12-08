#----------------------------------------------------------------------------------
#
# test_tools.py
#
# Purpose:
#   Validate the Python reader's counting and reporting rules, plus the runner's
#   filename and dry-run behavior, using small synthetic event dictionaries.
#   These tests need only Python's standard library and the two package scripts.
#
# Fixture conventions:
#   track() builds the fields for one reconstructed track. event() transposes
#   those dictionaries into the aligned pft_* vectors and scalar event counters
#   consumed by the real reader. Truth status 0 supports measured counts;
#   unresolved truth uses the same -1 sentinels as the analyzer.
#
# Usage from the package directory:
#   python3 -m unittest discover -s tests -p test_tools.py -v
#
#   Temporary outputs are isolated per test. Runner tests use --dry-run and
#   therefore do not invoke a Mu2e executable or require a configured release.
#
#----------------------------------------------------------------------------------

"""Tests of the actual counting code; no Mu2e/ROOT installation required."""
import contextlib
import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
# Import the source next to tests/ so the suite can run without installation.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_production_foil_match as reader
import run_production_foil_match as runner


#============================================================================
# Synthetic Track and Event Fixtures
#============================================================================

def track(selected=1,status=0,saved=0,usable=0):
    # Keep selection consistent with reconstructed direction. For unresolved
    # truth, replace measurement fields with -1 regardless of saved/usable input.
    t={k:-1 for k in reader.TRACK_FIELDS}
    t.update(selected=selected,reco_pdg=11,direction=1 if selected else -1,
             truth_status=status,production_foil=3 if status==0 else -1,
             n_saved=saved if status==0 else -1,n_inbounds=usable if status==0 else -1,
             n_usable=usable if status==0 else -1,has_saved=int(saved>0) if status==0 else -1,
             has_usable=int(usable>0) if status==0 else -1,n_stored_foil=max(saved,0),
             n_invalid_foil_index=0,mc_step_status=0,n_mc_production_steps=-1,
             birth_source=1,sim_identity_status=0,mc_active_fraction=0.9,track_key=0,input_slot=0)
    return t


def event(tracks):
    # Preserve an event even when tracks is empty. Derive scalars separately
    # from the reader under test so it can check them against the track vectors.
    e=dict(run=7,subrun=2,event=9,n_tracks=len(tracks),n_missing_inputs=0,
           n_duplicate_ptrs=0,assns_available=1)
    for k in reader.TRACK_FIELDS:e['pft_'+k]=[t[k] for t in tracks]
    selected=[t for t in tracks if t['selected']]
    e['n_downstream_electrons']=len(selected)
    e['n_evaluable']=sum(t['truth_status']==0 for t in selected)
    e['n_matched']=sum(t['n_saved']>0 for t in selected)
    e['n_usable_matched']=sum(t['n_usable']>0 for t in selected)
    e['pft_any_matched']=int(e['n_matched']>0)
    e['pft_all_matched']=int(bool(selected) and e['n_matched']==len(selected))
    return e

#============================================================================
# Counting, Denominators, Validation, and Runner Regression Tests
#============================================================================

class Tests(unittest.TestCase):
    def test_filename(self):
        # Optional version tokens and remote paths must preserve input identity;
        # malformed names must be rejected before jobs are submitted.
        self.assertEqual(runner.output_name('/a/mcs.mu2e.Ce.version.001_002.art'),
                         'ext.mu2e.Ce.version.001_002.root')
        self.assertEqual(runner.output_name('root://host//a/mcs.me.test.123.art'),
                         'ext.me.test.123.root')
        for n in ['nts.me.test.123.root','mcs.foo.art','mcs.a..b.art']:
            with self.assertRaises(ValueError):runner.output_name(n)

    def test_counts_unknowns_repeats_and_zero_events(self):
        # One empty event plus one mixed event distinguishes track counts from
        # saved entry multiplicity and keeps unresolved selected truth visible.
        r=reader.empty_result()
        reader.accumulate_event(event([]),r)
        reader.accumulate_event(event([track(saved=3,usable=1),track(saved=0),
                                       track(status=1),track(selected=0,saved=2,usable=2)]),r)
        c=r['counts']
        self.assertEqual([c[k] for k in ['events','tracks','selected','evaluable','matched','usable','zeroSelected']],
                         [2,4,3,2,1,1,1])
        self.assertEqual(r['saved_entry_multiplicity'],{0:1,3:1})
        self.assertEqual(c['allMatched'],0)
        self.assertEqual(r['selected_truth_status'],{0:2,1:1})
        output=io.StringIO()
        with contextlib.redirect_stdout(output):reader.print_report(r)
        self.assertIn('1/3 = 33.3333%',output.getvalue())
        self.assertIn('1/2 = 50.0000%',output.getvalue())

    def test_all_vs_any(self):
        # Raw saved presence is sufficient for the primary all-match flag,
        # even when one matched track has no usable intersection.
        r=reader.empty_result()
        reader.accumulate_event(event([track(saved=1,usable=1),track(saved=2)]),r)
        self.assertEqual(r['counts']['allMatched'],1)
        self.assertEqual(r['counts']['matched_only_unusable'],1)

    def test_empty_denominators(self):
        # An empty selected sample has an undefined track/selected-event ratio.
        r=reader.empty_result();reader.accumulate_event(event([]),r)
        out=io.StringIO()
        with contextlib.redirect_stdout(out):reader.print_report(r)
        self.assertIn('undefined',out.getvalue())

    def test_matching_proportions_and_json(self):
        # Include zero-selected, unselected-only, all-match, partial-match, and
        # no-match events. Unresolved truth blocks all-match without removing
        # the event or track from its selected denominator.
        r = reader.empty_result()
        rows = [
            event([]),
            event([track(selected=0, saved=2)]),
            event([track(saved=1), track(saved=2)]),
            event([track(saved=1), track(status=1)]),
            event([track(saved=0)]),
            event([track(status=7)]),
        ]
        for row in rows:
            reader.accumulate_event(row, r)
        reader.add_proportions(r)
        self.assertEqual(r['event_categories'], {
            'with_selected_tracks': 4,
            'without_selected_tracks': 2,
            'any_selected_track_matched': 2,
            'all_selected_tracks_matched': 1,
            'some_but_not_all_selected_tracks_matched': 1,
            'no_selected_tracks_matched': 2,
        })
        expected = {
            'matched_tracks_over_selected_tracks': (3, 6),
            'matched_tracks_over_evaluable_tracks': (3, 4),
            'any_match_over_selected_events': (2, 4),
            'all_matched_over_selected_events': (1, 4),
            'no_match_over_selected_events': (2, 4),
            'any_match_over_all_events': (2, 6),
            'all_matched_over_all_events': (1, 6),
            'no_match_over_all_events': (4, 6),
        }
        # Exercise the same serialization used by --json.
        data = json.loads(json.dumps(r))
        self.assertEqual(data['event_categories'], r['event_categories'])
        for key, (numerator, denominator) in expected.items():
            self.assertEqual(data['proportions'][key], {
                'numerator': numerator, 'denominator': denominator,
                'fraction': numerator / denominator,
            })
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            reader.print_report(r)
        self.assertIn('No selected tracks matched / events with selected tracks: 2/4', out.getvalue())
        self.assertIn('all processed events (includes events with no selected tracks): 4/6', out.getvalue())

    def test_zero_denominator_records(self):
        # Distinguish no processed events from processed events with no selected
        # tracks. Only the latter has a defined all-event no-match fraction.
        for rows in ([], [event([])]):
            r = reader.empty_result()
            for row in rows:
                reader.accumulate_event(row, r)
            reader.add_proportions(r)
            for entry in r['proportions'].values():
                if entry['denominator'] == 0:
                    self.assertIsNone(entry['fraction'])
            self.assertEqual(r['event_categories']['all_selected_tracks_matched'], 0)
        self.assertEqual(r['proportions']['no_match_over_all_events']['fraction'], 1)

    def test_corrupt_vectors_and_counters(self):
        # Break one invariant at a time so failures prove that the reader checks
        # alignment, independently derived counters, unknowns, and event flags.
        e=event([track()]);e['pft_n_saved']=[]
        with self.assertRaisesRegex(ValueError,'Misaligned'):reader.accumulate_event(e,reader.empty_result())
        e=event([track()]);e['n_matched']=3
        with self.assertRaisesRegex(ValueError,'counter'):reader.accumulate_event(e,reader.empty_result())
        e=event([track(status=7)]);e['pft_n_saved']=[0]
        with self.assertRaisesRegex(ValueError,'Unresolved truth'):reader.accumulate_event(e,reader.empty_result())
        e=event([track(saved=1)]);e['pft_all_matched']=0
        with self.assertRaisesRegex(ValueError,'match flags'):reader.accumulate_event(e,reader.empty_result())

    def test_optional_mc_steps_and_warnings(self):
        # Available zero MC steps is a measured diagnostic. Identity-mismatch
        # counts are retained independently of the primary raw-match count.
        t=track(saved=1);t.update(mc_step_status=1,n_mc_production_steps=0,sim_identity_status=2)
        r=reader.empty_result();reader.accumulate_event(event([t]),r)
        self.assertEqual(r['counts']['mc_steps_zero'],1)
        self.assertEqual(r['counts']['selected_sim_identity_mismatch'],1)

    def test_runner_dry_run_and_collisions(self):
        # Check the printed job without producing files, then reject two source
        # paths that would share one output basename in the selected directory.
        with tempfile.TemporaryDirectory() as d:
            capture=io.StringIO()
            with contextlib.redirect_stdout(capture):
                runner.main(['mcs.me.signal.123.art','--dry-run','--output-dir',d])
            self.assertIn('ext.me.signal.123.root',capture.getvalue())
            self.assertFalse(list(Path(d).iterdir()))
            with contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit):
                runner.main(['/a/mcs.me.signal.123.art','/b/mcs.me.signal.123.art','--dry-run'])

if __name__=='__main__':unittest.main()


"""Tests of the actual counting code; no Mu2e/ROOT installation required."""
import contextlib
import copy
import io
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_production_foil_match as reader
import run_production_foil_match as runner


def track(selected=1,status=0,saved=0,usable=0):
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

class Tests(unittest.TestCase):
    def test_filename(self):
        self.assertEqual(runner.output_name('/a/mcs.mu2e.Ce.version.001_002.art'),
                         'ext.mu2e.Ce.version.001_002.root')
        self.assertEqual(runner.output_name('root://host//a/mcs.me.test.123.art'),
                         'ext.me.test.123.root')
        for n in ['nts.me.test.123.root','mcs.foo.art','mcs.a..b.art']:
            with self.assertRaises(ValueError):runner.output_name(n)

    def test_counts_unknowns_repeats_and_zero_events(self):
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
        r=reader.empty_result()
        reader.accumulate_event(event([track(saved=1,usable=1),track(saved=2)]),r)
        self.assertEqual(r['counts']['allMatched'],1)
        self.assertEqual(r['counts']['matched_only_unusable'],1)

    def test_empty_denominators(self):
        r=reader.empty_result();reader.accumulate_event(event([]),r)
        out=io.StringIO()
        with contextlib.redirect_stdout(out):reader.print_report(r)
        self.assertIn('undefined',out.getvalue())

    def test_corrupt_vectors_and_counters(self):
        e=event([track()]);e['pft_n_saved']=[]
        with self.assertRaisesRegex(ValueError,'Misaligned'):reader.accumulate_event(e,reader.empty_result())
        e=event([track()]);e['n_matched']=3
        with self.assertRaisesRegex(ValueError,'counter'):reader.accumulate_event(e,reader.empty_result())
        e=event([track(status=7)]);e['pft_n_saved']=[0]
        with self.assertRaisesRegex(ValueError,'Unknown truth'):reader.accumulate_event(e,reader.empty_result())

    def test_optional_mc_steps_and_warnings(self):
        t=track(saved=1);t.update(mc_step_status=1,n_mc_production_steps=0,sim_identity_status=2)
        r=reader.empty_result();reader.accumulate_event(event([t]),r)
        self.assertEqual(r['counts']['mc_steps_zero'],1)
        self.assertEqual(r['counts']['selected_sim_identity_mismatch'],1)

    def test_runner_dry_run_and_collisions(self):
        with tempfile.TemporaryDirectory() as d:
            capture=io.StringIO()
            with contextlib.redirect_stdout(capture):
                runner.main(['mcs.me.signal.123.art','--dry-run','--output-dir',d])
            self.assertIn('ext.me.signal.123.root',capture.getvalue())
            self.assertFalse(list(Path(d).iterdir()))
            with contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit):
                runner.main(['/a/mcs.me.signal.123.art','/b/mcs.me.signal.123.art','--dry-run'])

if __name__=='__main__':unittest.main()

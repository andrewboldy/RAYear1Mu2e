"""Synthetic ROOT round-trip test. Skips when uproot/awkward are not installed.
This tests the Python I/O path, not ART serialization or real-data physics.
"""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_production_foil_match as reader
from test_tools import event,track

@unittest.skipUnless(importlib.util.find_spec('uproot') and importlib.util.find_spec('awkward'),
                     'requires uproot and awkward')
class RootIO(unittest.TestCase):
    def test_round_trip(self):
        import awkward as ak
        import numpy as np
        import uproot
        rows=[event([]),event([track(saved=2,usable=1),track(status=7)]),event([track(saved=0)])]
        expected=reader.empty_result()
        for row in rows:reader.accumulate_event(row,expected)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'synthetic.root';module='ProductionFoilTruthRecoMatch'
            with uproot.recreate(path) as f:
                named=uproot.models.TNamed.Model_TNamed.empty()
                named._bases=[uproot.models.TObject.Model_TObject.empty()]
                named._members={'fName':'schema_version','fTitle':'1'}
                f[module+'/schema_version']=named
                types={};values={}
                for key in rows[0]:
                    if isinstance(rows[0][key],list):
                        kind='float64' if key=='pft_mc_active_fraction' else 'int64'
                        types[key]='var * '+kind;values[key]=ak.Array([r[key] for r in rows])
                    else:types[key]='int64';values[key]=np.array([r[key] for r in rows],dtype=np.int64)
                f.mktree(module+'/events',types).extend(values)
                counts={k:np.array([expected['counts'][k]],dtype=np.uint64)
                        for k in ['events','zeroSelected',*reader.SCALAR_COUNTS]}
                f.mktree(module+'/summary',{k:'uint64' for k in counts}).extend(counts)
            actual=reader.analyze([path])
            self.assertEqual(actual['counts'],expected['counts'])
            self.assertEqual(actual['integrity_issues'],[])
            self.assertEqual(actual['saved_entry_multiplicity'],{0:1,2:1})

if __name__=='__main__':unittest.main()

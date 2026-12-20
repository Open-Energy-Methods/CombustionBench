import json,tempfile,unittest
from pathlib import Path
import numpy as np
from combustion_bench.reduced_reconstruction import *
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/"data/mechanisms/gerasimov2023"
class TestReconstruction(unittest.TestCase):
    def test_exact_registry(self):
        r=json.loads((ROOT/"data/benchmarks/d20b_reconstruction_identity.json").read_text())
        rs,old,ds,new,common,g=registered(r,P)
        self.assertEqual(len(common),31);self.assertEqual([len(g[k]) for k in GROUPS],[12,5,22])
        self.assertEqual(len(r["changed_shared_source_blocks"]),11)
        self.assertEqual(set(sum(g.values(),[]))|set(common),set(range(70)))
    def test_exact_blocks(self):
        rs,r,ds,d,common,g=inventory(P)
        with tempfile.TemporaryDirectory() as tmp:
            for branch in BRANCHES:
                p=Path(tmp)/"m.inp";p.write_text(build_chemkin(P,branch))
                s,new=parse_source(p);self.assertEqual(s,ds);self.assertEqual(len(new),70)
                for i,b in enumerate(new):
                    expected=r[common[i]] if branch=="reduced_common" and i in common else d[i]
                    self.assertEqual(b["block"],expected["block"])
    def test_plan(self):
        for b in BRANCHES:
            stages=plan(b);self.assertEqual(len(stages),57)
            endpoints=[tuple(v) for n,v,start,end in stages if end]
            self.assertEqual(len(set(endpoints)),8)
            self.assertEqual(endpoints[0],endpoints[-1])
            self.assertEqual(len([v for v in endpoints if v==anchor(b)]),3)
    def test_multiplier(self):
        g=inventory(P)[-1];v=vector(g,(0,1,.5))
        self.assertEqual(sum(v==0),12);self.assertEqual(sum(v==.5),22);self.assertEqual(sum(v==1),36)
        self.assertEqual(len(set(g["peroxy"])&set(g["core"])),0)
        with self.assertRaises(ValueError):vector(g,(1,1,2))
    def test_rate_budget(self):
        r=dict(z=np.array([0.,1.,2.]),forward=np.array([[1.,-2.,1.]]),reverse=np.zeros((1,3)),species_rates=np.array([[0.,0.,0.],[2.,-4.,2.],[-2.,4.,-2.]]))
        self.assertEqual(rateclosure(r,[(2,0)]),0.)
        np.testing.assert_allclose(budget(r,[(2,0)],0,2),[[0.,-2.,2.,6.]])
    def test_active(self):
        self.assertNotIn("CH3OH",active_species((1,1,1),{"CH3"}))
        self.assertNotIn("C2H6",active_species((1,1,0),{"CH3"}))
        self.assertIn("C2H6",active_species((0,0,1),{"CH3"}))
if __name__=="__main__":unittest.main()

import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scripts.inspect_reduced_methyl_closure import classify,integrate,budget,pinned,digest

class TestReducedMethylClosure(unittest.TestCase):
    def test_classification(self):
        row=dict(signature=json.dumps([[["CH3",1],["O2",1]],[["CH3O",1],["O",1]]]),third_body="")
        species={"CH3","O2","CH3O","O"}
        self.assertEqual(classify(row,species,set()),("missing_signature_existing_participants",[]))
        self.assertEqual(classify(row,species-{"CH3O"},set()),("missing_signature_new_species",["CH3O"]))
        self.assertEqual(classify(row,species,{row["signature"]}),("shared_stoichiometric_signature",[]))
        row["third_body"]="HE";self.assertEqual(classify(row,species,set())[1],["HE"])
    def test_linear_integral(self):
        z=np.array([0.,1.,2.]);np.testing.assert_allclose(integrate(z,np.array([[0,1,2.]]),.5,1.5),[1.])
        with self.assertRaises(ValueError):integrate(z,np.ones((1,3)),-1.,1.)
    def test_signed_budget_and_closure(self):
        z=np.array([0.,1.,2.]);raw=dict(z=z,reaction_indices=np.array([7]),forward=np.array([[1.,-2.,1.]]),reverse=np.array([[0.,0.,0.]]),species_rates=np.array([[0.,0.,0.],[2.,-4.,2.],[-2.,4.,-2.]]))
        roster=[dict(reaction_index=7,reactant_CH3=2,product_CH3=0)]
        a=budget(raw,roster,0,2);np.testing.assert_allclose(a,[[0.,-2.,2.,6.]])
        raw["species_rates"][0,0]=1
        with self.assertRaises(ValueError):budget(raw,roster,0,2)
    def test_pin(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"a";p.write_text("test")
            self.assertEqual(pinned(p,digest(p)),p)
            with self.assertRaises(ValueError):pinned(p,"0"*64)

if __name__=="__main__":unittest.main()

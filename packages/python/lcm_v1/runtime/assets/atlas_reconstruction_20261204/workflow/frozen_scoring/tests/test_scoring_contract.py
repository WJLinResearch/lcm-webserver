import unittest,sys,tempfile
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
from profile_io import save,load
from lcm_score import FrozenSearch

def profile(sid,source='other',n=18,direction=1):
 return dict(id=sid,source=source,target='unknown',summary_only=True,summary={f'PC {30+i}:0':direction*(i+1)/20 for i in range(n)},parents={},mols={},mol_meta={},nq=None,nc=None,qn=[],cn=[],paired=False,quantification='summary_transformed_response',unit='log2FC')
def record(sid,target,source='s',n=18,direction=1):
 return dict(id=sid,target=target,source=source,profile=profile(sid,source,n,direction),genetic_reference=True,admission={'Extended':True},fingerprints={'Extended':['S1']})
class Contract(unittest.TestCase):
 def test_numeric_interchange_preserves_missing_arrays_and_tuple_keys(self):
  x={'a':np.array([1.,np.nan]),('Cer',(24,0)):np.array([2.,3.])}
  with tempfile.TemporaryDirectory() as t:
   p=Path(t)/'x.gz';save(p,x);y=load(p);self.assertEqual(set(x),set(y));self.assertTrue(np.allclose(x['a'],y['a'],equal_nan=True));self.assertEqual(y[('Cer',(24,0))].tolist(),[2.,3.])
 def test_insufficient_support_remains_NA(self):
  z=FrozenSearch([record('r','A',n=14)]).score(profile('q'));a=z['rankings'];self.assertFalse(a[a.method.eq('Species')].scorable.any())
 def test_signed_positive_and_inverse_evidence(self):
  z=FrozenSearch([record('r','A'),record('i','B',direction=-1)]).score(profile('q'));a=z['rankings'];sp=a[a.method.eq('Species')].set_index('reference_target');self.assertTrue(sp.loc['A','positive_evidence']);self.assertFalse(sp.loc['A','inverse_evidence']);self.assertTrue(sp.loc['B','inverse_evidence'])
 def test_rank_fusion_is_never_labelled_biological_inverse(self):
  z=FrozenSearch([record('r','A'),record('i','B',direction=-1)]).score(profile('q'));a=z['rankings'];self.assertFalse(a[a.method.ne('Species')].inverse_evidence.any());self.assertFalse(a[a.method.ne('Species')].positive_evidence.any())
 def test_source_exclusion_is_enforced(self):
  with self.assertRaises(ValueError):FrozenSearch([record('r','A','heldout')]).score(profile('q'),['heldout'])
 def test_extra_identical_clone_does_not_raise_gene_score(self):
  a=FrozenSearch([record('r','A'),record('b','B',direction=-1)]).score(profile('q'))['rankings'];b=FrozenSearch([record('r','A'),record('r2','A'),record('b','B',direction=-1)]).score(profile('q'))['rankings'];a=a[a.method.eq('Species')].set_index('reference_target');b=b[b.method.eq('Species')].set_index('reference_target');self.assertTrue(np.allclose(a.score,b.score,equal_nan=True))
if __name__=='__main__':unittest.main()

import importlib.util, unittest
from pathlib import Path
spec=importlib.util.spec_from_file_location('prepare',Path(__file__).parents[1]/'scripts/prepare_cb024_r1.py')
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
def row(d,pop,sex,lib,rank): return {'donor_id':d,'population_group':pop,'sex':sex,'library_set':[lib],'rank':rank}
class SamplingSelectionTest(unittest.TestCase):
 def test_rank_key_exact(self): self.assertEqual(mod.rank_key('D1'),'5b2d1e0cdad20626452251d45ef437f549b0ff47fea3ec4dc4050154630adc51')
 def test_selection_cycles_strata_and_reserve(self):
  pool=[row('A','P1','female','L1','01'),row('B','P1','female','L1','02'),row('C','P1','male','L2','03'),row('D','P2','female','L3','04')]
  chosen,reserve,keys,skipped=mod.select_country(pool,3)
  self.assertEqual(chosen,['A','C','D']); self.assertEqual(reserve,['B']); self.assertEqual(keys,sorted(keys))
 def test_selection_stops_when_library_sets_exhausted(self):
  pool=[row('A','P1','female','L1','01'),row('B','P1','male','L1','02')]
  chosen,_,_,_=mod.select_country(pool,2); self.assertEqual(chosen,['A'])
if __name__=='__main__': unittest.main()

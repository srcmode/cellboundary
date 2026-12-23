import unittest, numpy as np, sys
from pathlib import Path
from scipy import sparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from cellboundary.experiment import log_normalize, downsample_counts
# Synthetic arrays are used only for software unit tests, never as biological evidence.
class TestExperiment(unittest.TestCase):
    def test_log_normalize(self):
        X=sparse.csr_matrix(np.array([[1.,3.],[0.,4.]])); Y=log_normalize(X)
        self.assertEqual(Y.shape,(2,2)); self.assertTrue(np.all(np.isfinite(Y.data)))
    def test_downsample_not_increase(self):
        X=sparse.csr_matrix(np.array([[10.,5.]])); Y=downsample_counts(X,.5,np.random.default_rng(1))
        self.assertLessEqual(Y.sum(),X.sum())
if __name__=="__main__": unittest.main()

class TestInputValidation(unittest.TestCase):
    def test_select_genes_rejects_non_positive(self):
        from cellboundary.experiment import select_genes
        X=sparse.csr_matrix(np.ones((5,4)))
        for bad in (0,-1,1.5):
            with self.assertRaises(ValueError):
                select_genes(X,bad)
    def test_downsample_rejects_out_of_range_fraction(self):
        X=sparse.csr_matrix(np.array([[10.,5.]]))
        for bad in (-0.1,1.5,float("nan")):
            with self.assertRaises(ValueError):
                downsample_counts(X,bad,np.random.default_rng(1))
    def test_downsample_full_fraction_keeps_counts(self):
        X=sparse.csr_matrix(np.array([[10.,5.]]))
        Y=downsample_counts(X,1,np.random.default_rng(1))
        self.assertEqual(Y.sum(),X.sum())
    def test_log_normalize_rejects_bad_target_and_negative_counts(self):
        X=sparse.csr_matrix(np.array([[1.,3.]]))
        for bad in (0,-100,float("inf")):
            with self.assertRaises(ValueError):
                log_normalize(X,target=bad)
        with self.assertRaises(ValueError):
            log_normalize(sparse.csr_matrix(np.array([[1.,-3.]])))
    def test_centroid_proba_rejects_missing_class_and_bad_inputs(self):
        from cellboundary.experiment import centroid_proba
        Xtr=np.array([[1.,0.],[0.,1.]]); ytr=np.array([0,1]); Xte=np.array([[1.,0.]])
        # A class with no training rows used to yield NaN probabilities silently.
        with self.assertRaises(ValueError):
            centroid_proba(Xtr[:1],ytr[:1],Xte,[0,1])
        with self.assertRaises(ValueError):
            centroid_proba(Xtr,ytr,np.array([[1.,0.,0.]]),[0,1])
        with self.assertRaises(ValueError):
            centroid_proba(Xtr,ytr,np.array([[np.nan,0.]]),[0,1])
        with self.assertRaises(ValueError):
            centroid_proba(Xtr,ytr[:1],Xte,[0,1])
        p=centroid_proba(Xtr,ytr,Xte,[0,1])
        self.assertTrue(np.all(np.isfinite(p))); self.assertAlmostEqual(p.sum(),1.0)

class TestRunCvValidation(unittest.TestCase):
    def _inputs(self):
        rng=np.random.default_rng(0)
        X=sparse.csr_matrix(rng.poisson(2,size=(40,20)).astype(float))
        y=np.array(["a"]*20+["b"]*20)
        config=dict(seed=1,repeats=1,n_splits=2,top_genes=10,logistic_C=1.0,
                    downsample_fractions=[0.5],panel_sizes=[5])
        return X,y,config
    def test_valid_config_still_runs(self):
        from cellboundary.experiment import run_cv
        X,y,config=self._inputs()
        classes,y_idx,oof,results=run_cv(X,y,config)
        self.assertEqual(list(classes),["a","b"])
        self.assertEqual(oof["logistic"].shape,(40,2))
        self.assertEqual(list(results["panel_oof"]),["5"])
    def test_mislabelled_panels_rejected(self):
        from cellboundary.experiment import run_cv
        X,y,config=self._inputs()
        # Panel -1 used to slice genes[:-1] and panel 999 silently truncated,
        # both reported under labels that did not match the genes used.
        for panels in ([-1],[0],[999],[5,5],[2.5],[True]):
            with self.assertRaises(ValueError):
                run_cv(X,y,dict(config,panel_sizes=panels))
    def test_duplicate_and_invalid_fractions_rejected(self):
        from cellboundary.experiment import run_cv
        X,y,config=self._inputs()
        for fractions in ([0.5,0.5],[1.5],[-0.1],[float("nan")],["0.5"]):
            with self.assertRaises(ValueError):
                run_cv(X,y,dict(config,downsample_fractions=fractions))
    def test_invalid_counts_and_labels_rejected(self):
        from cellboundary.experiment import run_cv
        X,y,config=self._inputs()
        for change in (dict(repeats=0),dict(n_splits=1),dict(n_splits=21),
                       dict(top_genes=21),dict(seed=-1),dict(logistic_C=0)):
            with self.assertRaises(ValueError):
                run_cv(X,y,dict(config,**change))
        with self.assertRaises(ValueError):
            run_cv(X,y[:39],config)
        with self.assertRaises(ValueError):
            run_cv(X,np.array(["a"]*40),config)

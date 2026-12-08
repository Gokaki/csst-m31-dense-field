"""Numerical checks of the retained project code; all image inputs are synthetic."""
from pathlib import Path
import sys
import unittest
import hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from make_fixture import make_field
from csst_m31.background import estimate_background
from csst_m31.detection import detect_sources_dao
from csst_m31.psf import build_empirical_psf, select_psf_stars, run_template_photometry, calibrate_zero_point
from csst_m31.wcsfit import fit_refined_wcs, evaluate_wcs
from build_score_optimized_submission import score_gate, minimal, validate
import run_0611ver04_pipeline as v04
from wcs_local_correction_v02 import fit_poly_model, predict_poly, knn_correct

class PipelineChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.image, cls.xy, cls.flux, cls.wcs = make_field()
        cls.reference = pd.DataFrame({"xImage": cls.xy[:,0]+1, "yImage": cls.xy[:,1]+1, "mag":25-2.5*np.log10(cls.flux)})
        cls.background = estimate_background(cls.image, box_size=64)

    def test_background_and_dao_centroids(self):
        self.assertLess(abs(float(np.median(self.background.background))-100.5), 0.5)
        self.assertTrue(np.isfinite(self.background.normalized).all())
        found = detect_sources_dao(self.background.normalized, fwhm=3.06, threshold_sigma=8)
        distances, _ = cKDTree(found[["x","y"]]).query(self.xy)
        self.assertEqual(len(found), len(self.xy))
        self.assertLess(float(distances.max()), 0.15)

    def test_empirical_psf_and_zero_point(self):
        stars = select_psf_stars(self.reference, self.image.shape, cutout_size=31)
        psf, _ = build_empirical_psf(self.background.subtracted, stars)
        self.assertGreater(psf.n_stars, 10)
        self.assertAlmostEqual(float(psf.data.sum()), 1, places=5)
        positions = self.reference.assign(x=self.xy[:,0], y=self.xy[:,1])
        measured = run_template_photometry(self.background.subtracted, self.background.rms, psf.data, positions)
        zp, rms, n, calibrated = calibrate_zero_point(measured)
        self.assertTrue(np.isfinite(zp))
        self.assertGreater(n, 50)
        self.assertLess(rms, 0.08)
        self.assertTrue(np.isfinite(calibrated["mag_psf"]).all())

    def test_wcs_on_held_out_positions(self):
        sky = self.wcs.pixel_to_world(self.xy[:,0], self.xy[:,1])
        fit, _, _, _ = fit_refined_wcs(self.xy[::2], sky[::2], sip_degree=2)
        _, stats = evaluate_wcs(fit, self.xy[1::2], sky[1::2])
        self.assertLess(stats.rms_sep_mas, 1.0)

    def test_polynomial_and_local_residual_math(self):
        xy = self.xy
        target = np.column_stack([2*xy[:,0]+3*xy[:,1], -xy[:,0]+0.5*xy[:,1]])
        model = fit_poly_model(xy[::2], target[::2], degree=2)
        np.testing.assert_allclose(predict_poly(model, xy[1::2]), target[1::2], atol=1e-8)
        correction, density = knn_correct(xy[::2], np.ones((len(xy[::2]),2))*2, xy[1::2], k=8, power=2, radius=None)
        np.testing.assert_allclose(correction, 2, atol=1e-12)
        self.assertTrue((density>0).all())

    def test_ver04_real_detection_and_joint_fit(self):
        x, y, _, _, _ = v04.detect_candidates(self.image, threshold_sigma=12)
        d, _ = cKDTree(np.column_stack([x,y])).query(self.xy)
        self.assertLess(float(d.max()), 1.0)
        yy, xx = np.indices((31,31))
        psf = np.exp(-((xx-15)**2+(yy-15)**2)/(2*1.3**2));psf /= psf.sum()
        xy = np.array([[30.2,31.1],[34.4,31.7]])
        flux = np.array([20000.0,10000.0])
        image = np.zeros((64,64),dtype=np.float32)
        for pos, f in zip(xy,flux,strict=True):v04.add_scaled_psf(image,psf,*pos,f)
        result = v04.fit_local_joint_psf(image,np.ones_like(image)*2,xy,flux,psf,0,cKDTree(xy))
        self.assertTrue(result["success"])
        self.assertLess(abs(result["flux"]/flux[0]-1),0.01)
        self.assertGreater(result["delta_chi2"],0)

    def test_selection_boundaries_and_export(self):
        table = pd.DataFrame({"source_id":["a","b","c","d","e"],"chip":[18]*5,"filter":["NUV"]*5,"xImage":[10.0]*5,"yImage":[12.0]*5,"mag":[20,20.01,19,19,19],"psf_corr":[0.8,0.9,0.79,0.9,0.9],"nearest_neighbor_px":[10,12,12,9.99,12],"reliability_layer":["precision_core","precision_core","precision_core","precision_core","deep_recall"],"ra_v02":[10.68]*5,"dec_v02":[41.27]*5})
        selected = score_gate(table)
        self.assertEqual(selected.source_id.tolist(),["a"])
        out = minimal(selected)
        self.assertEqual(out.source_id.tolist(),["a_score_opt"])
        self.assertTrue(validate(out)["all_required_numeric_finite"])

    @unittest.skipUnless((ROOT / "catalogs/final_submission_score_optimized_v04.csv").is_file(), "Historical catalogue is supplied separately")
    def test_retained_catalog_identity_and_schema(self):
        path = ROOT / "catalogs/final_submission_score_optimized_v04.csv"
        data = path.read_bytes()
        expected = (ROOT / "catalogs/final_submission_score_optimized_v04.sha256").read_text().split()[0]
        self.assertEqual(hashlib.sha256(data).hexdigest(),expected)
        table = pd.read_csv(path)
        self.assertEqual(table.columns.tolist(),["source_id","chip","filter","xImage","yImage","ra","dec","mag"])
        self.assertEqual(len(table),557)
        self.assertEqual(table.source_id.nunique(),557)
        self.assertEqual(set(table["filter"]),{"NUV","u"})
        self.assertTrue(validate(table)["all_required_numeric_finite"])
        self.assertTrue(table.ra.between(0,360,inclusive="left").all())
        self.assertTrue(table.dec.between(-90,90).all())

if __name__ == "__main__":
    unittest.main(verbosity=2)

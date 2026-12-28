"""New correction-only regressions. No replay of the original nine tests."""
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from numpy.testing import assert_allclose
from chianti_tools.rt import chianti_absorber_model, chianti_absorber_levels
from test_m12_13_1_absorber_levels import state, lines


def fixture(root, *, extra=True, internal_bad=False, auto=False):
    base=root/"c/c_2/c_2";base.parent.mkdir(parents=True);(root/"ip").mkdir()
    (root/"VERSION").write_text("11.0.2\n")
    (root/"ip/chianti.ip").write_text("6 2 200000\n-1\n")
    el=[(1,.5,0),(2,1.5,100),(3,2.5,83500)]
    if extra:el.extend([(4,.5,200000),(5,1.5,250000)])
    base.with_suffix(".elvlc").write_text("".join(f"{i:7d}{'fixture':30s}{'':5s}{2:5d}{'P':5s}{j:5.1f}{e:15.3f}{e:15.3f}\n" for i,j,e in el)+"-1\n")
    rad="1 2 1000000 0 0.01\n1 3 1197.605 .24 1e8\n2 3 1199.04 .48 2e8\n"
    col="1 2 .000911 0 1 2 2 1\n0 1\n1 1\n1 3 .76 .24 1 2 2 1\n0 1\n1 1\n2 3 .76 .48 1 2 2 1\n0 1\n1 1\n"
    if extra:
        rad+="1 4 500 .5 1e10\n3 5 600 .2 2e10\n4 5 1900 .1 3e8\n"
        col+="1 4 1.82 .5 1 2 2 1\n0 1\n1 1\n3 5 1.52 .2 1 2 2 1\n0 1\n1 1\n4 5 .45 .1 1 2 2 1\n0 1\n1 1\n"
    if internal_bad:rad+="3 2 1500 0 0\n" # zero-A inverted internal channel, still not threshold-only
    if auto:base.with_suffix(".auto").write_text("1 4 1.0\n-1\n")
    base.with_suffix(".wgfa").write_text(rad+"-1\n")
    base.with_suffix(".scups").write_text(col+"-1\n")
    return {p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob("*") if p.is_file()}


class BoundThresholdCorrection(unittest.TestCase):
    def test_exact_threshold_complement_and_conditional_solution(self):
        with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as e:
            root=Path(d);h=fixture(root);reference=Path(e);hr=fixture(reference,extra=False)
            with patch("chianti_tools.rt._cooling_cache_reference.REFERENCE",{"source_sha256":h}):
                with self.assertRaisesRegex(ValueError,"partial"):chianti_absorber_model(root,6,1)
                cat=chianti_absorber_model(root,6,1,network_policy="bound_threshold")
                self.assertEqual(cat.level_ids,(1,2,3))
                a=cat.network_audit
                self.assertEqual(a["excluded_level_ids"],[4,5])
                self.assertEqual(len(a["excluded_radiative"]),3)
                self.assertEqual(len(a["excluded_collision"]),3)
                self.assertTrue(a["partial_network"])
                self.assertEqual([t.key for t in cat.transitions],[(6,1,1,3),(6,1,2,3)])
                assert_allclose([t.damping_s for t in cat.transitions],[3e8,3e8+.01],rtol=0,atol=1e-6)
                self.assertIn("conditional bound_threshold",cat.provenance)
                st=state();lev=chianti_absorber_levels(st,cat)
                assert_allclose(lev.known_fraction,1.,rtol=2e-12)
                self.assertGreater(lev.fractions[0,1],0)
                self.assertEqual(len(lines(st,lev,trans=cat.transitions)),2)
                a["excluded_level_ids"].clear()
                self.assertEqual(cat.network_audit["excluded_level_ids"],[4,5])
            with patch("chianti_tools.rt._cooling_cache_reference.REFERENCE",{"source_sha256":hr}):
                ref=chianti_absorber_model(reference,6,1)
                r=chianti_absorber_levels(st,ref)
                assert_allclose(lev.fractions,r.fractions,rtol=0,atol=0)
                assert_allclose(cat._model.a,ref._model.a,rtol=0,atol=0)
                for x,y in zip(cat._model.coefficients([1e4]),ref._model.coefficients([1e4])):
                    assert_allclose(x,y,rtol=0,atol=0)

    def test_internal_exclusion_rejected_even_with_zero_A(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);h=fixture(root,internal_bad=True)
            with patch("chianti_tools.rt._cooling_cache_reference.REFERENCE",{"source_sha256":h}):
                with self.assertRaisesRegex(ValueError,"excluded channel within retained"):
                    chianti_absorber_model(root,6,1,network_policy="bound_threshold")

    def test_autoionization_and_unpinned_data_still_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);h=fixture(root,auto=True)
            with patch("chianti_tools.rt._cooling_cache_reference.REFERENCE",{"source_sha256":h}):
                with self.assertRaisesRegex(ValueError,"autoionizing"):
                    chianti_absorber_model(root,6,1,network_policy="bound_threshold")
                (root/"c/c_2/c_2.wgfa").write_text("tampered")
                with self.assertRaisesRegex(ValueError,"unqualified"):
                    chianti_absorber_model(root,6,1,network_policy="bound_threshold")

    def test_unknown_policy_rejected(self):
        with self.assertRaisesRegex(ValueError,"unknown absorber network policy"):
            chianti_absorber_model("unused",6,1,network_policy="any_partial")

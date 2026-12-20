import unittest,math,sys
from pathlib import Path
from types import SimpleNamespace as N
import numpy as np
from chianti_tools.rt import excitation_asymptotics as a,hydrogenic_born as h
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_8k1d5e3c3 as q

class TestAsymptotics(unittest.TestCase):
    def test_all_moments(self):
        for n,l in h.TERMS:
            c,k=a.moments(n,l);r,s=a.reference_moments(n,l)
            self.assertLess(q.rel(c,r),1e-12);self.assertLess(q.rel(k,s),1e-8)
            if l!=1:self.assertGreater(k,0);self.assertEqual(c,0)
    def test_dipole_and_nondipole(self):
        for n,l in h.TERMS:
            r=a.dimensionless_integral(n,l,1e6)
            self.assertLess(q.rel(r,a.formal_limit(n,l,1e6)),2e-6)
    def test_optical_oscillator(self):
        for z in h.Z_LIST:
            for n in range(2,6):
                D,_,_,g,f,slope,C=a.model_parameters('hydrogenic',z,n,1)
                self.assertLess(q.rel(f,a.hydrogen_oscillator(n)),1e-10)
                self.assertLess(q.rel(slope,4*g*f/(D/(h.HARTREE_EV/2))),1e-12)
    def test_helium_weight(self):
        D,_,_,g,f,slope,C=a.model_parameters('helium_like',26,2,1)
        self.assertEqual(g,1);self.assertAlmostEqual(f,2*a.hydrogen_oscillator(2))
        self.assertLess(q.rel(slope,4*f/(D/(h.HARTREE_EV/2))),1e-12)
    def test_no_physical_extrapolation(self):
        for E in (0.,h.E_LIMIT_EV+1,np.nan):
            with self.assertRaises(ValueError):a.asymptotic_sigma('hydrogenic',1,2,1,E)
        with self.assertRaises(ValueError):a.model_parameters('unknown',1,2,1)
        with self.assertRaises(ValueError):a.dimensionless_integral(2,1,1e8)
    def test_published(self):
        r=q.published()
        self.assertEqual(len(r['comparisons']),4)
        self.assertTrue(all(v['H_a_relative']<.003 and v['H_b_relative']<.003 for v in r['comparisons']))
        self.assertEqual([v['n'] for v in r['comparisons'] if v['He_status']=='held_reference_coefficient_discrepancy'],[4])
    def row(self,k=1,gf=.2,high=.4,end=.4,up=2):
        return N(lower=1,upper=up,delta_e_ryd=2.,gf=gf,high_t_limit=high,spline_type=k,scaled_x=np.array([0.,1.]),scaled_y=np.array([.1,end]))
    def test_endpoint_types(self):
        for k in (1,4):
            self.assertEqual(a.scups_endpoint(self.row(k=k))['status'],'allowed_header_consistent')
        for k in (2,3,5,6):
            self.assertIsNone(a.scups_endpoint(self.row(k=k))['bethe_slope_from_gf'])
    def test_endpoint_mismatch(self):
        self.assertEqual(a.scups_endpoint(self.row(high=.5))['status'],'held_allowed_header_mismatch')
        self.assertEqual(a.scups_endpoint(self.row(high=-1))['status'],'held_missing_allowed_limit')
        r=self.row(end=.6);self.assertGreater(a.scups_endpoint(r)['knot_header_relative'],0)
        r.scaled_x=np.array([0.,.9]);self.assertIsNone(a.scups_endpoint(r)['scaled_endpoint'])
    def test_source_term_and_triplet(self):
        rows=[self.row(up=2),self.row(k=3,up=3)]
        terms=[dict(n=2,l=1,multiplicity=1,complete=True,level_ids=[2]),dict(n=2,l=1,multiplicity=3,complete=True,level_ids=[3])]
        out=q.endpoint_records(rows,terms,'helium_like',26)
        self.assertAlmostEqual(out[0]['source_bethe_slope_sum'],.4)
        self.assertIsNone(out[1]['model_bethe_slope'])
        self.assertEqual(out[1]['status'],'held_triplet_exchange_and_mixing')
        with self.assertRaises(ValueError):q.endpoint_records(rows[:1],terms,'helium_like',26)
    def test_formal_report(self):
        out=q.formal();self.assertEqual(len(out),14)
        self.assertTrue(all(x['formal_ratio_nodes'][-1]['relative']<2e-6 for x in out))
    def test_live_scope_identity(self):
        from unittest.mock import patch
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as f:
            root=Path(f);(root/'VERSION').write_text('11.0.2')
            stages=[];reps=[]
            for z,family in ((1,'hydrogenic'),(2,'helium_like')):
                p=root/(str(z)+'.scups');p.write_text('manufactured')
                stages.append(dict(Z=z,family=family,collision_rows=1,files=[dict(path=p.name,status='present',sha256=q.digest(p))]))
                reps.append(dict(live_comparison=[dict(Z=z,terms=[dict(n=2,l=1,complete=True,level_ids=[2])])]))
            inv=dict(live_atomic_inventory=dict(version_sha256=q.digest(root/'VERSION'),stages=stages))
            with patch.object(q,'_diagnostic_scups',return_value=[self.row()]):
                out=q.live(root,inv,*reps);self.assertEqual(len(out),2)
                (root/'1.scups').write_text('changed')
                with self.assertRaises(ValueError):q.live(root,inv,*reps)

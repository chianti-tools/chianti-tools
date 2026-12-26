"""Focused recovery integration tests; no prior scientific campaign replay."""
import csv,json,sys,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from chianti_tools.rt.bhw_atomic_recovery import MixedIron,midpoint_interpolation,cold_forbidden
from chianti_tools.rt.high_temperature_data import load
from chianti_tools.rt.high_temperature_policy import SEAM,LIMIT,logs
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.bhw_pie_emission import CollisionalGroup
from chianti_tools.rt._cooling_cache_reference import REFERENCE
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'examples/bhw_uniform64'))
from atomic_recovery import TargetRecovery
from extended_coverage import Recovery

def manufactured_warm(layout,zero=False):
    t=np.array([1e4,1e9]);shape=(2,layout.nstages)
    c=np.full(shape,1e-10);r=np.full(shape,1e-11);d=np.zeros(shape)
    for a,b in zip(layout.offsets[:-1],layout.offsets[1:]):
        c[:,b-1]=0;r[:,a]=0
    if zero:c[:,layout.stage_index(26,0)]=0
    return ElectronRateTable(layout,t,c,r,d,'manufactured positive endpoint')

def cold_group():
    op=CollisionalGroup.__new__(CollisionalGroup)
    op.n=2;op.bounds=(1e4,1e6);op.logt=np.log10(op.bounds)
    op.g=np.array([2.,4.]);op.A=np.array([[0.,0.],[1.,0.]])
    op.transitions=[(0,1,np.array([1.,1.]),22000.)]
    op.matches=[(0,1,3e-12,{})];op.z=7;op.q=1
    return op

class RecoveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not (ROOT/'atomic/manifests').is_dir():raise unittest.SkipTest('private restored high-T inventory unavailable')
        ab=np.full(len(WARM_LAYOUT.atomic_numbers),1e-4);ab[0]=1.
        cls.model=load(ROOT/'atomic',confirm_private_approximate=True).model(WARM_LAYOUT,ab)

    def test_checked_log_interpolation(self):
        n=np.geomspace(1e4,1e8,9);v=n**-.7
        t=np.geomspace(1e4,1e8,41)
        out,ok,e=midpoint_interpolation(t,n,v)
        self.assertTrue(ok.all());np.testing.assert_allclose(out,t**-.7,rtol=3e-14)
        self.assertLess(e.max(),1e-12)

    def test_failed_midpoint_no_bridge(self):
        n=np.geomspace(1,100,5);v=np.ones(5);v[1]=2.
        out,ok,_=midpoint_interpolation(np.array([.9,2.,20.,101.]),n,v)
        np.testing.assert_array_equal(ok,[False,True])
        self.assertTrue(np.isnan(out[[0,1,3]]).all());self.assertEqual(out[2],1)
        v[3]=np.nan
        self.assertTrue(np.isnan(midpoint_interpolation(np.array([2.,20.]),n,v)[0]).all())

    def test_bad_grid(self):
        with self.assertRaises(ValueError):midpoint_interpolation([1.],[1.,2.,10.],[1.,1.,1.])

    def test_restored_iron_inventory(self):
        m=MixedIron(self.model,manufactured_warm(WARM_LAYOUT))
        self.assertEqual(m.missing,(0,1,2,3,4,5,6,8,9))
        self.assertEqual(len(m.complete),17)
        self.assertIn(25,m.complete)
        a=next(x for x in self.model.ledger if x['Z']==26 and x['lower_charge']==25)
        self.assertEqual(a['DR_source'],'structural_zero_bare_parent')
        self.assertFalse(a['physical_link_qualified'])
        t=np.array([SEAM*1.01,2e9,LIMIT]);f=m.evaluate(t)
        np.testing.assert_allclose(f.sum(1),1,atol=2e-12)
        self.assertTrue(np.isfinite(f).all());self.assertLess(m.max_log_flux_error,5e-10)
        for q in m.complete:
            c,r,*_=logs(t,*self.model.links[26,q])
            np.testing.assert_allclose(np.log(f[:,q+1])-np.log(f[:,q]),c-r,atol=5e-10)
        for q in m.missing:
            np.testing.assert_allclose(f[:,q+1]/f[:,q],10.,rtol=1e-12)

    def test_incomplete_endpoint_and_temperature_fail_closed(self):
        m=MixedIron(self.model,manufactured_warm(WARM_LAYOUT,True))
        self.assertFalse(m.usable)
        with self.assertRaises(ValueError):m.evaluate([2e9])
        m=MixedIron(self.model,manufactured_warm(WARM_LAYOUT))
        for T in (SEAM,LIMIT*1.1,np.nan):
            with self.assertRaises(ValueError):m.evaluate([T])

    def test_cold_actual_temperature(self):
        op=cold_group();t=np.array([500.,1000.,5000.]);ne=np.ones(3)*100;ni=np.ones(3)
        p,ok=cold_forbidden(op,t,ne,ni)
        ref,_=cold_forbidden(op,np.full(3,9999.),ne,ni)
        self.assertTrue(ok.all());self.assertTrue(np.all(p<ref))
        self.assertTrue(np.all(np.diff(p[:,0])>0))
        # Exact two-level solution with frozen effective collision strength.
        from chianti_tools.solver import COLL_COEFF
        up=COLL_COEFF*ne/np.sqrt(t)/2*np.exp(-22000/t)
        down=COLL_COEFF*ne/np.sqrt(t)/4
        np.testing.assert_allclose(p[:,0],3e-12*up/(1+up+down),rtol=2e-13)

    def test_cold_strict_domain_and_zero(self):
        op=cold_group()
        with self.assertRaises(ValueError):cold_forbidden(op,[1e4],[1.],[1.])
        p,ok=cold_forbidden(op,[1.],[1.],[0.])
        self.assertTrue(ok[0,0]);self.assertEqual(p[0,0],0.)

    def test_recovery_no_overlap_and_label(self):
        # Adapter path fixture: strict first row, candidate on second, no
        # interpolation beyond the classical grid on third.
        t=np.array([2e6,3e6,5e8]);n=np.ones(3);vol=np.ones(3)
        model=SimpleNamespace(b=SimpleNamespace(lay=WARM_LAYOUT,ab=np.ones(len(WARM_LAYOUT.atomic_numbers))),
            groups=[],refresh=SimpleNamespace(tables=[SimpleNamespace(label='SiXIV')],ions=[(0,2,14,13,None)]))
        obj=TargetRecovery.__new__(TargetRecovery);obj.model=model
        g=np.geomspace(1e6,1e7,5);obj.targets={'SiXIV':(g,np.ones((5,2))*2)}
        known=np.zeros((3,33),bool);known[0,15:17]=True
        p0=np.zeros((3,33));ok0=np.zeros_like(p0,bool);p0[1:,15:17]=1;ok0[1:,15:17]=True
        obj.last_source=np.zeros_like(ok0);f=np.ones((3,WARM_LAYOUT.nstages))
        with patch.object(Recovery,'evaluate',return_value=(p0,ok0)):
            p,ok,code=obj.evaluate(t,n,n,f,vol,known)
        np.testing.assert_array_equal(code[:,15],[1,4,2])
        np.testing.assert_array_equal(p[:,15],[0.,2.,1.])
        self.assertFalse(np.any(p[known]))

    def test_frozen_references_and_atomic_identity(self):
        p=ROOT/'frozen-references/v0.6.9-M12.9.7/m12_9_7-bhw64-adaptive/selected_line_spectrum.csv'
        q=ROOT/'frozen-references/v0.6.10-M12.10.4/m12_10_4-render/selected_line_spectrum.csv'
        if not p.is_file() or not q.is_file():self.skipTest('private frozen 33-line references unavailable')
        def rows(p):
            with p.open() as s:return list(csv.DictReader(s))
        a,b=rows(p),rows(q)
        self.assertEqual([r['line'] for r in a],[r['line'] for r in b]);self.assertEqual(len(a),33)
        r=json.loads((ROOT/'examples/bhw_uniform64/line_support_recipe.json').read_text())
        for ion in r['xray_ions']:
            if ion['label'] not in ('SiXIV','SXVI','FeXXVI'):continue
            for f in ion['files']:
                if f['path'].endswith(('.elvlc','.wgfa')):
                    self.assertEqual(f['sha256'],REFERENCE['source_sha256'][f['path']])
            self.assertEqual(len(ion['components']),2)
            self.assertTrue(any(f['path'].endswith('.reclvl') and f['status']=='present' for f in ion['files']))

if __name__=='__main__':unittest.main()

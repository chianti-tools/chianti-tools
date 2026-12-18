import unittest,copy
import numpy as np
from chianti_tools.rt import bhw_hybrid_emission as h
from chianti_tools.rt.state import IonLayout

def grid():
    n=8;e=np.array([np.arange(3)]*3,float);ids=np.arange(n)
    pv=np.tile([.4,.1,.4,.05,.05],(n,1))
    cv=np.full(n,.3);rv=np.full(n,.1);cnt=np.ones(n,int)
    g=dict(ids=ids,edges_cm=e,band_names=h.BANDS,phase_volume_cm3=pv,cie_volume_cm3=cv,residual_volume_cm3=rv,
           cie_count=cnt,warm_ff_power=np.full((n,3),2.),cie_ff_power=np.full((n,3),3.),residual_HHe_ff_power=np.full((n,3),7.))
    m=dict(ids=ids,edges_cm=e,band_edges_eV=[[1.5,3.1],[3.1,13.6],[100,10000]],native_cie_count=cnt,
           native_cie_volume_cm3=cv,known_bare_metal_power_erg_s=np.full((n,3),5.),
           bare_q2_em_cm3_1=np.ones(n),unsupported_partial_q2_em_cm3_1=np.ones(n)*2)
    return g,m

def line_model():
    # Manufactured D2-style data: 18 distinct components, two held.
    ions=[];inv=[];accept=[]
    for z in (6,7,8,10,12,14):
        label=f'ion{z}';m=3;hold=z==14
        comps=[dict(label=f'{label}_{j}',wavelength_A=10.) for j in range(m)]
        nodes=[];interval=[]
        if not hold:
            for t,c in [(1e6,1.),(1e7,10.),(1e8,100.)]:
                nodes.append(dict(T_K=t,status='computed_finite_bound_model',coefficient_erg_cm3_s=[c]*3,density_enabled=[True,True,False]))
            for x,y in zip(nodes[:-1],nodes[1:]):
                interval.append(dict(lo_K=x['T_K'],hi_K=y['T_K'],midpoint_test_pass=[True,False,False]))
        b=None if hold else [1e6,1e8]
        ions.append(dict(label=label,components=comps,candidate_bounds_K=b,nodes=nodes,intervals=interval))
        inv.append(dict(label=label,Z=z,charge=z-1))
        accept.append(dict(ion=label,components=m,temperature_policy_K=b,nodes=3,enabled_nodes_per_component=[3,3,0],passed_midpoint_intervals_per_component=[2,0,0]))
    return h.D2Lines(dict(ions=ions,atomic_inventory=dict(ions=inv)),dict(ions=accept,counts=dict(identified_components=18)))

class Tests(unittest.TestCase):
    def test_continuum_no_double_count(self):
        g,m=grid();r=h.assemble_continuum(g,m)
        np.testing.assert_allclose(r['known_power_erg_s'],10)
        np.testing.assert_allclose(r['known_volume_cm3'],.7)
        np.testing.assert_allclose(r['conditional_power_erg_s'],17)
        np.testing.assert_allclose(r['conditional_volume_cm3'],.8)
    def test_drift(self):
        g,m=grid();m['native_cie_volume_cm3']=np.ones(8)
        with self.assertRaises(ValueError):h.assemble_continuum(g,m)
    def test_phase_overlap(self):
        g,m=grid();g['phase_volume_cm3'][:,0]+=.1
        with self.assertRaises(ValueError):h.assemble_continuum(g,m)
    def test_power_without_support(self):
        g,m=grid();m['bare_q2_em_cm3_1']=np.zeros(8)
        with self.assertRaises(ValueError):h.assemble_continuum(g,m)
    def test_masks_and_diagnostic(self):
        m=line_model();t=np.array([1e6,np.sqrt(1e6*1e7),1e7,1e8,1e9,1e7]);ne=np.array([1,1,1,1,1,101.])
        c,s=m.evaluate(t,ne)
        np.testing.assert_array_equal(s[:,0],[1,2,1,1,0,0])
        np.testing.assert_array_equal(s[:,1],[1,0,1,1,0,0])
        self.assertTrue(np.all(s[:,2]==0) and np.all(s[:,-3:]==0))
        self.assertAlmostEqual(c[1,0],np.sqrt(10))
    def test_charge_weight(self):
        m=line_model();lay=IonLayout((1,6,7,8,10,12,14));f=np.zeros((1,lay.nstages))
        f[0,lay.stage_index(1,1)]=1
        for z in lay.atomic_numbers[1:]:f[0,lay.stage_index(z,z-1)]=1
        p,s=m.power([1e7],[2.],[3.],f,[4.],lay,[1.,.1,.1,.1,.1,.1,.1])
        self.assertAlmostEqual(p[0,0],24.)
        f[0,lay.stage_index(6,5)]=0;f[0,lay.stage_index(6,6)]=1
        p,s=m.power([1e7],[2.],[3.],f,[4.],lay,[1.,.1,.1,.1,.1,.1,.1])
        self.assertEqual(p[0,0],0)
        self.assertEqual(s[0,0],1)
    def test_projection_orientation_and_units(self):
        g,m=grid();p=np.arange(8,dtype=float);v=np.ones(8)
        r=h.maps(p,v,g['edges_cm'],1)
        for ax in r.values():self.assertAlmostEqual(np.nansum(ax['intrinsic_intensity'])*4*np.pi,p.sum())
        np.testing.assert_array_equal(r['x']['slice_value'],[[4,6],[5,7]])
    def test_zero_vs_missing(self):
        g,m=grid();p=np.zeros(8);v=np.zeros(8);v[0]=1
        r=h.maps(p,v,g['edges_cm'],0)
        self.assertEqual(r['x']['slice_value'][0,0],0)
        self.assertTrue(np.isnan(r['x']['slice_value'][1,1]))
    def test_geometry(self):
        g,m=grid();g['ids'][0]=1
        with self.assertRaises(ValueError):h.assemble_continuum(g,m)
if __name__=='__main__':unittest.main()

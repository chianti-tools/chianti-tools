"""Only new D2 tests; all rates in this file are manufactured."""
import numpy as np
import unittest
from chianti_tools import io
from chianti_tools.rt import bhw_xray_lines as x

def level(i,conf,term,j,e):
    return io.Level(i,conf,term,int(term[0]),term[1],j,2*j+1,e,e,e)

def col(a,b,k=2,y=(1.,1.,1.),c=2.,knots=(0.,.5,1.)):
    return io.CollisionTransition(a,b,1.,1.,1.,k,c,np.array(knots),np.array(y),"scups")

def rad(a,b,A,w=2.):
    return io.RadiativeTransition(a,b,w,1.,A)

def fixture(cascade=True):
    levels=[level(1,"1s","2S",.5,0),level(2,"2p","2P",.5,1e7),level(3,"2p","2P",1.5,1.01e7)]
    r=[rad(1,2,4.,2.1),rad(1,3,8.,2.),rad(1,2,1.,0.)]
    c=[col(1,2),col(1,3)]
    if cascade:
        levels.append(level(4,"3d","2D",1.5,2e7))
        r += [rad(2,4,3.),rad(3,4,1.)];c.append(col(1,4))
    comps=x.identify("FeXXVI",levels,r)
    return x.BoundCascade(levels,r,c,comps,3e7),levels,r,c,comps

class Tests(unittest.TestCase):
    def test_components(self):
        m,*_=fixture()
        assert [c.label for c in m.components]==["FeXXVI_Lyalpha1","FeXXVI_Lyalpha2"]
        assert m.audit["two_photon_rows"]==1

    def test_he_identification(self):
        lv=[level(1,"1s2","1S",0,0)]
        for i,(_,conf,term,j) in enumerate(x.HE_COMPONENTS,2):lv.append(level(i,conf,term,j,i*1e7))
        assert [c.label for c in x.identify("FeXXV",lv,[rad(1,i,1.) for i in range(2,6)])]==["FeXXV_w","FeXXV_x","FeXXV_y","FeXXV_z"]

    def test_ambiguous_line(self):
        _,lv,r,_,_=fixture()
        with self.assertRaises(ValueError):x.identify("FeXXVI",lv,r+[r[0]])

    def test_two_level_and_two_photon(self):
        m,*_=fixture(False);t=1e7;C=m.collision_matrix(t)
        out=m.cascade(C)
        assert np.allclose(out,[C[0,2]*x.HC_A/2.,C[0,1]*.8*x.HC_A/2.1])
        assert np.allclose(m.stationary(C,0.)[0],out,rtol=1e-12,atol=0)

    def test_cascades_and_truncation(self):
        m,*_=fixture();C=m.collision_matrix(1e7)
        expected=np.array([(C[0,2]+.25*C[0,3])*x.HC_A/2.,
                           (C[0,1]+.75*C[0,3])*.8*x.HC_A/2.1])
        np.testing.assert_allclose(m.cascade(C),expected,rtol=1e-13)
        np.testing.assert_allclose(m.stationary(C,0.)[0],expected,rtol=1e-13)
        assert np.all(m.cascade(C,{1,2})<expected)

    def test_finite_density_scalar_balance(self):
        m,*_=fixture(False);C=m.collision_matrix(1e7)
        ne=1e7
        r=np.array([ne*C[0,i]/(m.out[i]+ne*C[i,0]) for i in (1,2)])
        p=r/(1+r.sum())
        val,res=m.stationary(C,ne)
        np.testing.assert_allclose(val,p[::-1]*m.photon/ne,rtol=1e-12)
        assert res<1e-12

    def test_detailed_balance(self):
        m,*_=fixture();t=1e7;C=m.collision_matrix(t)
        for a,b in m.pairs:
            np.testing.assert_allclose(C[a,b]/C[b,a],m.g[b]/m.g[a]*np.exp(-(m.energy[b]-m.energy[a])/(x.K*t)),rtol=1e-13)

    def test_scaling(self):
        for k in range(1,7):
            r=col(1,2,k);t=1e7;u=x.K*t/x.RYD_ERG
            expected={1:np.log(u+np.e),2:1.,3:1/(u+1),4:np.log(u+2),5:1/u,6:10.}[k]
            np.testing.assert_allclose(x.effective_strength(r,t),expected,rtol=1e-13)

    def test_no_clamp_or_negative(self):
        with self.assertRaises(ValueError):x.effective_strength(col(1,2,knots=(0.,.1,.2)),1e8)
        with self.assertRaises(ValueError):x.effective_strength(col(1,2,y=(-1.,-1.,-1.)),1e7)

    def test_exclude_auto_and_above_limit(self):
        m,lv,r,c,comps=fixture()
        lv += [level(5,"auto","2P",.5,2.5e7),level(6,"above","2P",.5,4e7)]
        n=x.BoundCascade(lv,r+[rad(1,5,20.),rad(1,6,30.)],c+[col(1,5),col(1,6)],comps,3e7,{5})
        assert n.audit["excluded_level_ids"]==[5,6]
        np.testing.assert_array_equal(n.cascade(n.collision_matrix(1e7)),m.cascade(m.collision_matrix(1e7)))

    def test_trap_rejected(self):
        _,lv,r,c,comps=fixture()
        with self.assertRaises(ValueError):x.BoundCascade(lv,r[:-2],c,comps,3e7)

    def test_domain_and_masks(self):
        m,*_=fixture()
        v=m.evaluate("FeXXVI",[1e7,1e9,1e7],[0.,0.,101.])
        assert np.isfinite(v[0]).all() and np.isnan(v[1:]).all()
        assert np.isnan(m.evaluate("SXVI",1e7,1.)).all()
        assert np.isnan(m.evaluate("SiXIV",1e8,1.)).all()
        assert x.temperature_bounds("FeXXV")[1]<3e8
        with self.assertRaises(ValueError):m.evaluate("FeXXVI",1e7,-1.)

    def test_duplicate_collision_rejected(self):
        _,lv,r,c,comps=fixture()
        with self.assertRaises(ValueError):x.BoundCascade(lv,r,c+[c[0]],comps,3e7)

    def test_independent_scalar_reference(self):
        # The qualifier is invoked under its own path on the workstation.
        import sys
        from pathlib import Path
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/rt"))
        import qualify_m12_8k1d2 as q
        m,*_=fixture()
        np.testing.assert_allclose(m.collision_matrix(1e7),q.scalar_rates(m,1e7),rtol=1e-12,atol=0)

    def test_underflow_is_not_supported(self):
        m,*_=fixture()
        assert np.isnan(m.evaluate("SiXIV",1.1e4,0.)).all()

if __name__=="__main__": unittest.main()

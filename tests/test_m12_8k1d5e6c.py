import unittest
import numpy as np
from scipy.optimize import linprog
from chianti_tools.rt.hot_charge_closure import close
from chianti_tools.rt.extended_hot_cie import RateLink
from chianti_tools.rt.state import IonLayout

Z=(1,2,6,7,8,10,12,14,16,26)
T=2.e9
def link(z,q,c=2.,r=3.,enabled=True,interp=True,limit=100.):
    return RateLink(z,q,[1e9,3e9],[c,c],[r,r],
                    np.array([enabled,enabled]),np.array([enabled and interp]),
                    'manufactured total rates, not atomic evidence',density_limit_cm3=limit)

def matrix(z, rates):
    M=np.zeros((z+1,z+1))
    for q,(c,r) in enumerate(rates):
        M[q,q]-=c; M[q+1,q]+=c
        M[q+1,q+1]-=r; M[q,q+1]+=r
    M[-1,:]=1
    return np.linalg.solve(M,np.r_[np.zeros(z),1.])

class Tests(unittest.TestCase):
    def test_full_h(self):
        r=close(IonLayout((1,)),[1],[T],[3],[link(1,0)])
        np.testing.assert_allclose(r.fractions,[[.6,.4]])
        np.testing.assert_allclose([r.ne_cm3,r.ne_lower_cm3,r.ne_upper_cm3],1.2)
    def test_ten_element_matrix(self):
        ab=np.r_[1,np.full(9,.001)]
        links=[]; expected=[]
        for z in Z:
            rates=[(1+(q%4),2+(q%3)) for q in range(z)]
            links.extend(link(z,q,c,r) for q,(c,r) in enumerate(rates))
            expected.extend(matrix(z,rates))
        a=close(IonLayout(Z),ab,[T],[2],links)
        np.testing.assert_allclose(a.fractions[0],expected,rtol=1e-7,atol=1e-14)
        assert a.element_supported.all()
    def test_partial_component_bounds(self):
        r=close(IonLayout((1,2)),[1,.1],[T],[2],[link(1,0),link(2,1,4,1)])
        assert np.isnan(r.ne_cm3[0]) and np.isnan(r.fractions[0,2:]).all()
        np.testing.assert_allclose(r.mean_charge_lower,[[.4,0.]])
        np.testing.assert_allclose(r.mean_charge_upper,[[.4,1.8]])
        np.testing.assert_allclose([r.ne_lower_cm3,r.ne_upper_cm3],[[.8],[1.16]])
    def test_partial_LP(self):
        z=6; known={0:(2.,3.),2:(5.,1.),3:(7.,2.),5:(1.,4.)}
        M=np.zeros((len(known)+1,z+1));M[0,:]=1
        for i,(q,(c,r)) in enumerate(known.items(),1):M[i,q]=c;M[i,q+1]=-r
        b=np.r_[1.,np.zeros(len(known))]
        p=close(IonLayout((1,z)),[1,.01],[T],[1],[link(1,0)]+[link(z,q,c,r) for q,(c,r) in known.items()])
        for sign,result in ((1,p.mean_charge_lower[0,1]),(-1,p.mean_charge_upper[0,1])):
            lp=linprog(sign*np.arange(z+1),A_eq=M,b_eq=b,bounds=(0,None),method='highs')
            assert lp.success
            np.testing.assert_allclose(result,sign*lp.fun,atol=1e-12)
    def test_no_rate(self):
        r=close(IonLayout(Z),np.r_[1,np.full(9,.01)],[T],[1],[])
        assert np.isnan(r.fractions).all() and np.isnan(r.ne_cm3).all() and not r.element_supported.any()
        np.testing.assert_array_equal(r.mean_charge_upper[0],Z)
        np.testing.assert_array_equal(r.component_count[0],np.asarray(Z)+1)
        assert r.ne_lower_cm3[0]==0
    def test_boundaries(self):
        p=close(IonLayout((1,)),[1],[1e9,1.1e9,3e9,3.1e9],[1]*4,[link(1,0)])
        np.testing.assert_array_equal(p.element_supported[:,0],[False,True,True,False])
        assert np.isnan(p.ne_lower_cm3[0]) and np.isnan(p.ne_cm3[-1])
    def test_density_conservative(self):
        p=close(IonLayout((1,)),[1],[T,T],[100,101],[link(1,0)])
        np.testing.assert_array_equal(p.element_supported[:,0],[True,False])
    def test_disabled_interval(self):
        p=close(IonLayout((1,)),[1],[T,3e9],[1,1],[link(1,0,interp=False)])
        np.testing.assert_array_equal(p.element_supported[:,0],[False,True])
    def test_extreme_logs(self):
        p=close(IonLayout((1,2)),[1,.1],[T],[1],[link(1,0,1e300,1e-300),link(2,0,1e-300,1e300),link(2,1,1e300,1e-300)])
        assert np.isfinite(p.log_fractions).all() and p.max_log_balance_residual<5e-10
        assert p.element_supported.all()
    def test_no_partial_as_link(self):
        with self.assertRaises(ValueError):close(IonLayout((1,)),[1],[T],[1],[dict(Z=1,q=0,partial_cm3_s=1.)])
    def test_bad_inputs(self):
        for rates in ([link(1,0)]*2,[link(2,0)]):
            with self.assertRaises(ValueError):close(IonLayout((1,)),[1],[T],[1],rates)
        with self.assertRaises(ValueError):close(IonLayout((1,)),[1],[T],[0],[])
    def test_zero_abundance_not_promoted(self):
        p=close(IonLayout((1,2)),[1,0],[T],[1],[link(1,0)])
        assert np.isnan(p.ne_cm3[0]) and p.ne_lower_cm3[0]==p.ne_upper_cm3[0]
    def test_scale_and_immutability(self):
        t=np.array([T,T]);n=np.array([1.,5.]);p=close(IonLayout((1,)),[1],t,n,[link(1,0)])
        np.testing.assert_allclose(p.ne_cm3,[.4,2])
        np.testing.assert_array_equal(n,[1,5])
        np.testing.assert_array_equal(t,[T,T])

if __name__=='__main__':unittest.main()

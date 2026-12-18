import unittest,math
import numpy as np
from scipy.integrate import quad
from chianti_tools.rt import hydrogenic_hot as h,hydrogenic_recombination as rr,hydrogenic_cascade as c,hydrogenic_radiative as rad

class Tests(unittest.TestCase):
    def test_milne_constant(self):
        for z in (1,2):
            for n,l in ((1,0),(3,2)):
                t=3e7;I=rr.binding_erg(z,n);kt=rr.K*t;sig=1e-18
                exact=2*(2*l+1)*math.sqrt(2/math.pi)/(rad.C_CM_S**2*(rr.ME*kt)**1.5)*sig/z**2*kt*(I*I+2*I*kt+2*kt*kt)
                self.assertAlmostEqual(h.rate(z,n,l,t,[[0,math.log(sig)],[30,math.log(sig)]])/exact,1,places=11)
    def test_no_extrapolation(self):
        for t in (1e7-1,h.THI+1,float('nan')):
            with self.assertRaises(ValueError):h.rate(1,1,0,t,[[0,-40],[30,-50]])
        with self.assertRaises(ValueError):h.rate(1,1,0,1e8,[[0,-40],[1,-50]])
    def test_endpoint(self):
        tab=np.column_stack((np.linspace(0,30,151),-40-3*np.linspace(0,30,151)))
        self.assertAlmostEqual(h.rate(1,1,0,1e7,tab)/rr.level_rate(1,1,0,1e7,tab),1,places=12)
    def test_impact_quadrature_balance(self):
        for z in (1,2):
            for n in range(2,6):
                t=2e7;delta=c.photon_energy_erg(z,n,1)/(rr.K*t)
                integ=quad(lambda x:math.exp(-x)*math.log1p(x/delta),0,80,epsabs=1e-11)[0]
                up,dn=h.impact_pair(z,n,t)
                self.assertAlmostEqual(up/(h.C*h.bethe_limit(z,n)*integ*math.exp(-delta)/(2*math.sqrt(t))),1,places=10)
                self.assertAlmostEqual(up/dn,3*math.exp(-delta),places=12)
    def test_dipole_oscillator(self):
        self.assertAlmostEqual(h.oscillator(2),0.41619671798,places=10)
        for n in range(2,6):
            # Atomic units, reduced-mass-independent oscillator strength.
            x=rad.radial_dipole(n,1,1,0)
            self.assertAlmostEqual(h.oscillator(n)/((1-1/n**2)*x*x/3),1,places=10)
    def test_masks(self):
        r=dict(T_K=[1e7,h.THI],coefficient=[1.,.1],node_enabled=[True,True],interval_enabled=[True],process='RR')
        t=[1e6,1e7,2e7,h.THI,1e9,np.nan]
        v,s=h.series_eval(r,t);np.testing.assert_array_equal(s,[0,0,2,1,0,0])
        r['process']='impact';self.assertTrue(np.isnan(h.series_eval(r,t)[0]).all())
        np.testing.assert_array_equal(h.series_eval(r,t,diagnostic=True)[1],[0,0,4,3,0,0])
        r['interval_enabled']=[False];self.assertEqual(h.series_eval(r,t,diagnostic=True)[1][2],0)
if __name__=='__main__':unittest.main()

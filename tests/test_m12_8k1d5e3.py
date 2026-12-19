import unittest
import numpy as np
from chianti_tools.rt import bhw_xray_relativistic as x

class TestRelativisticCandidate(unittest.TestCase):
    def test_realistic_scale_manufactured_grid(self):
        e=np.geomspace(6.7,2000,25);f=np.sort(np.r_[e,np.sqrt(e[:-1]*e[1:])])
        s=lambda e:1e-20*(1+np.log(e/6.7))/e
        for T in (2.965e8,5e8,1e9):
            q=x.rate_pair(dict(energy_keV=e,sigma_cm2=s(e)),dict(energy_keV=f,sigma_cm2=s(f)),T,e[0])
            self.assertLess(q['momentum_relative'],1e-8)
            self.assertLess(q['grid_relative'],.02)
            self.assertFalse(q['complete_rate'])
    def test_momentum_constant(self):
        e=np.geomspace(2,1500,30);s=np.full_like(e,2e-20)
        from chianti_tools.rt.bhw_xray_high_temperature import juttner_partial_rate
        for T in (1e8,1e9):
            v=juttner_partial_rate(e,s,T,e[0])['partial_rate_cm3_s']
            self.assertAlmostEqual(x.independent_rate(e,s,T)/v,1,places=9)
    def test_grid_rejects_nonnested(self):
        with self.assertRaises(ValueError):x.rate_pair(dict(energy_keV=[1,2],sigma_cm2=[1,1]),dict(energy_keV=[1,1.5,3],sigma_cm2=[1,1,1]),1e9,1)
    def test_tail_bound(self):
        from chianti_tools.rt.bhw_xray_high_temperature import juttner_partial_rate
        e=np.array([100.,300.,1000.,5000.])
        tail=x.conditional_tail_bound(100,1e9,1e-20,0)
        v=juttner_partial_rate(e,np.full_like(e,1e-20),1e9,100)['partial_rate_cm3_s']
        self.assertGreater(tail,v)
        self.assertLess(x.conditional_tail_bound(1000,1e9,1e-20,0),tail)
    def test_tail_negative(self):
        with self.assertRaises(ValueError):x.conditional_tail_bound(100,1e9,-1,0)
    def model(self):
        l=[dict(id=str(i),energy_keV=e) for i,e in enumerate([0,2.,5.])]
        a=[dict(upper='1',lower='0',A_s_1=1.,kind='line'),dict(upper='2',lower='1',A_s_1=3.,kind='line'),dict(upper='2',lower='0',A_s_1=1.,kind='two_photon')]
        return l,a,{'target':dict(upper='1',lower='0')}
    def test_branch_energy(self):
        c=x.Cascade(*self.model());v=c.evaluate([0,2,4])
        self.assertAlmostEqual(v['line_erg_cm3_s']['target']/x.KEV_ERG,10.)
        self.assertAlmostEqual(v['total_radiated_erg_cm3_s']/x.KEV_ERG,24.)
        self.assertLess(v['cascade_relative'],1e-12)
    def test_unclosed(self):
        l,a,c=self.model()
        with self.assertRaises(ValueError):x.Cascade(l,a[:1],c)
    def test_two_photon_not_line(self):
        l,a,c=self.model()
        with self.assertRaises(ValueError):x.Cascade(l,a,{'bad':dict(upper='2',lower='0')})
    def test_duplicate_branch(self):
        l,a,c=self.model()
        with self.assertRaises(ValueError):x.Cascade(l,a+[a[0]],c)
    def test_negative_rate(self):
        with self.assertRaises(ValueError):x.Cascade(*self.model()).evaluate([0,-1,1])
    def test_no_inverted_energies(self):
        l,a,c=self.model()
        with self.assertRaises(ValueError):x.Cascade(l,a+[dict(upper='0',lower='2',A_s_1=1,kind='line')],c)

    def test_classical_constant_truncated(self):
        e=np.array([1.,1000.]);s=np.array([2e-20,2e-20]);T=1e9
        a,b=e/(x.K_KEV*T)
        expected=2/np.sqrt(np.pi)*x.C*np.sqrt(2*x.K_KEV*T/x.MC2_KEV)*s[0]*((1+a)*np.exp(-a)-(1+b)*np.exp(-b))
        self.assertAlmostEqual(x.classical_partial_rate(e,s,T)/expected,1,places=10)
    def test_candidate_model_path_manufactured(self):
        import sys
        from pathlib import Path
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
        try:
            from qualify_m12_8k1d5e3 import evaluate_model
        finally:sys.path.pop(0)
        e=np.geomspace(6.7,2000,25);f=np.sort(np.r_[e,np.sqrt(e[:-1]*e[1:])])
        model=dict(levels=[dict(id='g',energy_keV=0),dict(id='u',energy_keV=6.7,term='test',two_J=2,mapping_reference='manufactured')],
            radiative=[dict(upper='u',lower='g',A_s_1=1,kind='line')],components={'FeXXV_w':dict(upper='u',lower='g')},
            excitation=[dict(upper='u',coarse=dict(energy_keV=e,sigma_cm2=np.full_like(e,1e-20)),
                fine=dict(energy_keV=f,sigma_cm2=np.full_like(f,1e-20)))])
        ref=dict(components=[dict(label='FeXXV_w',wavelength_A=12.398419843320026/6.7)],
            points=[dict(T_K=1e9,coefficient_erg_cm3_s=[1e-20])],midpoints=[])
        v=evaluate_model(model,ref)[0]
        self.assertGreater(v['partial_coefficients']['FeXXV_w'],0)
        self.assertIsNone(v['conditional_tail_line_upper'])
        self.assertLess(v['max_momentum_relative'],1e-8)

if __name__=='__main__':unittest.main()

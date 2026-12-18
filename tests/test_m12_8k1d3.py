import tempfile,unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import bhw_hot_metal_ff as ff
from chianti_tools.rt.state import IonLayout

def tables(root,z,g=1.):
    p=Path(root)/f'gauntff_merged_Z{z:02d}.dat'
    q=Path(root)/f'gauntff_freqint_Z{z:02d}.dat'
    p.write_text(f'20140510\n81 146\n-6\n-16\n.2\n{z}\n'+((' '.join([str(g)]*81)+'\n')*146))
    q.write_text(f'20141008\n161\n-6\n.1\n{z}\n'+''.join(f'{x:.1f} {g}\n' for x in np.linspace(-6,10,161)))
    return p,q

class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.models=[]
        for z in ff.CHARGES:
            tables(cls.tmp.name,z,1+z/10)
            cls.models.append(ff.ChargeGaunt(cls.tmp.name,z))
        cls.coeff=ff.MetalCoefficients(cls.models,129)
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def state(self):
        lay=IonLayout((1,2)+ff.CHARGES);ab=np.array([1,.08]+[.001]*8)
        f=np.zeros((2,lay.nstages))
        for z in lay.atomic_numbers:
            f[0,lay.stage_index(z,z)]=1
            f[1,lay.stage_index(z,z if z<=2 else z-1)]=1
        q=np.concatenate([np.arange(z+1) for z in lay.atomic_numbers])
        nh=np.array([2.,3.]);ne=nh*(f@(q*np.repeat(ab,[z+1 for z in lay.atomic_numbers])))
        return [np.array([2e8,3e8]),nh,ne,f,np.array([5.,6.]),lay,ab]
    def test_analytic_coefficients(self):
        t=np.array([1e8,2.345e8,1e9])
        c=self.coeff.coefficient(t)
        for i,z in enumerate(ff.CHARGES):
            for j,b in enumerate(ff.BANDS):
                lo,hi=np.array(b[1:])[:,None]/(ff.K_EV*t)
                exact=ff.FF_CONSTANT*np.sqrt(t)*z*z*(1+z/10)*np.exp(-lo)*(-np.expm1(lo-hi))
                np.testing.assert_allclose(c[:,i,j],exact,rtol=2e-5)
    def test_partition(self):
        t=3e8;m=self.models[-1]
        a=m.band(np.array([t]),('a',100,1000))[0]
        b=m.band(np.array([t]),('b',1000,10000))[0]
        self.assertAlmostEqual((a+b)/m.band(np.array([t]),ff.BANDS[-1])[0],1,places=12)
    def test_bare_and_partial(self):
        s=self.state();p,b,u=ff.metal_components(self.coeff,*s)
        self.assertTrue((p[0]>0).all() and (p[1]==0).all())
        self.assertTrue((b[0]>0).all() and (b[1]==0).all())
        self.assertTrue((u[0]==0).all() and (u[1]>0).all())
        np.testing.assert_allclose(b[0],s[1][0]*s[2][0]*s[4][0]*s[6][2:]*np.array(ff.CHARGES)**2)
        np.testing.assert_allclose(u[1],s[1][1]*s[2][1]*s[4][1]*s[6][2:]*(np.array(ff.CHARGES)-1)**2)
        np.testing.assert_allclose(p[0],self.coeff.coefficient(s[0])[0]*s[1][0]*s[2][0]*s[4][0]*s[6][2:,None])
    def test_hhe_exclusion(self):
        s=self.state();lay=s[5]
        for z in ff.CHARGES:
            s[3][:,lay.offsets[lay.atomic_numbers.index(z)]:lay.offsets[lay.atomic_numbers.index(z)+1]]=0
            s[3][:,lay.stage_index(z,0)]=1
        s[2]=s[1]*(1+2*s[6][1])
        for a in ff.metal_components(self.coeff,*s):self.assertTrue((a==0).all())
    def test_no_warm_or_residual(self):
        for t in (1e8,1e7,1e9+1,float('nan')):
            s=self.state();s[0][0]=t
            with self.assertRaises(ValueError):ff.metal_components(self.coeff,*s)
    def test_ne_closure(self):
        s=self.state();s[2]*=1.1
        with self.assertRaises(ValueError):ff.metal_components(self.coeff,*s)
    def test_fraction_closure(self):
        s=self.state();s[3][0]*=.9
        with self.assertRaises(ValueError):ff.metal_components(self.coeff,*s)
    def test_wrong_charge(self):
        with tempfile.TemporaryDirectory() as d:
            p,q=tables(d,6);p.write_text(p.read_text().replace('\n6\n','\n7\n',1))
            with self.assertRaises(ValueError):ff.ChargeGaunt(d,6)
    def test_invalid_values(self):
        with tempfile.TemporaryDirectory() as d:
            tables(d,6,-1)
            with self.assertRaises(ValueError):ff.ChargeGaunt(d,6)
    def test_wrong_integrated_reference(self):
        with tempfile.TemporaryDirectory() as d:
            p,q=tables(d,6)
            q.write_text(q.read_text().replace(' 1.0\n',' 2.0\n'))
            self.assertGreater(ff.ChargeGaunt(d,6).bolometric_error(),.1)
    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):self.coeff.coefficient([1e7])
    def test_duplicate_table(self):
        with tempfile.TemporaryDirectory() as d:
            tables(d,6);sub=Path(d)/'duplicate';sub.mkdir();tables(sub,6)
            with self.assertRaises(ValueError):ff.ChargeGaunt(d,6)

if __name__=='__main__':unittest.main()

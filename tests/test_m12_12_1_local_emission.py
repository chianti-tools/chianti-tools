"""Focused M12.12.1 tests; no earlier scientific campaign rerun."""
import unittest,json,tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.local_emission import LocalState,evaluate_lines,line_ledger,continuum_ledger
from chianti_tools.rt.bhw_pie_emission import FreeFreeBands,FF_CONSTANT,K_EV
from chianti_tools.rt.sed import HC_EV_A

ROOT=Path(__file__).resolve().parents[1]
META=json.loads((ROOT/'examples/bhw_uniform64/reference_inputs.json').read_text())['physical_input_metadata']
NAMES=META['line_names'];WAVE=META['wavelength_A']

def state(t=(2e4,1e9),ne=None,vol=(2.,3.),mass=None,ids=(4,9)):
    p=PlasmaState(IonLayout((1,2)),t,[2.,3.],[1.,.1],
                  [[.5,.5,0.,.2,.8],[0.,1.,0.,0.,1.]])
    if ne is None:ne=np.array([1.36,3.6])
    return LocalState(np.asarray(ids),p,vol,ne,2e-24,mass)

class Model:
    names=NAMES
    def evaluate(self,t,nh,ne,f,vol,hot):
        # Manufactured coefficients, correct explicit local density scale; no atomic-data claim.
        base=(nh*ne*vol)[:,None]*np.arange(1,34)[None,:]
        known=np.ones(base.shape,bool);known[:,18]=False;known[:,23]=False
        base[~known]=0.
        rr=np.stack([base[:,9:15]*.25,base[:,9:15]*.75],axis=-1)
        return dict(power=base,known=known,hydrogenic_power=rr,hydrogenic_status=np.ones(rr.shape,int),
          high_rr_power=np.zeros((len(t),6)),high_rr_status=np.zeros((len(t),6),int),
          legacy_status=np.ones((len(t),9),int),xray_status=np.ones((len(t),18),int))
class Recovery:
    def evaluate(self,t,nh,ne,f,vol,known):
        p=np.zeros(known.shape);ok=np.zeros(known.shape,bool);ok[:,18]=True
        p[:,18]=vol*nh*ne*19
        return p,ok,np.where(known,1,np.where(ok,4,0)).astype(np.uint8)
class FF:
    bands=(("optical",1.5,3.1),("UV",3.1,13.6),("Xray",100.,10000.))
    def evaluate(self,t,ne,charge):
        # Manufactured band-integrated coefficients; stage charge-squared weighting.
        val=ne*(charge@np.arange(charge.shape[1])**2)
        return val[:,None]*np.array([[1.,2.,3.]]),np.tile([1,4,1],(len(t),1))
class Gates(unittest.TestCase):
    def test_analytic_stationary_hydrogen_from_photo_balance(self):
        from chianti_tools.rt.coupled import reaction_residual
        nh=np.array([1.,10.]);gamma=np.array([1e-12,2e-12]);alpha=2e-13
        # Solve Gamma(1-x)=alpha*nH*x^2 without a numerical ionization replay.
        x=2*gamma/(gamma+np.sqrt(gamma**2+4*alpha*nh*gamma))
        f=np.column_stack((1-x,x));ne=nh*x
        p=PlasmaState(IonLayout((1,)),[1e4,2e4],nh,[1.],f)
        zeros=np.zeros_like(f);empty=np.empty((2,0))
        residual=reaction_residual(p,ne,zeros,np.tile([0.,alpha],(2,1)),
            np.column_stack((gamma,np.zeros(2))),(),empty,(),empty)
        self.assertLess(residual.max(),2e-15)
        s=LocalState(np.array([1,2]),p,[1.,2.],ne,1.67e-24)
        l=evaluate_lines(s,Model(),Recovery(),NAMES,WAVE)
        continuum_ledger(s,FF(),l)
        np.testing.assert_array_equal(s.plasma.fractions,f)

    def test_local_mass_charge(self):
        s=state(mass=np.array([4.,9.])*2e-24)
        np.testing.assert_allclose(s.mass_g,[8e-24,18e-24])
        np.testing.assert_allclose(s.charge_density_cm3@np.arange(3),s.electron_density_cm3)
        self.assertFalse(s.ion_density_cm3.flags.writeable)
        for kw in ({'ne':[1.3,3.6]},{'mass':[1.,2.]},{'ids':[4,4]},{'vol':[0.,1.]}):
            with self.assertRaises(ValueError):state(**kw)
    def test_33_known_and_missing(self):
        s=state();l=evaluate_lines(s,Model(),Recovery(),NAMES,WAVE)
        self.assertEqual(l['line_power_erg_s'].shape,(2,33))
        self.assertTrue(np.all(l['line_code'][:,18]==4))
        self.assertTrue(np.all(l['line_code'][:,23]==0))
        np.testing.assert_allclose(l['line_power_erg_s'][:,18],s.plasma.hydrogen_density_cm3*s.electron_density_cm3*s.volume_cm3*19)
        np.testing.assert_allclose(l['power_by_path'].sum(1),l['line_power_erg_s'].sum(0))
        np.testing.assert_allclose(l['volume_by_path'].sum(1),5.)
    def test_mixed_channels_no_overlap(self):
        class Bad(Model):
            def evaluate(self,*a,**kw):
                d=super().evaluate(*a,**kw);d['high_rr_status'][:]=1;return d
        with self.assertRaisesRegex(ValueError,'RR exclusivity'):evaluate_lines(state(),Bad(),Recovery(),NAMES,WAVE)
        class Overlap(Recovery):
            def evaluate(self,*a):
                p,ok,c=super().evaluate(*a);ok[:,0]=True;return p,ok,c
        with self.assertRaisesRegex(ValueError,'exclusive'):evaluate_lines(state(),Model(),Overlap(),NAMES,WAVE)
    def test_band_energy_no_double_count(self):
        s=state();l=evaluate_lines(s,Model(),Recovery(),NAMES,WAVE);f=continuum_ledger(s,FF(),l)
        np.testing.assert_array_equal(f['free_free_code'],[[1,2,1],[0,0,0]])
        self.assertTrue(np.all(f['free_free_power_erg_s'][1]==0))
        np.testing.assert_allclose(f['known_total_power_erg_s'],f['known_combined_band_power_erg_s'].sum(1)+f['line_outside_bands_erg_s'])
        np.testing.assert_allclose(l['line_photons_s']*HC_EV_A*1.602176634e-12/np.asarray(WAVE),l['line_power_erg_s'])
        self.assertTrue(np.all(f['line_outside_bands_erg_s']>=0))
    def test_invalid_line_and_band_support(self):
        s=state();l=evaluate_lines(s,Model(),Recovery(),NAMES,WAVE)
        p=l['line_power_erg_s'].copy();p[:,23]=1
        with self.assertRaises(ValueError):line_ledger(s,NAMES,WAVE,p,l['line_code'])
        with self.assertRaises(ValueError):line_ledger(s,NAMES[:-1]+[NAMES[0]],WAVE,p,l['line_code'])
        class Bad(FF):bands=(('a',1,3),('b',2,4))
        with self.assertRaises(ValueError):continuum_ledger(s,Bad(),l)
    def test_actual_freefree_kernel_constant_gaunt_fixture(self):
        # Synthetic constant Gaunt table: quadrature must recover closed integral,
        # using the accepted existing FreeFreeBands implementation.
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'gffgu.dat'
            with path.open('w') as f:
                f.write('# fixture\n'*5)
                for u in np.logspace(-4,4,81):
                    for g in np.logspace(-4,4,41):f.write(f'{g:.16e} {u:.16e} 1\n')
            ff=FreeFreeBands(path,bands=(('test',1.,2.),))
            s=state(t=(2e4,2e4));l=evaluate_lines(s,Model(),Recovery(),NAMES,WAVE)
            v=continuum_ledger(s,ff,l)
            kt=K_EV*s.plasma.temperature_K
            expected=FF_CONSTANT*np.sqrt(s.plasma.temperature_K)*s.electron_density_cm3*(s.charge_density_cm3@np.arange(3)**2)*s.volume_cm3*(np.exp(-1/kt)-np.exp(-2/kt))
            np.testing.assert_allclose(v['free_free_power_erg_s'][:,0],expected,rtol=2e-12)
            np.testing.assert_array_equal(v['free_free_code'],1)

if __name__=='__main__':unittest.main()

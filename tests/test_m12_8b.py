"""Independent manufactured adapter tests only; no Cloudy run."""
import math
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np
from chianti_tools.rt.reference_models import planned_cases, ReferenceCase
from chianti_tools.rt.cloudy_onezone import deck, rows, read_zone, audit_continuum, validate_cloudy_version, validate_cloudy_log, cloudy_search_path, species_labels, group_reference_spectrum
from chianti_tools.rt.sed import RYD_EV

class TestCloudyAdapter(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=Path(self.tmp.name)
        self.cases=planned_cases()
    def tearDown(self):self.tmp.cleanup()
    def put(self,name,text):(self.root/name).write_text(text)
    def test_cloudy_local_sed_search(self):
        case=self.root/'case';data=self.root/'data'
        case.mkdir();data.mkdir();(case/'shape.sed').write_text('1 1\n2 .5\n')
        old=os.environ.get('CLOUDY_DATA_PATH')
        self.assertEqual(cloudy_search_path(case,data),os.pathsep.join(map(str,(case.resolve(),data.resolve()))))
        self.assertEqual(os.environ.get('CLOUDY_DATA_PATH'),old)
        self.assertFalse((data/'shape.sed').exists())
    def test_cloudy_missing_or_ambiguous_sed_rejected(self):
        case=self.root/'case';data=self.root/'data'
        case.mkdir();data.mkdir()
        with self.assertRaisesRegex(ValueError,'missing local'):cloudy_search_path(case,data)
        (case/'shape.sed').write_text('1 1\n2 .5\n')
        (data/'SED').mkdir();(data/'SED'/'shape.sed').write_text('unrelated')
        with self.assertRaisesRegex(ValueError,'ambiguous'):cloudy_search_path(case,data)
    def test_stable_release_gate(self):
        for v in ("25.00", "23.01"):
            self.assertEqual(validate_cloudy_version(v),v)
        for v in ("24.00","25.00_rc1","25.00.1","23.00","25.01",""):
            with self.assertRaises(ValueError):validate_cloudy_version(v)
    def test_actual_release_banner(self):
        for v in ("25.00","23.01"):
            log=f"   Cloudy {v}   \n   www.nublado.org\nWarning example\n[Stop in maincl, Cloudy exited OK]"
            self.assertEqual(validate_cloudy_log(log,v),["Warning example"])
        for log in ("Cloudy 23.01\nCloudy exited OK",
                    "Cloudy 25.00_rc1\nCloudy exited OK",
                    "Cloudy 25.00\nCloudy 23.01\nCloudy exited OK",
                    "Cloudy 25.00\nPROBLEM test\nCloudy exited OK",
                    "Cloudy 25.00\n",
                    "title Cloudy 25.00\nCloudy exited OK"):
            with self.assertRaises(ValueError):validate_cloudy_log(log,"25.00")
    def test_c25_zero_incident_advisory_retained(self):
        msg="81536 cells in the incident continuum have zero intensity.  Problems???"
        log=f"Cloudy 25.00\n {msg}\n Caution: first iteration\nCloudy exited OK"
        self.assertEqual(validate_cloudy_log(log,"25.00"),[msg,"Caution: first iteration"])
    def test_c25_advisory_does_not_mask_errors(self):
        msg="81536 cells in the incident continuum have zero intensity.  Problems???"
        for extra in ("PROBLEM bad rate", "DISASTER input", "ABORT run",
                      "convergence failure", "failed to converge"):
            with self.assertRaisesRegex(ValueError,"problem/convergence marker"):
                validate_cloudy_log(f"Cloudy 25.00\n{msg}\n{extra}\nCloudy exited OK","25.00")
        with self.assertRaises(ValueError):
            validate_cloudy_log(f"Cloudy 25.00\n{msg} ABORT\nCloudy exited OK","25.00")
        with self.assertRaises(ValueError):
            validate_cloudy_log(f"Cloudy 25.00\n{msg}","25.00")
        with self.assertRaises(ValueError):
            validate_cloudy_log(f"Cloudy 23.01\n{msg}\nCloudy exited OK","23.01")
    def test_decks(self):
        for c in self.cases:
            for col in (c.column_cm2,c.column_cm2/10):
                inp,shape,loss=deck(c,col)
                self.assertIn('stop zone 1',inp)
                self.assertIn('no molecules',inp)
                self.assertTrue(inp.endswith('save species densities "species.dat" last no hash\n'+
                                             ''.join(f'"{x}"\n' for x in species_labels(c))+'end of species\n'))
                self.assertNotIn('extrapolate',shape)
                self.assertEqual('constant temperature' in inp,c.mode=='fixed_T')
                self.assertIn(f'set dr {math.log10(col/c.n_H):.16g}',inp)
                self.assertLessEqual(max(loss.values()),1e-12)
                a=np.array([[float(x) for x in l.split()] for l in shape.splitlines()])
                np.testing.assert_array_equal(a[:,0],c.spectrum.energy_eV[:len(a)]/RYD_EV)
                self.assertTrue(np.all(a[:,1]>0))
    def test_abundances(self):
        inp,_,_=deck(self.cases[0],1e10)
        self.assertIn('element helium off',inp)
        inp,_,_=deck(self.cases[1],1e10)
        self.assertIn('element helium abundance -1',inp)
        self.assertIn('element carbon off',inp)
    def test_normal_groups_unchanged(self):
        from chianti_tools.rt.energy import EnergyGrid
        s=self.cases[2].spectrum
        g=EnergyGrid.logarithmic(s.energy_eV[0],s.energy_eV[-1],64)
        old=g.bin(s);new,d=group_reference_spectrum(g,s)
        np.testing.assert_array_equal(old.luminosity_erg_s,new.luminosity_erg_s)
        np.testing.assert_array_equal(old.photon_rate_s,new.photon_rate_s)
        self.assertEqual(d['omitted_nonempty_group_indices'],[])
    def test_underflow_reference_groups(self):
        from chianti_tools.rt.energy import EnergyGrid
        from chianti_tools.rt.spectral import PhotoCrossSections
        from chianti_tools.rt.cooling_table import WARM_LAYOUT
        s=self.cases[0].spectrum
        t=PhotoCrossSections(Path(__file__).resolve().parents[1]/'atomic').thresholds(WARM_LAYOUT,model='subshell')
        g=EnergyGrid.logarithmic(s.energy_eV[0],s.energy_eV[-1],2048,thresholds_eV=t)
        new,d=group_reference_spectrum(g,s)
        self.assertTrue(d['omitted_nonempty_group_indices'])
        self.assertLessEqual(d['energy_fraction_upper_bound'],1e-12)
        self.assertLessEqual(d['photon_fraction_upper_bound'],1e-12)
        self.assertAlmostEqual(new.luminosity_erg_s.sum()/s.bolometric_luminosity(),1,places=12)
        self.assertAlmostEqual(new.photon_rate_s.sum()/s.photon_rate(),1,places=12)
    def test_underflow_non_negligible_rejected(self):
        from chianti_tools.rt.energy import EnergyGrid
        from chianti_tools.rt.sed import SED
        g=EnergyGrid([1.,2.]);s=SED([1.,2.],[1e-310,1e-310])
        with self.assertRaisesRegex(ValueError,'nonnegligible'):group_reference_spectrum(g,s)
    def test_unregistered(self):
        with self.assertRaises(ValueError):deck(self.cases[0],1e12)
        with self.assertRaises(ValueError):deck(self.cases[0],1e10,.7)
    def test_numeric_prefix(self):
        self.put('a','#depth\n1 2 3 extra words\n')
        np.testing.assert_array_equal(rows(self.root/'a',3,'depth',3),[[1,2,3]])
    def test_header_required(self):
        self.put('a','#wrong\n1 2 3\n')
        with self.assertRaises(ValueError):rows(self.root/'a',3,'depth',3)
    def test_bad_numeric(self):
        self.put('a','#depth\n1 NaN 3\n')
        with self.assertRaises(ValueError):rows(self.root/'a',3,'depth',3)
    def zone_fixture(self):
        self.put('overview.dat','#depth Te Htot hden eden\n5e7 1e4 100 100 90\n')
        self.put('cooling.dat','#depth Te Htot Ctot\n5e7 1e4 1e-20 2e-20 Fe II\n')
        self.put('radius.dat','#NZONE radius depth dr\n1 1e20 5e7 1e8\n')
        self.put('ion_H.dat','#depth H H+\n5e7 10 90 0\n')
        self.put('species.dat','#depth densities\tH\tH+\n5e7 1.00000e+01 9.00000e+01\n')
    def test_zone(self):
        self.zone_fixture();z,d=read_zone(self.cases[0],self.root,1e10)
        np.testing.assert_allclose(z.fractions['H'],[.1,.9])
        self.assertAlmostEqual(d['charge_residual_per_H'],0)
    def test_bad_density(self):
        self.zone_fixture();self.put('species.dat','#depth densities H H+\n5e7 5.00000e+00 9.00000e+01\n')
        with self.assertRaisesRegex(ValueError,'abundance closure'):read_zone(self.cases[0],self.root,1e10)
    def test_bad_charge(self):
        self.zone_fixture();self.put('species.dat','#depth densities H H+\n5e7 2.00000e+01 8.00000e+01\n')
        with self.assertRaisesRegex(ValueError,'charge closure'):read_zone(self.cases[0],self.root,1e10)
    def test_coarse_rounding_does_not_control_closure(self):
        self.zone_fixture();self.put('ion_H.dat','#depth H H+\n5e7 9.8 90\n')
        z,d=read_zone(self.cases[0],self.root,1e10)
        self.assertAlmostEqual(d['coarse_element_abundance_closure']['H'],-.002)
        self.assertAlmostEqual(d['abundance_closure']['H'],0)
        np.testing.assert_allclose(z.fractions['H'],[.1,.9])
    def test_species_wrong_order_rejected(self):
        self.zone_fixture();self.put('species.dat','#depth densities H+ H\n5e7 9.00000e+01 1.00000e+01\n')
        with self.assertRaisesRegex(ValueError,'header/order'):read_zone(self.cases[0],self.root,1e10)
    def test_species_low_precision_rejected(self):
        self.zone_fixture();self.put('species.dat','#depth densities H H+\n5e7 1.00e+01 9.00e+01\n')
        with self.assertRaisesRegex(ValueError,'required precision'):read_zone(self.cases[0],self.root,1e10)
    def test_species_missing_stage_rejected(self):
        self.zone_fixture();self.put('species.dat','#depth densities H H+\n5e7 1.00000e+01\n')
        with self.assertRaisesRegex(ValueError,'complete species'):read_zone(self.cases[0],self.root,1e10)
    def test_bad_column(self):
        self.zone_fixture()
        with self.assertRaisesRegex(ValueError,'column'):read_zone(self.cases[0],self.root,1e9)
    def test_multiple_zones(self):
        self.zone_fixture()
        with (self.root/'overview.dat').open('a') as f:f.write('5e7 1e4 100 100 90\n')
        with self.assertRaisesRegex(ValueError,'exactly one'):read_zone(self.cases[0],self.root,1e10)
    def continuum_fixture(self,scale=1.,trans=1.,extra=False):
        c=self.cases[2]; s=c.spectrum
        # Exactly aligned support and common band with extra exterior bins.
        edge=np.r_[s.energy_eV[0]*.9,np.geomspace(*s.energy_eV[[0,-1]],2049),s.energy_eV[-1]*1.1]
        e=(edge[1:]+edge[:-1])/2; dw=np.diff(edge)
        y=s.evaluate(e)*e*scale
        b=np.c_[e/RYD_EV,e/RYD_EV,dw/RYD_EV]
        if extra:b=np.vstack([b,[b[-1,0]*2,b[-1,0]*2,b[-1,2]]])
        np.savetxt(self.root/'bins.dat',b,header='Cont bin Anu/Ryd Anu/Ryd d(anu)/Ryd')
        np.savetxt(self.root/'continuum.dat',np.c_[e/RYD_EV,y,y*trans],header='energy incident transmitted')
        return c
    def test_continuum(self):
        c=self.continuum_fixture(extra=True);r=audit_continuum(c,self.root)
        self.assertLess(r['energy_L1'],1e-4);self.assertEqual(r['trailing_check_bin'],1)
    def test_continuum_flux_mismatch(self):
        c=self.continuum_fixture(scale=1.02)
        with self.assertRaisesRegex(ValueError,'spectrum mismatch'):audit_continuum(c,self.root)
    def test_attenuation(self):
        c=self.continuum_fixture(trans=.95)
        with self.assertRaisesRegex(ValueError,'not optically thin'):audit_continuum(c,self.root)
    def test_misaligned_bins(self):
        c=self.continuum_fixture()
        b=np.loadtxt(self.root/'bins.dat');b[5,0]*=1.01
        np.savetxt(self.root/'bins.dat',b,header='Cont bin Ryd')
        with self.assertRaisesRegex(ValueError,'grid mismatch'):audit_continuum(c,self.root)
if __name__=='__main__':unittest.main()

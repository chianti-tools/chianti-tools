"""Manufactured M12.8c adapter tests, no XSTAR run."""
from pathlib import Path
import tempfile
import unittest
import numpy as np
from chianti_tools.rt.reference_models import planned_cases, moments, Zone, ReferenceCase, normalize
from chianti_tools.rt.sed import SED, EV_ERG
from chianti_tools.rt.xstar_onezone import (
    XDEF,shape,parameters,parameter_args,check_par_file,reported_version,input_audit,triad,resolve_heasoft_installation,native_geometry,abundance_audit
)

class TestXstarOnezone(unittest.TestCase):
    def setUp(self):self.cases=planned_cases()
    def test_shapes(self):
        for case in self.cases:
            text,bound=shape(case); lines=text.splitlines()
            self.assertEqual(int(lines[0]),len(lines)-1)
            a=np.array([list(map(float,x.split())) for x in lines[1:]])
            self.assertTrue(np.all(np.diff(a[:,0])>0) and np.all(a[:,1]>0))
            self.assertEqual(a[:,0][2],case.spectrum.energy_eV[0])
            self.assertEqual(a[:,0][-3],case.spectrum.energy_eV[-1])
            self.assertLessEqual(max(bound.values()),.001)
    def test_fixed_temperature_charge_neutrality(self):
        for c in self.cases:
            p=parameters(c,c.column_cm2)
            self.assertEqual(p['niter'],-99 if c.mode=='fixed_T' else 99)
            self.assertEqual(p['lcpres'],0)
            self.assertEqual(p['spectun'],0)
            self.assertEqual(p['spectrum'],'file')
            self.assertEqual(p['density'],c.n_H)
            self.assertEqual(p['temperature'],(c.temperature_K or 2e4)/1e4)
            self.assertAlmostEqual(10**p['rlogxi'],moments(c.spectrum,c.n_H)['xi_erg_cm_s'])
    def test_full_abundance_vector(self):
        for c in self.cases:
            p=parameters(c,c.column_cm2)
            for s,base in XDEF.items():
                self.assertAlmostEqual(p[s.lower()+'abund']*base,c.abundance[s],places=15)
    def test_invalid_column_or_resolution(self):
        with self.assertRaises(ValueError):parameters(self.cases[0],123.)
        with self.assertRaises(ValueError):parameters(self.cases[0],1e10,ncn2=123)
    def test_par_gate(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'xstar.par';f.write_text('temperature,r,h,1,0,99,"T"\nniter,i,h,0,-99,99,"iter"\n')
            check_par_file(f,{'temperature':1.,'niter':-99})
            with self.assertRaisesRegex(ValueError,'lacks'):check_par_file(f,{'feabund':0.})
    def test_heasoft_component_symlinks(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);headas=root/'headas';component=root/'ftools'
            for base in (headas,component):
                for name in ('bin','refdata','syspfiles'):(base/name).mkdir(parents=True)
            exe=component/'bin'/'xstar';exe.write_text('fixture');exe.chmod(0o755)
            par=component/'syspfiles'/'xstar.par';par.write_text('fixture')
            (headas/'bin'/'xstar').symlink_to(exe)
            (headas/'syspfiles'/'xstar.par').symlink_to(par)
            a=resolve_heasoft_installation(headas,headas/'bin'/'xstar',headas/'refdata',headas/'syspfiles'/'xstar.par')
            self.assertEqual(a['resolved']['executable'],str(exe))
            self.assertEqual(a['resolved']['parameter_template'],str(par))
            self.assertEqual(a['entrypoints']['executable'],str(headas/'bin'/'xstar'))
            self.assertEqual(resolve_heasoft_installation(headas,exe,headas/'refdata',par)['resolved'],a['resolved'])
    def test_reject_alternate_installation(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);headas=root/'headas';headas.mkdir()
            for name in ('bin','refdata','syspfiles'):(headas/name).mkdir()
            exe=headas/'bin'/'xstar';exe.write_text('native');exe.chmod(0o755)
            par=headas/'syspfiles'/'xstar.par';par.write_text('native')
            other=root/'xstar';other.write_text('other');other.chmod(0o755)
            with self.assertRaisesRegex(ValueError,'executable entrypoint'):
                resolve_heasoft_installation(headas,other,headas/'refdata',par)
            with self.assertRaisesRegex(ValueError,'data entrypoint'):
                resolve_heasoft_installation(headas,exe,root,par)
            alt=root/'xstar.par';alt.write_text('other')
            with self.assertRaisesRegex(ValueError,'parameter_template entrypoint'):
                resolve_heasoft_installation(headas,exe,headas/'refdata',alt)
    def test_args(self):
        self.assertEqual(parameter_args({'niter':-99,'spectrum':'file'}),['niter=-99','spectrum=file'])
    def test_version(self):
        self.assertEqual(reported_version(' xstar version 2.59j\nxstar version 2.59j'),'2.59j')
        for s in ('xstar completed','xstar version 2.59j\nxstar version 2.59g'):
            with self.assertRaises(ValueError):reported_version(s)
    def spectrum_fixture(self):
        from chianti_tools.rt.reference_models import BAND_EV
        lo,hi=BAND_EV
        s=normalize(SED([lo,hi],[1.,1.]),100,convention='U_common',value=.001)
        c=ReferenceCase('fixture',100,{'H':1.},s,'fixed_T',1e4,1e10)
        e=np.r_[lo*.1,lo*(1-1e-8),np.geomspace(lo,hi,200),hi*(1+1e-8),hi*10]
        radius=1e12; l=s.evaluate(e)*4*np.pi*radius**2/(1e38*EV_ERG)
        return c,e,l,radius
    def test_native_spectrum(self):
        c,e,l,r=self.spectrum_fixture()
        d=input_audit(c,e,l,l,r);self.assertLess(max(d['moment_errors'].values()),1e-5)
    def test_native_amplitude_rejected(self):
        c,e,l,r=self.spectrum_fixture()
        with self.assertRaisesRegex(ValueError,'spectrum mismatch'):input_audit(c,e,l*1.02,l*1.02,r)
    def test_native_tail_rejected(self):
        c,e,l,r=self.spectrum_fixture();m=e<e[-3]
        with self.assertRaisesRegex(ValueError,'does not span'):input_audit(c,e[m],l[m],l[m],r)
    def test_native_attenuation_rejected(self):
        c,e,l,r=self.spectrum_fixture()
        with self.assertRaisesRegex(ValueError,'not thin'):input_audit(c,e,l,l*.95,r)
    def geometry_fixture(self):
        c=self.cases[0];p=parameters(c,c.column_cm2)
        r=(p['rlrad38']*1e38/(c.n_H*10**p['rlogxi']))**.5
        a=dict(radius=[r,r,0],delta_r=[0,p['column']/c.n_H,0],
               n_p=[c.n_H,c.n_H,0],temperature=[1,1,0],
               ion_parameter=[p['rlogxi'],p['rlogxi'],0],x_e=[.995,.995,0])
        return c,p,{k:{n:np.array(v,float) for n,v in a.items()} for k in ('ABUNDANCES','HEATING','COOLING')}
    def test_native_face_cell_padding(self):
        c,p,t=self.geometry_fixture();g=native_geometry(t,c,p)
        self.assertEqual((g['face'],g['finite_cell'],g['padding_rows']),(0,1,[2]))
        self.assertEqual(g['column_cm2'],p['column'])
    def test_native_geometry_rejects_extra_cell(self):
        c,p,t=self.geometry_fixture()
        for a in t.values():a['delta_r'][2]=1.
        with self.assertRaisesRegex(ValueError,'one finite'):native_geometry(t,c,p)
    def test_native_geometry_rejects_nonzero_padding(self):
        c,p,t=self.geometry_fixture();t['HEATING']['total']=np.array([1.,1.,1.])
        with self.assertRaisesRegex(ValueError,'nonzero trailing'):native_geometry(t,c,p)
    def test_native_geometry_rejects_misaligned_hdu(self):
        c,p,t=self.geometry_fixture();t['COOLING']['radius'][1]*=2
        with self.assertRaisesRegex(ValueError,'geometry mismatch'):native_geometry(t,c,p)
    def test_native_effective_abundances(self):
        c=self.cases[2]
        log='\n'.join(f'{s} abund= 1.000E+00 {v:.3E} 0.000E+00' for s,v in c.abundance.items())
        self.assertEqual(set(abundance_audit(c,log)),set(c.abundance))
        with self.assertRaisesRegex(ValueError,'mismatch Fe'):
            abundance_audit(c,log.replace(f"Fe abund= 1.000E+00 {c.abundance['Fe']:.3E}",'Fe abund= 1.000E+00 9.000E-04'))
    def test_triad_fe(self):
        def z(q):
            f=np.zeros(27);f[q]=1.
            return Zone(100,100,10000,1e-20,1e-20,{'H':[0,1],'Fe':f})
        d=triad(z(4),z(5),z(4))
        self.assertEqual(d['Fe']['mean_charge'],[4,5,4])
        self.assertEqual(d['xstar_cloudy']['ions']['Fe']['total_variation'],0)
        self.assertEqual(d['xstar_chianti']['ions']['Fe']['total_variation'],1)
        self.assertEqual(d['Fe']['stages'][4]['xstar_minus_chianti'],1)

if __name__=='__main__':unittest.main()

"""Focused tests for PIE-dependent emission, with synthetic line atomic files.
Actual spectral Gaunt table is the accepted M12.5g reference file.
"""
import tempfile,unittest,shutil,json,sys
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_pie_emission import (CollisionalGroup,FreeFreeBands,PIEEmission, HRecombination,K_EV)
from chianti_tools.rt.state import IonLayout
from chianti_tools import rc,solver,emissivity
from test_readers import make_scups_tree
from chianti_tools.rt.thermal_losses import FF_CONSTANT

ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/"qualification/private/m12_5/m12_5g/continuum_reference/chianti"
LINE=("fixture","o_3",883563.94,2,.001)

def tree(path):
    r=make_scups_tree(path)
    (r/"VERSION").write_text("11.0.2\n")
    (r/"continuum").mkdir()
    shutil.copy(REF/"continuum/gffgu.dat",r/"continuum")
    return r

def inputs():
    lay=IonLayout((1,8));ab=np.array([1.,4.9e-4])
    f=np.zeros((3,lay.nstages));f[:,1]=1;f[:,lay.stage_index(8,2)]=[1.,.5,0.];f[:,lay.stage_index(8,3)]=1-f[:,lay.stage_index(8,2)]
    t=np.array([1e4,1e5,1e6]);nh=np.array([1.,10.,100.])
    ne=nh*(1+ab[1]*(2*f[:,lay.stage_index(8,2)]+3*f[:,lay.stage_index(8,3)]))
    a=dict(ids=np.arange(4),solved_ids=np.arange(3),solve_flags=np.array([0,0,0,1]),states=np.column_stack((t,nh,np.ones(3))),
           fractions=f,electron_density=ne,eligible_volume_cm3=np.array([1.,2.,3.,4.]))
    return lay,ab,a

class EmissionTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.path=Path(self.tmp.name);self.root=tree(self.path)
    def tearDown(self):self.tmp.cleanup()
    def test_scalar_parity_and_ion_weight(self):
        lay,ab,a=inputs();model=PIEEmission(self.root,lay,ab,lines=[LINE])
        z,d=model.evaluate(a);v=z["line_emissivity"][:,0]
        t,nh,_=a["states"].T;ne=a["electron_density"]
        for i in range(3):
            expected=ne[i]*nh[i]*ab[1]*a["fractions"][i,lay.stage_index(8,2)]*emissivity.calc_emissivity("o_3",temperature=t[i],density=ne[i],atomic_levels=[1,2],nlevels=2,root=self.root)
            self.assertAlmostEqual(v[i]/expected,1,places=12) if expected else self.assertEqual(v[i],0)
        self.assertTrue(np.isnan(v[3]));self.assertEqual(z["line_status"][3,0],0)
        self.assertLessEqual(d["max_scalar_population_abs"],1e-9)
    def test_pie_fraction_not_cie(self):
        lay,ab,a=inputs();model=PIEEmission(self.root,lay,ab,lines=[LINE])
        z,_=model.evaluate(a);a["fractions"][0,lay.stage_index(8,2)]=.25;a["fractions"][0,lay.stage_index(8,3)]=.75
        q,_=model.evaluate(a);self.assertAlmostEqual(q["line_emissivity"][0,0]/z["line_emissivity"][0,0],.25)
    def test_bad_match(self):
        with self.assertRaises(ValueError):CollisionalGroup(self.root,[("bad","o_3",1.,2,.001)])
    def test_outside_support(self):
        g=CollisionalGroup(self.root,[LINE]);v,s,_=g.evaluate(np.array([1.,1.]),np.ones(2),np.array([1.,0.]))
        self.assertTrue(np.isnan(v[0,0]));self.assertEqual(s[0,0],2);self.assertEqual(v[1,0],0);self.assertEqual(s[1,0],1)
    def test_free_free_bolometric_table(self):
        t=np.array([1e5,1e6,1e7]);n=np.zeros((3,2));n[:,1]=1
        # Finite energy band covers full spectral table at these u limits per temperature.
        from chianti_tools.rt.continuum_losses import ChiantiContinuumLosses
        integ=ChiantiContinuumLosses(REF)
        for temp in t:
            kt=K_EV*temp
            model=FreeFreeBands(self.root/"continuum/gffgu.dat",bands=[("table",kt*1.00001e-4,kt*9999.)])
            v,s=model.evaluate(np.array([temp]),np.ones(1),n[:1])
            expected=integ.gaunt_factor(IonLayout((1,)),np.array([temp]))[0][0,1]
            self.assertAlmostEqual(float(v[0,0]/(FF_CONSTANT*temp**.5*expected)),1,delta=.025)
            self.assertEqual(s[0,0],1)
    def test_free_free_neutral_and_partial(self):
        f=FreeFreeBands(self.root/"continuum/gffgu.dat")
        t=np.array([1e4]);q=np.zeros((1,2));q[0,0]=10
        v,s=f.evaluate(t,np.ones(1),q);np.testing.assert_array_equal(v,0);np.testing.assert_array_equal(s,1)
        q[0,1]=1;v,s=f.evaluate(t,np.ones(1),q);self.assertEqual(s[0,2],4);self.assertGreater(v[0,0],0)
    def test_sh95_parent_and_domain(self):
        # Synthetic rectangular SH95 energy coefficients; case A explicit.
        d=self.path/"rc_data"/"rc_SH95";d.mkdir(parents=True)
        cols=[rc.find_aeff_sh95_column(u,2,25)-3 for u in (3,4)]
        lines=["2 2"]
        for t in (1000.,10000.):
            for n in (100.,1e4):
                row=np.ones(300)*1e-25;row[cols[0]]=2e-25;row[cols[1]]=1e-25
                lines.append(" ".join(map(str,[n,t,*row])))
        (d/"h_ii_aeff_a.dat").write_text("\n".join(lines)+"\n")
        m=HRecombination(d.parent,"a");p,s=m.evaluate(np.array([5000.,1e6]),np.array([1000.,1000.]),np.ones(2))
        np.testing.assert_allclose(p[0],[2e-22,1e-22]);self.assertTrue(np.isnan(p[1]).all());np.testing.assert_array_equal(s[1],2)

if __name__=="__main__":unittest.main()

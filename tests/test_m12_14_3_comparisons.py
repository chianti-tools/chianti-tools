import sys,tempfile,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
import qualify_m12_14_3 as q
from chianti_tools.rt.reference_models import Zone,moments

class TestComparisons(unittest.TestCase):
    def setUp(self):
        self.c=q.cases()['slab']
    def zone(self,neutral=0.2,temperature=q.TEMP):
        f={'H':[neutral,1-neutral],'He':[0.,1.,0.],'O':[0.,0.,1.]+[0.]*6}
        ne=q.NH*(1-neutral+.1+2*q.AB['O'])
        return Zone(q.NH,ne,temperature,1e-25,1e-25,f)
    def test_common_cases(self):
        one,slab=q.cases().values()
        self.assertNotEqual(one.identity,slab.identity)
        self.assertEqual(one.abundance,slab.abundance)
        self.assertEqual(moments(one.spectrum,q.NH),moments(slab.spectrum,q.NH))
        self.assertAlmostEqual(moments(slab.spectrum,q.NH)['U_common'],.01)
        self.assertEqual(slab.column_cm2,1e20)
    def test_decks(self):
        for name,c in q.cases().items():
            text,_,loss,p,_,xl,r=q.decks(c)
            self.assertLessEqual(max(loss.values()),1e-12)
            self.assertLessEqual(max(xl.values()),.001)
            self.assertLessEqual(c.column_cm2/c.n_H/r,.001)
            self.assertEqual(p['density'],c.n_H)
            self.assertEqual(p['column'],c.column_cm2)
            self.assertEqual(p['niter'],-99)
            self.assertIn('stop column density 20' if name=='slab' else 'stop zone 1',text)
    def test_exact_incident_and_transmission(self):
        e=np.geomspace(*q.BAND_EV,500); lo=e[:-1];hi=e[1:]
        E,Q=q.cumulative_reference(self.c,lo,hi)
        r=q.continuum_gate(self.c,lo,hi,E,Q,E*.4,Q*.5)
        self.assertAlmostEqual(r['transmission']['L'],.4)
        self.assertAlmostEqual(r['transmission']['Q'],.5)
    def test_amplitude_and_shape_rejected(self):
        e=np.geomspace(*q.BAND_EV,500);lo=e[:-1];hi=e[1:]
        E,Q=q.cumulative_reference(self.c,lo,hi)
        with self.assertRaises(ValueError):q.continuum_gate(self.c,lo,hi,E*1.01,Q,E,Q)
        with self.assertRaises(ValueError):q.continuum_gate(self.c,lo,hi,E,Q[::-1],E,Q)
    def test_bad_partition_and_negative_rejected(self):
        e=np.geomspace(*q.BAND_EV,500);lo=e[:-1];hi=e[1:]
        E,Q=q.cumulative_reference(self.c,lo,hi)
        with self.assertRaises(ValueError):q.continuum_gate(self.c,lo[1:],hi[1:],E[1:],Q[1:],E[1:],Q[1:])
        with self.assertRaises(ValueError):q.continuum_gate(self.c,lo,hi,E,Q,-E,Q)
    def test_column_weighted_populations(self):
        s=q.zones_summary(self.c,[self.zone(.2),self.zone(.6)],[2.5e15,7.5e15])
        self.assertAlmostEqual(s['mean_fractions']['H'][0],.5)
        self.assertAlmostEqual(s['column_H_cm2'],1e20)
    def test_wrong_column_temperature_charge(self):
        for zones,w in [([self.zone()],[1e15]),([self.zone(temperature=3e4)],[1e16]),([Zone(q.NH,0,q.TEMP,0,0,self.zone().fractions)],[1e16])]:
            with self.assertRaises(ValueError):q.zones_summary(self.c,zones,w)
    def test_signed_discrepancy_not_forced(self):
        a=q.zones_summary(self.c,[self.zone(.2)],[1e16])
        b=q.zones_summary(self.c,[self.zone(.6)],[1e16])
        a['transmission']={'L':.8,'Q':.5};b['transmission']={'L':.4,'Q':.2}
        d=q.compare(a,b)
        self.assertAlmostEqual(d['ions']['H']['total_variation'],.4)
        self.assertAlmostEqual(d['ions']['H']['signed_difference'][0],-.4)
        self.assertAlmostEqual(d['transmission_difference']['L'],.4)
    def test_cloudy_slab_native_layout_fixture(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); labels=q.co.species_labels(self.c)
            z=self.zone(.2)
            vals=[q.NH*self.c.abundance[el]*v for el in q.ELEMENTS for v in z.fractions[el]]
            (root/'overview.dat').write_text('#depth Te Htot hden eden\n' + ''.join(f'{i} {q.TEMP} 1 {q.NH} {z.n_e}\n' for i in (1,2)))
            (root/'cooling.dat').write_text('#depth T heating cooling\n' + ''.join(f'{i} {q.TEMP} 1e-25 1e-25\n' for i in (1,2)))
            (root/'radius.dat').write_text('#zone radius depth dr\n1 1 1 5e15\n2 2 2 5e15\n')
            (root/'species.dat').write_text('#depth densities '+' '.join(labels)+'\n'+''.join(str(i)+' '+' '.join(f'{v:.6e}' for v in vals)+'\n' for i in (1,2)))
            zones,w=q.cloudy_zones(self.c,root)
            self.assertEqual(q.zones_summary(self.c,zones,w)['zones'],2)
            text=(root/'species.dat').read_text().replace('2.000000e+03','2e3')
            (root/'species.dat').write_text(text)
            with self.assertRaises(ValueError):q.cloudy_zones(self.c,root)
    def test_historical_reference_scope(self):
        r=q.line_refs()
        self.assertEqual(len(r),4)
        self.assertIn('not a matched new benchmark',r['cloudy17']['scope'])
        self.assertIn('not local coefficients',r['o7_triplet']['scope'])

if __name__=='__main__':unittest.main()

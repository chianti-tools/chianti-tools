import sys,tempfile,unittest
from unittest.mock import patch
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
    def test_cloudy_repeated_mesh_with_sentinel(self):
        block=b'1 1 .1\n2 2 .1\n3 3 .1\n4 4 .1\n5 5 .1\n'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bins.dat'
            p.write_bytes(b'#Cont bin Anu/Ryd Anu/Ryd d(anu)/Ryd\n'+block*35)
            b,r=q.cloudy_mesh(p,4,35)
            self.assertEqual(b.shape,(4,3))
            self.assertEqual(r['mesh_blocks'],35)
            self.assertEqual(r['extra_high_energy_sentinel'],1)
            self.assertEqual(r['rows_per_mesh'],5)
    def test_cloudy_single_and_repeated_mesh_without_sentinel(self):
        block=b'1 1 .1\n2 2 .1\n3 3 .1\n4 4 .1\n'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bins.dat';header=b'#Cont bin Anu/Ryd\n'
            for blocks in (1,3):
                p.write_bytes(header+block*blocks)
                b,r=q.cloudy_mesh(p,4,3)
                self.assertEqual(r['mesh_blocks'],blocks)
                self.assertEqual(r['extra_high_energy_sentinel'],0)
    def test_cloudy_changed_truncated_excessive_or_missing_blocks_rejected(self):
        block=b'1 1 .1\n2 2 .1\n3 3 .1\n4 4 .1\n5 5 .1\n'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bins.dat';header=b'#Cont bin Anu/Ryd\n'
            for bad in (block+block.replace(b'3 3 .1',b'3 3 .2')+block,
                        block*2+block[:-6],block*4,block*2):
                p.write_bytes(header+bad)
                with self.assertRaises(ValueError):q.cloudy_mesh(p,4,3)
    def test_cloudy_mesh_invalid_first_block_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bins.dat';header=b'#Cont bin Anu/Ryd\n'
            for bad in (b'1 1 .1\n2 2 .1\n2 2 .1\n4 4 .1\n',
                        b'1 1 .1\n2 2 -1\n3 3 .1\n4 4 .1\n',
                        b'1 1 .1\n2 2 nan\n3 3 .1\n4 4 .1\n'):
                p.write_bytes(header+bad)
                with self.assertRaises(ValueError):q.cloudy_mesh(p,4,1)
    def test_xstar_numerical_refinement_only(self):
        case=self.c
        _,_,_,p,_,_,radius=q.decks(case)
        old=q.xo.parameters(case,case.column_cm2,ncn2=19999)
        old.update(nsteps=32,rlrad38=1e4)
        self.assertEqual({k for k in p if p[k]!=old[k]},{'nsteps','emult'})
        self.assertEqual(p['nsteps'],1000)
        self.assertEqual(p['emult'],.02)
        self.assertLessEqual(case.column_cm2/case.n_H/radius,.001)
    def xstar_fixture(self,n):
        _,_,_,p,_,_,radius=q.decks(self.c);w=1e16/n
        common={'radius':np.r_[radius,radius+w*np.arange(1,n+1),0],
                'delta_r':np.r_[0,np.full(n,w),0],
                'n_p':np.r_[np.full(n+1,1e4),0],
                'temperature':np.r_[np.full(n+1,2.),0],
                'ion_parameter':np.r_[np.full(n+1,p['rlogxi']),0],
                'x_e':np.r_[np.full(n+1,.8+.1+2*.00049),0]}
        a={**common,'h_i':np.r_[np.full(n+1,.2),0],
           'he_i':np.zeros(n+2),'he_ii':np.r_[np.ones(n+1),0],
           'o_iii':np.r_[np.ones(n+1),0]}
        h={**common,'total':np.r_[np.ones(n+1)*1e-15,0]}
        return {'ABUNDANCES':a,'HEATING':h,'COOLING':h.copy()},p,radius
    def test_xstar_finite_cell_gate_and_column(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'xout_step.log').write_text('')
            with patch.object(q.xo,'abundance_audit'):
                tables,p,r=self.xstar_fixture(1)
                with self.assertRaisesRegex(ValueError,'active finite cells'):
                    q.xstar_zone_tables(self.c,tables,root,p,r)
                tables,p,r=self.xstar_fixture(4)
                z,w,_=q.xstar_zone_tables(self.c,tables,root,p,r)
                self.assertEqual(len(z),4)
                self.assertAlmostEqual(q.zones_summary(self.c,z,w)['column_H_cm2']/1e20,1)
    def test_xstar_padding_and_table_alignment_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'xout_step.log').write_text('')
            with patch.object(q.xo,'abundance_audit'):
                tables,p,r=self.xstar_fixture(4)
                tables['ABUNDANCES']['h_i'][-1]=.1
                with self.assertRaisesRegex(ValueError,'nonzero padding'):
                    q.xstar_zone_tables(self.c,tables,root,p,r)
                tables,p,r=self.xstar_fixture(4)
                tables['COOLING']['radius']=tables['COOLING']['radius'].copy()
                tables['COOLING']['radius'][1]*=1.001
                with self.assertRaisesRegex(ValueError,'table geometry mismatch'):
                    q.xstar_zone_tables(self.c,tables,root,p,r)
    def test_resume_foreign_archive_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'fake.tar.gz';path.write_bytes(b'foreign')
            with self.assertRaisesRegex(ValueError,'identity mismatch'):
                q.resume_review(path,{})
    def test_patched_resume_identity_only(self):
        prior={'xstar_exe_sha256':'a'*64,'xstar_par_sha256':'b'*64,'headas':'/old'}
        new=dict(prior,xstar_exe_sha256='c'*64)
        q.validate_resume_installation(prior,new,'c'*64)
        for altered,expected in [(new,None),(prior,'c'*64),(new,'a'*64),(new,'bad'),(dict(new,headas='/new'),'c'*64),(dict(new,xstar_par_sha256='d'*64),'c'*64),(dict(new,extra=True),'c'*64)]:
            with self.assertRaises(ValueError):q.validate_resume_installation(prior,altered,expected)
    def test_patched_decks_only_numerical(self):
        _,_,_,base,shape,_,radius=q.decks(self.c)
        for n in (32,64):
            p,sh,r=q.patched_slab_deck(self.c,n)
            self.assertEqual({k for k in p if p[k]!=base[k]},{'lstep','nsteps'})
            self.assertEqual((p['lstep'],p['nsteps'],p['emult']),(1,n,.02))
            self.assertEqual((sh,r),(shape,radius))
    def test_patched_cap_trace_required_and_checked(self):
        n=32; p,_,_=q.patched_slab_deck(self.c,n)
        w=np.full(n,self.c.column_cm2/self.c.n_H/n)
        log=''.join(f' M12.14.3 slab cap: {i+2} {n} {v:.15E} {i*v*self.c.n_H:.15E}\n' for i,v in enumerate(w))
        self.assertEqual(q.audit_slab_cap(self.c,p,log,w)['trace_cells'],n)
        for bad,bw in [('',w),(log.replace(' 32 ',' 64 ',1),w),(log.replace(' 2 32 ',' 3 32 ',1),w),(log,w*1.1),(log,w[:-1]),(log.replace('3.125000000000000E+14','3.225000000000000E+14',1),w)]:
            with self.assertRaises(ValueError):q.audit_slab_cap(self.c,p,bad,bw)
    def test_patched_cumulative_depth_layout(self):
        for n in (32,64):
            tables,_,r=self.xstar_fixture(n);p,_,_=q.patched_slab_deck(self.c,n)
            w=np.full(n,self.c.column_cm2/self.c.n_H/n)
            depth=np.r_[0,0,np.cumsum(w)[:-2],w.sum(),0]
            self.assertEqual(len(depth),n+2)
            for t in tables.values():
                t['delta_r']=depth.copy()
                t['radius']=np.r_[r+depth[:-1],0]
            log=''.join(f' M12.14.3 slab cap: {i+2} {n} {v:.15E} {i*v*self.c.n_H:.15E}\n' for i,v in enumerate(w))
            with tempfile.TemporaryDirectory() as d:
                root=Path(d);(root/'xout_step.log').write_text(log)
                with patch.object(q.xo,'abundance_audit'):
                    zones,widths,_=q.xstar_zone_tables(self.c,tables,root,p,r)
                    np.testing.assert_allclose(widths,w)
                    self.assertEqual(len(zones),n)
                    self.assertAlmostEqual(q.zones_summary(self.c,zones,widths)['column_H_cm2']/1e20,1)
                    for t in tables.values():t['delta_r'][-2]-=w[-1]
                    with self.assertRaisesRegex(ValueError,'cumulative depth'):
                        q.xstar_zone_tables(self.c,tables,root,p,r)
    def test_foreign_resolved32_archive_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'fake.tar.gz';path.write_bytes(b'foreign')
            with self.assertRaisesRegex(ValueError,'identity mismatch'):
                q.replay_resolved32(path,{}, {},Path(d),self.c,{},'',0)
    def test_historical_reference_scope(self):
        r=q.line_refs()
        self.assertEqual(len(r),4)
        self.assertIn('not a matched new benchmark',r['cloudy17']['scope'])
        self.assertIn('not local coefficients',r['o7_triplet']['scope'])

if __name__=='__main__':unittest.main()

"""Only new M12.13.1 focused regressions."""
import os
import unittest
from dataclasses import replace
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import wofz
from chianti_tools.rt import (LeafMesh, LeafIndex, Ray, trace_ray, IonLayout, PlasmaState,
    FixedIonicState, AbsorptionTransition, AbsorberLevels, AbsorberTransition,
    solve_absorber_network, build_absorber_lines, absorber_profile, EnergyGrid)
from chianti_tools.rt.amr_spectral import HC_EV_A, H_EV_S, C_CM_S, SIGMA_NU
from chianti_tools.rt.observer_spectrum import moving_bb_samples
from chianti_tools.rt.moving_absorption import refined_grid, thermal_width


def state(n=2, density=1e12, length=2e8):
    m=LeafMesh.uniform([0,0,0],[length,1,1],[n,1,1])
    return FixedIonicState(m,PlasmaState(IonLayout((1,6)),np.full(n,1e4),np.full(n,density),
        [1,1e-4],np.tile([0.,1.,0.,1.,0.,0.,0.,0.,0.],(n,1))),m.ids)


def path(st, sign=1):
    m=st.mesh
    length=m.domain_right_cm[0]
    return trace_ray(LeafIndex(m),Ray([0 if sign==1 else length,.5,.5],[sign,0,0],length))


def transition(lo=1, up=3, wave=1200., f=.12, gl=2., gu=6., gamma=1e8):
    return AbsorberTransition(AbsorptionTransition(wave,f,gl,gu,"manufactured vacuum",6,1,lo,up),gamma,"manufactured damping")


def ledger(st, fractions=None, support=None, normalized=True):
    f=np.tile([.6,.3,.1],(st.mesh.nleaf,1)) if fractions is None else np.asarray(fractions)
    ok=np.ones(f.shape,bool) if support is None else support
    return AbsorberLevels(st,6,1,(1,2,3),[2.,4.,6.],f,ok,st.mesh.ids,"manufactured three-level model",normalized)


def lines(st, lev=None, velocity=None, trans=None):
    return build_absorber_lines(ledger(st) if lev is None else lev,
        [transition(),transition(2,3,1200.1,gl=4.)] if trans is None else trans,
        np.zeros((st.mesh.nleaf,3)) if velocity is None else velocity,st.mesh.ids,
        mass_u=12.011,turbulent_b_cm_s=3e5,velocity_provenance="manufactured xyz")


class AbsorberTests(unittest.TestCase):
    def test_shared_excited_population_and_stimulated_correction(self):
        st=state(); ll=lines(st)
        ni=1e8
        assert_allclose(ll[0].line.lower_cm3,.6*ni)
        assert_allclose(ll[1].line.lower_cm3,.3*ni)
        assert_allclose(ll[0].line.upper_cm3,ll[1].line.upper_cm3)
        assert_allclose(ll[1].line.lower_cm3-4/6*ll[1].line.upper_cm3,(.3-4/6*.1)*ni)
        assert_allclose(ll[0].line.b_cm_s,thermal_width([1e4,1e4],12.011,3e5))
        assert_allclose(ledger(st).known_fraction,1.)

    def test_partial_unknown_and_physical_zero(self):
        st=state();p=path(st)
        ok=np.array([[True,False,True],[True,True,True]])
        lev=ledger(st,[[.6,np.nan,.1],[.6,0,0]],ok,False)
        # Unknown lower is not transparent; zero valid fractions are transparent.
        a=lines(st,lev,trans=[transition(2,3,gl=4.)])
        g=refined_grid(p,EnergyGrid([10.2,10.5]),a)
        r=absorber_profile(p,g,a)
        self.assertFalse(r["complete"]);self.assertTrue(np.isnan(r["ew_eV"]))
        assert_array_equal(r["known_tau"],0.)
        self.assertAlmostEqual(r["missing_length_cm"],p.length_cm[0])
        assert_allclose(lev.known_fraction,[.7,.6])

    def test_bad_population_and_ids_rejected(self):
        st=state();l=ledger(st)
        for bad in ([[.6,.4,.1]]*2, [[-.1,.8,.3]]*2, [[np.nan,.5,.5]]*2):
            with self.assertRaises(ValueError): ledger(st,bad)
        with self.assertRaises(ValueError): ledger(st,[[.3,.3,.3]]*2)
        with self.assertRaises(ValueError): replace(l,leaf_ids=l.leaf_ids[::-1])
        with self.assertRaises(ValueError): replace(l,level_ids=(1,1,3))
        with self.assertRaises(ValueError): lines(st,ledger(st,[[.1,.1,.8]]*2))
        with self.assertRaisesRegex(ValueError,"duplicate"): lines(st,trans=[transition(),transition(wave=1200.5)])
        with self.assertRaisesRegex(ValueError,"weights"): lines(st,trans=[transition(gl=3.)])
        with self.assertRaisesRegex(ValueError,"identified"): lines(st,trans=[transition(up=4)])
        with self.assertRaises(ValueError): transition(lo=3,up=1)

    def test_stationary_metastable_three_levels(self):
        st=state()
        # Independent balance: p2/p1 = a/b, p3/p2 = c/d.
        rates=np.array([[3,6,4,12],[12,6,1,4]],float)
        l=solve_absorber_network(st,6,1,(1,2,3),[2,4,6],[1,2,2,3],[2,1,3,2],
            rates,leaf_ids=st.mesh.ids,supported=np.ones(2,bool),provenance="manufactured rates")
        expected=np.column_stack([np.ones(2),rates[:,0]/rates[:,1],rates[:,0]/rates[:,1]*rates[:,2]/rates[:,3]])
        expected/=expected.sum(1)[:,None]
        assert_allclose(l.fractions,expected,rtol=2e-12)
        with self.assertRaisesRegex(ValueError,"closed"): solve_absorber_network(st,6,1,(1,2,3),[2,4,6],
            [1,2],[2,1],rates[:,:2],leaf_ids=st.mesh.ids,supported=np.ones(2,bool),provenance="disconnected")

    def test_moving_blend_and_observer_parity(self):
        st=state();v=np.array([[1e7,0,0],[-2e7,0,0]])
        ll=lines(st,velocity=v)
        for sign in (1,-1):
            p=path(st,sign);g=refined_grid(p,EnergyGrid([10.2,10.5]),ll,samples_per_width=16)
            r=absorber_profile(p,g,ll);self.assertTrue(r["complete"])
            bb=moving_bb_samples(st,g,ll,[sign,0,0])
            assert_allclose(r["known_tau"],p.length_cm@bb.values[p.rows],rtol=2e-12,atol=0)
            assert_allclose(r["known_tau"],r["known_line_tau"].sum(0))
            assert_allclose(r["transmission"],np.exp(-r["known_tau"]))
            assert_array_equal(r["keys"],[(6,1,1,3),(6,1,2,3)])
            mid=np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:]);t=ll[0].line.transition
            for j in range(2):
                b=HC_EV_A/t.wavelength_A*ll[0].line.b_cm_s[j]/C_CM_S
                c=HC_EV_A/t.wavelength_A*(1+sign*v[j,0]/C_CM_S)
                k,s=ll[0].opacity(p,g)
                expected=(.6-2/6*.1)*1e8*t.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b)*wofz((mid-c)/b+1j*H_EV_S*ll[0].damping_s/(4*np.pi*b)).real
                assert_allclose(k[np.where(p.rows==j)[0][0]],expected,rtol=1e-10,atol=0)

    def test_inconsistent_shared_level_across_batches(self):
        st=state();p=path(st)
        a=lines(st,trans=[transition()])
        b=lines(st,ledger(st,[[.5,.3,.2]]*2),trans=[transition(2,3,1200.1,gl=4.)])
        g=refined_grid(p,EnergyGrid([10.2,10.5]),a+b)
        with self.assertRaisesRegex(ValueError,"inconsistent shared"):absorber_profile(p,g,a+b)

    def test_velocity_out_of_scope_is_unknown(self):
        st=state();ll=lines(st,velocity=[[.02*C_CM_S,0,0],[0,0,0]])
        for l in ll:assert_array_equal(l.line.supported,[False,True])
        p=path(st);g=refined_grid(p,EnergyGrid([10.2,10.5]),ll)
        r=absorber_profile(p,g,ll)
        self.assertFalse(r["complete"]);self.assertGreater(r["known_tau"].max(),0)

    def test_pinned_catalog_and_excited_CR_fixture(self):
        import tempfile, hashlib
        from pathlib import Path
        from unittest.mock import patch
        from chianti_tools.rt import chianti_absorber_model, chianti_absorber_levels
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);base=root/"c/c_2/c_2";base.parent.mkdir(parents=True);(root/"ip").mkdir()
            (root/"VERSION").write_text("11.0.2\n")
            (root/"ip/chianti.ip").write_text("6 2 300000\n-1\n")
            el=[(1,.5,0),(2,1.5,100),(3,2.5,83500)]
            base.with_suffix(".elvlc").write_text("".join(f"{i:7d}{'fixture':30s}{'':5s}{2:5d}{'P':5s}{j:5.1f}{e:15.3f}{e:15.3f}\n" for i,j,e in el)+"-1\n")
            base.with_suffix(".wgfa").write_text("1 2 1000000 0 0.01\n1 3 1197.605 .24 1e8\n2 3 1199.04 .48 2e8\n-1\n")
            base.with_suffix(".scups").write_text("1 2 .000911 0 1 2 2 1\n0 1\n1 1\n1 3 .76 .24 1 2 2 1\n0 1\n1 1\n2 3 .76 .48 1 2 2 1\n0 1\n1 1\n-1\n")
            hashes={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob("*") if p.is_file()}
            with patch("chianti_tools.rt._cooling_cache_reference.REFERENCE",{"source_sha256":hashes}):
                model=chianti_absorber_model(root,6,1)
                self.assertEqual([t.key for t in model.transitions],[(6,1,1,3),(6,1,2,3)])
                assert_allclose(model.transitions[1].damping_s,3e8+.01)
                st=state();lev=chianti_absorber_levels(st,model)
                assert_allclose(lev.known_fraction,1.,rtol=2e-12)
                self.assertGreater(lev.fractions[0,1],0)
                # Independently solve the small column-generator with one normalization row.
                m=model._model;u,dd=m.coefficients([1e4]);ne=1e12*(1+1e-4)
                src=np.r_[m.cl,m.cu,m.ru];dst=np.r_[m.cu,m.cl,m.rl];rate=np.r_[ne*u[0],ne*dd[0],m.a]
                a=np.zeros((3,3))
                for i,j,r in zip(src,dst,rate):a[j,i]+=r;a[i,i]-=r
                a[-1]=1
                ref=np.linalg.solve(a,[0,0,1])
                assert_allclose(lev.fractions[0],ref,rtol=2e-9)
                self.assertEqual(len(lines(st,lev,trans=model.transitions)),2)
                base.with_suffix(".wgfa").write_text("tampered")
                with self.assertRaisesRegex(ValueError,"unqualified"):chianti_absorber_model(root,6,1)

    def test_native_parity(self):
        lib=os.environ.get("CHIANTI_M12131_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        st=state();p=path(st);ll=lines(st);g=refined_grid(p,EnergyGrid([10.2,10.5]),ll)
        ref=absorber_profile(p,g,ll)
        for t in (1,2):
            got=absorber_profile(p,g,ll,backend="native",library=lib,threads=t)
            assert_allclose(got["known_line_tau"],ref["known_line_tau"],rtol=2e-12,atol=0)
            assert_allclose(got["ew_eV"],ref["ew_eV"],rtol=2e-12)

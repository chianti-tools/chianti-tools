"""Focused integration-only tests; no previously accepted campaigns."""
import unittest
from pathlib import Path
import os
import numpy as np
from chianti_tools.rt.application_integration import (WORKSTATION_PAIR,ARCHIVE_PAIR,COMMON_INPUTS,classify_superwind,radial_parity,relative_l1)
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.radial_native import transport_moments_native
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED

class Integration(unittest.TestCase):
    def test_pair_identity(self):
        for label,pair in [('workstation',WORKSTATION_PAIR),('archive',ARCHIVE_PAIR)]:
            self.assertEqual(classify_superwind(dict(COMMON_INPUTS,prim=pair[0],uov=pair[1]),label),label)
    def test_mixed_rejected(self):
        with self.assertRaises(ValueError):classify_superwind(dict(COMMON_INPUTS,prim=WORKSTATION_PAIR[0],uov=ARCHIVE_PAIR[1]),'workstation')
    def test_wrong_inputs(self):
        with self.assertRaises(ValueError):classify_superwind(dict(COMMON_INPUTS,prim=ARCHIVE_PAIR[0],uov=ARCHIVE_PAIR[1],sed='bad'),'archive')
    def test_relative_l1(self):
        self.assertEqual(relative_l1([1,3],[1,1]),1.)
        self.assertIsNone(relative_l1([1],[0]))
        self.assertEqual(relative_l1([0],[0]),0.)
        with self.assertRaises(ValueError):relative_l1([np.nan],[1])
    def test_compact_emergent_products(self):
        import sys,tempfile
        from unittest.mock import patch
        from chianti_tools.rt.bhw_coarsen import Domain
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples/bhw_uniform64'))
        import run_m12_10_2 as prev
        dom=Domain(np.zeros(3),np.full(3,1e19),np.full(3,5e18),1e15,2e-24,5/3)
        side=np.full(8,2,np.int32);ids=np.arange(8);cent=dom.center(ids,2);width=np.broadcast_to(dom.width(2),(8,3))
        volume=np.full((8,3),np.prod(dom.width(2))/3);power=np.arange(1.,25.).reshape(8,3)
        known=np.ones_like(power,bool);known[0,0]=False;power[0,0]=0.
        T=np.full((8,3),1e5);v=np.zeros((8,3,3));v[:,:,2]=20.
        with tempfile.TemporaryDirectory() as temp,patch.object(prev,'N',4):
            out=Path(temp)
            for d in ('maps','ppv','figures'):(out/d).mkdir()
            row,profile,tail,unprofiled=prev.products(out,'OIII_5007',0,8,5007.,side,ids,cent,width,dom,T,v,volume,power,known,np.full((2,2,2),1e-20),[],False)
            self.assertAlmostEqual(row[2],power.sum());self.assertTrue(all(x<row[2] for x in row[3:6]))
            np.testing.assert_allclose(profile.sum(1)+tail.sum(1)+unprofiled,row[3:6],rtol=2e-10)
            with np.load(out/'ppv/OIII_5007.npz') as z:self.assertIn('z_pv_horizontal',z.files);self.assertNotIn('z_data',z.files)
    def test_ten_element_fused_feedback(self):
        lib=os.environ.get('CHIANTI_M12108_LIBRARY')
        if not lib:self.skipTest('set CHIANTI_M12108_LIBRARY')
        from test_m12_10_4 import manufactured_rates,AB,ATOMIC
        from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches,fixed_population,chemistry
        from chianti_tools.rt.amr_geometry import LeafMesh
        from chianti_tools.rt.amr_pie import solve_amr_pie
        from chianti_tools.rt.cooling_table import WARM_LAYOUT
        p=PreparedBoundFreeBranches(ATOMIC,WARM_LAYOUT,EnergyGrid.logarithmic(13.6,13600,64),library=lib,allow_missing_auger_single=True)
        src=p.grid.bin(SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e36))
        mesh=LeafMesh.uniform(np.zeros(3),np.full(3,1e19),[2]*3);origin=np.full(3,1e18)
        rt=manufactured_rates()
        initial=fixed_population(mesh,np.full(8,1e5),np.full(8,10.),AB,rt,p,src,np.zeros((8,len(src.photon_rate_s))),origin,library=lib)
        result=solve_amr_pie(mesh,initial,rt,p,src,origin,library=lib,ray_backend='native_fused',max_iterations=512,return_field=False)
        self.assertLessEqual(result.reaction_residual.max(),1e-7)
        from chianti_tools.rt.application_integration import native_center_tau
        from chianti_tools.rt.bhw_adaptive_shielding import ray_columns,ion_density
        loc=np.arange(8,dtype=np.int32).reshape(2,2,2)
        tau=native_center_tau(loc,mesh,origin,result.fixed_state.plasma,p.energy.opacity,lib)
        cols,_=ray_columns(loc,mesh.domain_left_cm,mesh.domain_right_cm,origin,mesh.centers_cm,ion_density(result.fixed_state.plasma))
        np.testing.assert_allclose(tau,cols@p.energy.opacity.sigma_cm2,rtol=2e-12,atol=1e-100)
        ch,_=chemistry(result.fixed_state.plasma,result.electron_density_cm3)
        self.assertLessEqual(max(ch.values()),2e-10)
    def test_native_radial_comparison(self):
        lib=os.environ.get('CHIANTI_M12108_LIBRARY')
        if not lib:self.skipTest('set CHIANTI_M12108_LIBRARY')
        grid=SphericalShellGrid(np.linspace(1e18,2e18,129));src=EnergyGrid.logarithmic(13.6,13600,64).bin(SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e36))
        k=np.outer(np.linspace(1e-20,1e-16,128),np.linspace(.1,3,64))
        full=transport_moments_native(grid,k,src.photon_rate_s,src.luminosity_erg_s,library=lib)
        self.assertLessEqual(max(radial_parity(grid,k,src,full).values()),2e-12)
        for n in (32,64):
            short=SphericalShellGrid(grid.faces_cm[:n+1])
            result=transport_moments_native(short,k[:n],src.photon_rate_s,src.luminosity_erg_s,library=lib)
            np.testing.assert_array_equal(result.energy.face,full.energy.face[:n+1])

if __name__=='__main__':unittest.main()

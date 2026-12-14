"""New M12.6c tests only: supplied populations -> opacity -> radial transport."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.energy import EnergyGrid, GroupedSED
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_transport import SphericalShellGrid

ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"
PRIORITY = (1,2,6,7,8,10,12,14,16,26)


def prepared(z, model="hybrid"):
    return PreparedIonicOpacity(ATOMIC, IonLayout(z),
                                EnergyGrid.logarithmic(1,1e5,30),
                                model=model, align_thresholds=True)


def state(layout, nh, fractions, abund=None, temperature=None):
    n=len(nh)
    return PlasmaState(layout, np.full(n,1e4) if temperature is None else temperature,
                       nh, np.ones(len(layout.atomic_numbers)) if abund is None else abund,
                       fractions)


def random_state(layout, n=64):
    rng=np.random.default_rng(6281)
    f=rng.random((n,layout.nstages))
    for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):
        f[:,lo:hi]/=f[:,lo:hi].sum(axis=1,keepdims=True)
    nh=np.geomspace(1e-4,1e4,n);nh[0]=0.
    a=[1.]+[1e-2/(i+1) for i in range(1,len(layout.atomic_numbers))]
    return state(layout,nh,f,a)


def grouped(grid,q=None):
    e=grid.edges_eV
    q=np.full(e.size-1,1e45) if q is None else np.asarray(q,float)
    return GroupedSED(grid,q*np.sqrt(e[:-1])*np.sqrt(e[1:])*EV_ERG,q)


class TestIonicOpacity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h=prepared((1,))
        cls.he=prepared((1,2))
        cls.full=prepared(PRIORITY)

    def test_thresholds_and_provenance(self):
        data=PhotoCrossSections(ATOMIC)
        for p in (self.h,self.he,self.full):
            e=p.grid.edges_eV
            t=data.thresholds(p.layout)
            self.assertTrue(np.isin(t[(t>e[0])&(t<e[-1])],e).all())
            self.assertTrue(dict(p.source_sha256)==dict(data.source_sha256))
            self.assertEqual(p.sigma_cm2.shape,(p.layout.nstages,e.size-1))
        self.assertEqual(self.full.layout.nstages,112)

    def test_unaligned_grid_rejected(self):
        with self.assertRaisesRegex(ValueError,"threshold"):
            PreparedIonicOpacity(ATOMIC,IonLayout((1,)),EnergyGrid([1,100]))

    def test_unsupported_energy(self):
        with self.assertRaises(ValueError):
            PreparedIonicOpacity(ATOMIC,IonLayout((1,)),EnergyGrid([1,100001]),align_thresholds=True)

    def test_unsupported_element(self):
        with self.assertRaises(ValueError):
            prepared((1,31))

    def test_missing_atomic_file(self):
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaises(OSError):
                PreparedIonicOpacity(t,IonLayout((1,)),EnergyGrid([1,100]),align_thresholds=True)

    def test_modified_fit_rejected_even_with_full_layout(self):
        with tempfile.TemporaryDirectory() as t:
            for v,n in (("95","table1.dat"),("96","photo.dat")):
                p=Path(t)/"photo"/("verner"+v)/n;p.parent.mkdir(parents=True)
                raw=(ATOMIC/"photo"/("verner"+v)/n).read_text()
                if v=="95":raw="\n".join(s for s in raw.splitlines() if s.split()[:2]!=["1","1"])+"\n"
                p.write_text(raw)
            with self.assertRaisesRegex(ValueError,"unqualified Verner"):
                PreparedIonicOpacity(t,IonLayout((1,)),EnergyGrid([1,100]),align_thresholds=True)

    def test_hydrogen_analytic(self):
        p=self.h;s=state(p.layout,[0,10,20,1],[[1,0],[1,0],[.25,.75],[0,1]])
        want=np.array([0.,10.,5.,0.])[:,None]*p.sigma_cm2[0]
        for backend in ("native","numpy"):
            np.testing.assert_allclose(p.opacity(s,backend=backend),want,rtol=2e-15,atol=0)
        self.assertTrue(np.all(want[:,p.grid.edges_eV[1:]<=13.6]==0))

    def test_helium_analytic(self):
        p=self.he;s=state(p.layout,[10,20],[[.2,.8,.4,.1,.5],[0,1,0,1,0]],[1,.1])
        sig=p.sigma_cm2
        want=np.stack([2*sig[0]+.4*sig[2]+.1*sig[3],2*sig[3]])
        np.testing.assert_allclose(p.opacity(s),want,rtol=3e-15,atol=0)

    def test_bare_and_vacuum(self):
        p=self.full;f=np.zeros((2,p.layout.nstages));f[:,np.asarray(p.layout.offsets[1:])-1]=1
        np.testing.assert_array_equal(p.opacity(state(p.layout,[0,10],f)),0)

    def test_multielement_reference(self):
        p=self.full;s=random_state(p.layout)
        n=(s.hydrogen_density_cm3[:,None].astype(np.longdouble)*s.fractions)*np.repeat(s.abundance_per_H,np.diff(s.layout.offsets))
        want=(n@p.sigma_cm2.astype(np.longdouble)).astype(float)
        for b in ("native","numpy"):
            np.testing.assert_allclose(p.opacity(s,backend=b),want,rtol=1e-12,atol=0)

    def test_subshell(self):
        p=prepared(PRIORITY,"subshell")
        s=random_state(p.layout,4)
        np.testing.assert_allclose(p.opacity(s),p.opacity(s,backend="numpy"),rtol=1e-12,atol=0)

    def test_temperature_not_recomputed(self):
        p=self.h;f=[[.5,.5],[.5,.5]]
        s=state(p.layout,[2,2],f,temperature=[1,1e9])
        op=p.opacity(s)
        np.testing.assert_array_equal(op[0],op[1])

    def test_readonly_and_detached(self):
        p=self.h;k=p.sigma_cm2
        self.assertFalse(k.flags.writeable)
        k.setflags(write=True);k[:]=0
        self.assertGreater(p.sigma_cm2.max(),0.)
        self.assertFalse(p.opacity(state(p.layout,[1],[[1,0]])).flags.writeable)
        g=p.grid.edges_eV;g.setflags(write=True);g[0]=.1
        self.assertEqual(p.grid.edges_eV[0],1.)

    def test_bad_backend_and_threads(self):
        p=self.h;s=state(p.layout,[1],[[1,0]])
        for kw in ({"backend":"foo"},{"threads":True},{"threads":0},{"threads":1.2},{"backend":"numpy","threads":2}):
            with self.subTest(kw=kw),self.assertRaises(ValueError):p.opacity(s,**kw)

    def test_mutated_state_rejected(self):
        p=self.h;s=state(p.layout,[1],[[1,0]])
        s.fractions.setflags(write=True);s.fractions[0]=[.2,.3]
        for b in ("native","numpy"):
            with self.assertRaises(ValueError):p.opacity(s,backend=b)

    def test_overflow_rejected(self):
        p=self.he;s=state(p.layout,[1e308],[[0,1,1,0,0]],[1,1e308])
        for b in ("native","numpy"):
            with self.assertRaises(ValueError):p.opacity(s,backend=b)

    def test_radial_analytic(self):
        p=self.h;grid=SphericalShellGrid([0,1e18,3e18,4e18]);s=state(p.layout,[1,5,1],[[1,0],[.2,.8],[0,1]])
        source=grouped(p.grid);r=p.transport(grid,s,source)
        expected=np.exp(-3e18*p.sigma_cm2[0])*source.photon_rate_s
        np.testing.assert_allclose(r.photons.escaped_photon_rate_s,expected,rtol=1e-12)
        self.assertLess(np.max(abs(r.photons.group_relative_closure)),1e-12)
        self.assertTrue(np.array_equal(r.energy_edges_eV,p.grid.edges_eV))

    def test_radial_grid_and_layout_mismatch(self):
        p=self.h;grid=SphericalShellGrid([1,2]);s=state(p.layout,[1],[[1,0]])
        wrong=EnergyGrid(p.grid.edges_eV*1.0001)
        with self.assertRaisesRegex(ValueError,"source energy grid mismatch"):p.transport(grid,s,grouped(wrong))
        with self.assertRaises(ValueError):p.transport(SphericalShellGrid([1,2,3]),s,grouped(p.grid))
        with self.assertRaises(ValueError):p.transport(grid,state(self.he.layout,[1],[[1,0,1,0,0]]),grouped(p.grid))

    def test_radial_native_numpy(self):
        p=self.full;s=random_state(p.layout,32);grid=SphericalShellGrid(np.linspace(0,1e18,33));source=grouped(p.grid)
        a=p.transport(grid,s,source);b=p.transport(grid,s,source,backend="numpy")
        np.testing.assert_allclose(a.opacity_cm1,b.opacity_cm1,rtol=1e-12,atol=0)
        scale=source.photon_rate_s
        self.assertLess(np.max(abs(a.photons.face_photon_rate_s-b.photons.face_photon_rate_s)/scale),1e-12)
        self.assertLess(np.max(abs(a.photons.group_relative_closure)),1e-12)


if __name__=="__main__":unittest.main()

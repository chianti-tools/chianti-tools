"""Compton synthetic contracts; no redistributed atomic tables required."""
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.compton import SIGMA_T, REST_EV, EV_ERG, KB_ERG_K
from test_m12_5b import fixture

@pytest.fixture
def kernel(tmp_path):
    t=np.geomspace(1e-7,100,101);e=t.copy();i,j=np.indices((101,101))
    tt,ee=np.broadcast_arrays(t[:,None],e[None,:]); a=np.stack((i+1,j+1,tt,1/tt,ee,4*tt-ee),axis=-1).reshape(-1,6)
    p=tmp_path/'coheat.dat'; np.savetxt(p,a,fmt='%.17g')
    return rt.XstarComptonKernel(p)


def test_thomson_mono_and_sign():
    e=100.;tc=e*EV_ERG/(4*KB_ERG_K);t=np.array([tc/2,tc,2*tc]);w=np.full((3,1),2.)
    r=rt.compton_rates(t,[5.]*3,rt.ComptonRadiation(np.full((3,1),e),w))
    np.testing.assert_allclose(r.net_power,10*SIGMA_T*(e-4*KB_ERG_K*t/EV_ERG)/REST_EV,atol=1e-41,rtol=2e-15)
    assert r.net_power[0]>0 and abs(r.net_power[1])<1e-40 and r.net_power[2]<0
    np.testing.assert_allclose(r.thomson_temperature_K,tc)


def test_two_component_cancellation_and_scaling():
    rad=rt.ComptonRadiation([[1,1000]],[[4.,2.]])
    a=rt.compton_rates([1e5],[100.],rad);b=rt.compton_rates([1e5],[1000.],rt.ComptonRadiation(rad.energy_eV,rad.energy_intensity_erg_cm2_s*10))
    assert a.heating[0]>0 and a.cooling[0]>0
    np.testing.assert_allclose(b.net_power,a.net_power*100,rtol=2e-15)
    np.testing.assert_allclose(a.net_power,a.heating-a.cooling)


def test_dark_and_zero_electrons():
    r=rt.compton_rates([1e4,1e4],[100.,0.],rt.ComptonRadiation([[1e9],[10.]],[[0.],[1.]]))
    np.testing.assert_array_equal(r.net_power,0); assert np.isnan(r.thomson_temperature_K[0])


def test_sed_quadrature_and_radius():
    s=rt.SED.powerlaw(1.,100.,0.,luminosity_erg_s=1e40)
    rad=rt.ComptonRadiation.from_sed(s,[1.,10.],order=16)
    from chianti_tools.rt.sources import PC_CM
    np.testing.assert_allclose(rad.energy_intensity_erg_cm2_s.sum(axis=1),1e40/(4*np.pi*(PC_CM*np.array([1.,10.]))**2),rtol=1e-13)
    r=rt.compton_rates([1e4]*2,[1.]*2,rad)
    np.testing.assert_allclose(r.thomson_temperature_K,50.5*EV_ERG/(4*KB_ERG_K),rtol=1e-13)
    np.testing.assert_allclose(r.net_power[0],100*r.net_power[1],rtol=1e-13)


def test_group_approximation_is_explicit():
    f=rt.RadiationField([1.,100.],[[2.]],[[20.*EV_ERG]])
    rad=rt.ComptonRadiation.from_field(f);assert 'approximation' in rad.method
    np.testing.assert_allclose(rad.energy_eV,10.)
    with pytest.raises(ValueError):rt.ComptonRadiation.from_field(rt.RadiationField([1.,100.],[[2.]]))


def test_xstar_nodes_and_signed_interpolation(kernel):
    np.testing.assert_array_equal(kernel.evaluate(kernel.theta[:,None],kernel.epsilon[None,:]),kernel.kernel)
    t=np.sqrt(kernel.theta[5]*kernel.theta[6]);e=np.sqrt(kernel.epsilon[8]*kernel.epsilon[9]);
    np.testing.assert_allclose(kernel.evaluate(t,e),kernel.kernel[5:7,8:10].mean(),rtol=1e-13)
    r=rt.compton_rates([1e4],[1.],rt.ComptonRadiation([[100]],[[2.]]),backend='xstar',kernel=kernel)
    assert r.net_power[0]>0


def test_bounds_and_clipping(kernel):
    rad=rt.ComptonRadiation([[.001,100]],[[1.,3.]])
    with pytest.raises(ValueError):rt.compton_rates([1e4],[1.],rad,backend='xstar',kernel=kernel)
    r=rt.compton_rates([1e4],[1.],rad,backend='xstar',kernel=kernel,outside='clip');np.testing.assert_array_equal(r.outside_fraction,.25)
    with pytest.raises(ValueError):rt.compton_rates([1e4],[1.],rt.ComptonRadiation([[1e5]],[[1.]]))
    with pytest.raises(ValueError):rt.compton_rates([1e4],[1.],rad,backend='invalid')


def test_invalid_table(kernel,tmp_path):
    p=tmp_path/'bad.dat';p.write_text('1 1 1 1 1 1\n')
    with pytest.raises(ValueError):rt.XstarComptonKernel(p)


def test_thermal_wrapper():
    v,c=fixture(); rad=rt.ComptonRadiation([[100.]]*3,[[1.]]*3)
    r=rt.compton_thermal_diagnostics(v,c,rad)
    np.testing.assert_array_equal(r.total_heat,r.base.total_heat+r.compton.heating)
    np.testing.assert_array_equal(r.total_cooling,r.base.cooling.total_power+r.compton.cooling)
    np.testing.assert_allclose(r.net_power,r.base.net_power+r.compton.net_power,atol=1e-35,rtol=1e-12)
    np.testing.assert_allclose(r.heating_time_s,r.base.thermal_energy_density/r.total_heat)


def test_nonphysical_inputs():
    for e,w in [(0,1),(1,-1),(np.nan,1)]:
        with pytest.raises(ValueError):rt.ComptonRadiation([[e]],[[w]])
    rad=rt.ComptonRadiation([[10.]],[[1.]])
    with pytest.raises(ValueError):rt.compton_rates([1e4],[-1.],rad)
    with pytest.raises(ValueError):rt.compton_rates([1e4,1e4],[1.,1.],rad)

# Exercise the actual coupled solver with the new thermal wrapper, not only
# a fabricated result object. All rate and atomic fixtures are synthetic.
from test_m12_4i5 import model, inputs, sec, radiation


def test_coupled_compton_integration(model,kernel):
    d,a,m,k=model
    kin=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial')
    p=rt.FS10AugerKernels.prepare(d,kin,m)
    f=radiation(k.grid,8000.,1e9);l=k.layout
    c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12)
    c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    v=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,primary_bands=p,deposition=m)
    cooling=rt.IonCoolingTable(l,[1e4,1e8],np.full((2,l.nstages),1e-23))
    rad=rt.ComptonRadiation.from_field(f)
    z=rt.compton_thermal_diagnostics(v,cooling,rad,backend='xstar',kernel=kernel)
    assert z.compton.net_power[0]>0 and z.base.auger_heat[0]>0
    ref=rt.compton_rates([1e4],z.base.cooling.electron_density_cm3,rad,backend='xstar',kernel=kernel)
    np.testing.assert_array_equal(z.compton.net_power,ref.net_power)
    np.testing.assert_allclose(z.net_power,z.base.net_power+ref.net_power,rtol=1e-13)
    assert not z.net_power.flags.writeable

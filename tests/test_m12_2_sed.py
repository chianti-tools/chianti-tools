import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.sed import EV_ERG, H_ERG_S, HC_EV_A
from chianti_tools.rt.sources import PC_CM

@pytest.mark.parametrize('p',[-3,-1,0,1,3])
def test_powerlaw(p):
    s=rt.SED([1,100],[1,100.**p])
    f=lambda a: np.log(100) if a==0 else (100.**a-1)/a
    assert s.bolometric_luminosity()==pytest.approx(f(p+1),rel=1e-13)
    assert s.photon_rate()*EV_ERG==pytest.approx(f(p),rel=1e-13)
    g=rt.EnergyGrid.logarithmic(.1,1000,128,thresholds_eV=[13.6,54.4]).bin(s)
    assert g.luminosity_erg_s.sum()==pytest.approx(s.bolometric_luminosity(),rel=1e-13)
    assert g.photon_rate_s.sum()==pytest.approx(s.photon_rate(),rel=1e-13)
    assert np.isnan(g.mean_energy_eV[g.photon_rate_s==0]).all()

@pytest.mark.parametrize('fmt',['energy_LE','energy_photon','nu_Lnu','lambda_Llambda','log_nu_log_nuLnu'])
def test_formats(tmp_path,fmt):
    e=np.array([1.,10.,100.]); l=np.array([1e30,2e30,3e30]); nu=e*EV_ERG/H_ERG_S; w=HC_EV_A/e
    data={'energy_LE':(e,l),'energy_photon':(e,l/(e*EV_ERG)),'nu_Lnu':(nu,l*H_ERG_S/EV_ERG),'lambda_Llambda':(w,l*e/w),'log_nu_log_nuLnu':(np.log10(nu),np.log10(e*l))}[fmt]
    path=tmp_path/'sed'; np.savetxt(path,np.column_stack(data)); s=rt.SED.from_table(path,format=fmt)
    np.testing.assert_allclose(s.energy_eV,e,rtol=1e-13); np.testing.assert_allclose(s.luminosity_erg_s_eV,l,rtol=1e-13)

@pytest.mark.parametrize('mode',['bolometric','ionizing_luminosity','photon_rate','scale'])
def test_normalize(mode):
    s=rt.SED([1,100],[1,100]); t=s.normalized(mode,10)
    val={'bolometric':t.bolometric_luminosity(),'ionizing_luminosity':t.ionizing_luminosity(),'photon_rate':t.photon_rate(13.6),'scale':t.luminosity_erg_s_eV[0]}[mode]
    assert val==pytest.approx(10); assert s.luminosity_erg_s_eV[0]==1

def test_linear_zero():
    s=rt.SED([1,2],[0,1]); assert s.bolometric_luminosity()==pytest.approx(.5)
    assert s.photon_rate()*EV_ERG==pytest.approx(1-np.log(2))
    g=rt.EnergyGrid([1,1.5,2]).bin(s)
    assert g.photon_rate_s.sum()==pytest.approx(s.photon_rate())

def test_blackbody():
    T=40000; s=rt.SED.blackbody(T,luminosity_erg_s=1e40)
    mean=s.bolometric_luminosity()/s.photon_rate()/EV_ERG
    assert mean==pytest.approx(2.701178*8.617333262145e-5*T,rel=1e-4)

def test_history(tmp_path):
    p=tmp_path/'spectrum1'; p.write_text('header\n1e6 100 2 1 -15\n1e6 200 2 1 -15\n2e6 100 3 2 -15\n2e6 200 3 2 -15\n')
    h=rt.SEDHistory.from_starburst99(p); assert h.at_age(1) is h.spectra[0]
    np.testing.assert_allclose(h.at_age(1.5).luminosity_erg_s_eV,5.5*h.spectra[0].luminosity_erg_s_eV)
    np.testing.assert_allclose(h.at_age(1.5,interpolation='log').luminosity_erg_s_eV,np.sqrt(10)*h.spectra[0].luminosity_erg_s_eV)
    with pytest.raises(ValueError): h.at_age(0)
    with pytest.raises(ValueError): rt.SED.from_starburst99(p)

def test_source():
    s=rt.SED.powerlaw(1,1e5,-1,luminosity_erg_s=1e44); src=rt.PointSource(s,(1,0,0)); g=rt.EnergyGrid.logarithmic(1,1e5,64)
    f=src.thin_field([[2,0,0],[3,0,0]],g)
    np.testing.assert_allclose(f.photon_intensity_cm2_s[0],4*f.photon_intensity_cm2_s[1])
    u,xi=src.ionization_parameters([[2,0,0],[3,0,0]],10)
    assert u[0]==pytest.approx(4*u[1]); assert xi[0]==pytest.approx(s.ionizing_luminosity(13.605693122994,13605.693122994)/(10*PC_CM**2))
    with pytest.raises(ValueError): src.thin_field([[1,0,0]],g)

@pytest.mark.parametrize('e,l',[([0,1],[1,1]),([1,1],[1,1]),([1,2],[1,-1]),([1,2],[1,np.nan]),([1],[1])])
def test_invalid(e,l):
    with pytest.raises(ValueError): rt.SED(e,l)

def test_broken():
    s=rt.SED.broken_powerlaw([1,10,100],[-1,1],luminosity_erg_s=10)
    assert s.bolometric_luminosity()==pytest.approx(10)
    assert s.evaluate(10)==pytest.approx(s.evaluate(1)/10)

@pytest.mark.parametrize('fmt',['nu_nuFnu','nu_Fnu','energy_FE','energy_photon'])
def test_relative_shape(tmp_path,fmt):
    from chianti_tools.rt.sed import RYD_EV
    e=np.array([1.,10.,100.,20000.]); l=1/e
    nu=e*EV_ERG/H_ERG_S
    x,y={'nu_nuFnu':(nu,e*l),'nu_Fnu':(nu,l*H_ERG_S/EV_ERG),'energy_FE':(e,l),'energy_photon':(e,l/(e*EV_ERG))}[fmt]
    p=tmp_path/'shape'; np.savetxt(p,np.c_[x,y],header='4',comments='')
    s=rt.SED.from_shape(p,format=fmt,ionizing_luminosity_erg_s=1.567e45)
    assert s.ionizing_luminosity(RYD_EV,1000*RYD_EV)==pytest.approx(1.567e45,rel=1e-13)
    np.testing.assert_allclose(s.luminosity_erg_s_eV/s.luminosity_erg_s_eV[0],l/l[0],rtol=1e-13)
    t=s.with_ionizing_luminosity(2*1.567e45)
    np.testing.assert_allclose(t.luminosity_erg_s_eV,2*s.luminosity_erg_s_eV,rtol=1e-13)
    p.write_text(p.read_text().replace('4\n','5\n',1))
    with pytest.raises(ValueError): rt.SED.from_shape(p,format=fmt,ionizing_luminosity_erg_s=1e45)

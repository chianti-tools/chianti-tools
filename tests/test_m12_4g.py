"""M12.4g regression: conservative primary power, CX and nonlinear feedback."""
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.coupled import reaction_residual
from chianti_tools.rt.sed import EV_ERG

ROOT=Path(__file__).resolve().parents[1]

@pytest.fixture(scope='module')
def model():
    l=rt.IonLayout((1,2));d=rt.PhotoCrossSections(ROOT/'atomic');a=rt.AugerProbabilities(ROOT/'atomic/auger/table2');dep=rt.HighEnergySecondary()
    g=rt.EnergyGrid.logarithmic(1,1e5,128,thresholds_eV=rt.primary_electron_thresholds(d,l,dep.electron_edges_eV))
    b=a.kernels(d,l,g,missing='single');p=rt.PrimaryElectronBands.prepare(d,b,dep.electron_edges_eV)
    c=[1e-14,0,1e-14,1e-15,0];r=[0,3e-13,0,1e-12,2e-12]
    tab=rt.ElectronRateTable(l,[100,1e6],[c,c],[r,r],np.zeros((2,5)),'synthetic')
    return l,d,a,dep,g,b,p,tab


def field(g,energy=1000.,flux=1e9):
    e=g.edges_eV;j=np.searchsorted(e,energy,side='right')-1
    p=np.zeros((1,len(e)-1));p[0,j]=flux
    return rt.RadiationField(e,p,p*energy*EV_ERG)


def test_band_power_moments(model):
    l,d,a,dep,g,b,p,tab=model
    for E in [20.,100.,313.,314.,325.,1e3,9e4]:
        f=field(g,E);r=p.rates(f);_,h=b.base.rates(f)
        assert np.allclose(r.sum(axis=1),h,rtol=3e-13,atol=0)
        # Independently contract the shell's midpoint sigma against the
        # monochromatic photon moment, using its actual threshold and band.
        j=np.searchsorted(g.edges_eV,E,side='right')-1;mid=np.sqrt(g.edges_eV[j])*np.sqrt(g.edges_eV[j+1]);expect=np.zeros_like(r)
        from chianti_tools.rt.spectral import _fit,_native
        for z in l.atomic_numbers:
            for q in range(z):
                for _,ll,fit in d._partial[z,q]:
                    if E>=fit[0]:
                        k=0 if E-fit[0]<dep.minimum_eV else 1
                        expect[0,k,l.stage_index(z,q)]+=1e9*_fit(_native(None),[mid],fit,95,ll)[0]*(E-fit[0])*EV_ERG
        assert np.allclose(expect,r,rtol=3e-13,atol=0)


def test_moments_and_edges_required(model):
    l,d,a,dep,g,b,p,tab=model
    with pytest.raises(ValueError,match='energy moments'):p.rates(rt.RadiationField(g.edges_eV,field(g).photon_intensity_cm2_s))
    g0=rt.EnergyGrid.logarithmic(1,1e5,16,thresholds_eV=d.thresholds(l,model='subshell'))
    b0=a.kernels(d,l,g0,missing='single')
    with pytest.raises(ValueError,match='electron-band boundaries'):rt.PrimaryElectronBands.prepare(d,b0,dep.electron_edges_eV)
    with pytest.raises(ValueError,match='storage exceeds'):rt.PrimaryElectronBands.prepare(d,b,dep.electron_edges_eV,max_kernel_bytes=1)


@pytest.mark.parametrize('x,he0',[(0.,1.),(.2,.7),(.99,0.),(1.,0.)])
def test_secondary_budget_and_targets(model,x,he0):
    l,d,a,dep,g,b,p,tab=model
    state=rt.PlasmaState(l,[1e4],[100],[1.,.083],[[1-x,x,he0,1-he0,0.]])
    # Use explicit per-stage powers, not primary photo rates.
    r=np.ones((1,2,5))*1e-20
    s=rt.secondary_feedback(state,r,dep)
    assert np.all(s.frequencies_s>=0)
    total=s.band_power_erg_cm3_s.sum(axis=1)
    assert np.allclose(total,s.hydrogen_ionization_power+s.helium_ionization_power+s.heat_power+s.unresolved_power,rtol=2e-15)
    assert s.unresolved_power[0]>=s.band_power_erg_cm3_s[0,0]*(1-1e-14)
    if he0==0:assert s.helium_ionization_power[0]==0
    if x==1:assert s.hydrogen_ionization_power[0]==0 and s.helium_ionization_power[0]==0


def test_external_band_table(model):
    l,d,a,dep,g,b,p,tab=model
    edges=[0,13.6,24.6,300,np.inf];xs=[0,.5,1.]
    values=np.zeros((3,4,3));values[:,:,2]=.2;values[0,1:,0]=.2;values[0,2:,1]=.1;values[1,:,:2]=values[0,:,:2]/2
    m=rt.SecondaryDepositionTable(edges,xs,values,'synthetic test table')
    assert np.allclose(m.fractions(np.array([.25]))[0],(values[0]+values[1])/2)
    grid=rt.EnergyGrid.logarithmic(1,1e5,32,thresholds_eV=rt.primary_electron_thresholds(d,l,edges))
    br=a.kernels(d,l,grid,missing='single');pb=rt.PrimaryElectronBands.prepare(d,br,edges)
    result=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],br,field(grid,100.),primary_bands=pb,deposition=m,feedback_damping=1)
    assert result.secondary.hydrogen_ionization_power[0]>0
    assert result.secondary.helium_ionization_power[0]>0
    assert result.stationarity_residual[0]<=1e-9
    bad=values.copy();bad[0,0,0]=.1
    with pytest.raises(ValueError,match='below threshold'):rt.SecondaryDepositionTable(edges,xs,bad,'test')
    bad=values.copy();bad[0,1,0]=1
    with pytest.raises(ValueError,match='conserve energy'):rt.SecondaryDepositionTable(edges,xs,bad,'test')


def make_cx(tmp_path,negative=False,scale=1e-3):
    p=tmp_path/'CHXDAT.txt';p.write_text('Charge Transfer Data v5.2.0\n4\nH I\n1\n01 02 02 01 01 2 5 '+str(scale)+' 0 '+('-2 -1' if negative else '0 0')+' 0\nHe I\n0\nH II\n1\n01 02 01 01 01 2 5 '+str(scale*.2)+' 0 0 0 0\nHe II\n0\n')
    return rt.ChargeExchangeFits(p)


def test_cx_invalid_distinct_from_outside(tmp_path,model):
    l,*_=model;cx=make_cx(tmp_path,True)
    with pytest.raises(ValueError,match='invalid evaluated'):cx.evaluate(l,[100.],outside='zero')
    k,v,m,diag=cx.evaluate(l,[100.,1e4,1e6],outside='zero',invalid='zero',return_diagnostics=True)
    assert diag['invalid_fit'].sum()==1 and diag['within_fit_range'].sum()==4
    assert np.all(v[~m]==0.)
    with pytest.raises(ValueError,match='outside fit'):cx.evaluate(l,[1e6],invalid='zero')


def test_cx_parser_truncation(tmp_path):
    p=tmp_path/'CHXDAT.txt';p.write_text('Charge Transfer Data v5.2.0\n4\nH I\n4\n')
    with pytest.raises(ValueError):rt.ChargeExchangeFits(p)


@pytest.mark.parametrize('method',['native','reduced'])
def test_coupled_stationary_budget(model,tmp_path,method):
    l,d,a,dep,g,b,p,tab=model;cx=make_cx(tmp_path);rad=field(g,1000.,1e12)
    r=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,rad,charge_exchange=cx,primary_bands=p,deposition=dep,cx_method=method,feedback_damping=1)
    assert r.feedback_iterations>1 and r.stationarity_residual[0]<=1e-9 and r.feedback_rate_error[0]<=1e-9
    assert np.allclose(r.absorbed_photon_power,r.unresolved_shell_binding_power+r.secondary.band_power_erg_cm3_s.sum(axis=1),rtol=2e-14)
    assert r.equilibrium.relative_charge_error[0]<2e-10
    assert np.all(r.cx_events_cm3_s>=0) and np.any(r.cx_events_cm3_s>0)
    assert r.secondary.hydrogen_ionization_power[0]>0
    audit=rt.audit_auger_coverage(d,a,b,rad,r.equilibrium.state)
    assert np.allclose(audit['single_events_cm3_s']+audit['multiple_events_cm3_s'],audit['total_absorption_cm3_s'],rtol=2e-14)


def test_native_and_reduced_agree(model,tmp_path):
    l,d,a,dep,g,b,p,tab=model;cx=make_cx(tmp_path);rad=field(g,1000.,1e12)
    kw=dict(charge_exchange=cx,primary_bands=p,deposition=dep,feedback_damping=1)
    n=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,rad,**kw)
    r=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,rad,cx_method='reduced',**kw)
    assert np.max(abs(n.equilibrium.state.fractions-r.equilibrium.state.fractions))<1e-8


def test_dark_feedback_and_failure(model,tmp_path):
    l,d,a,dep,g,b,p,tab=model;cx=make_cx(tmp_path)
    dark=field(g,1000.,0.)
    r=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,dark,charge_exchange=cx,primary_bands=p,deposition=dep)
    assert r.feedback_iterations==1 and np.all(r.secondary.frequencies_s==0) and np.all(r.absorbed_photon_power==0)
    with pytest.raises(ValueError,match='did not converge'):
        rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,field(g,1000.,1e12),charge_exchange=cx,primary_bands=p,deposition=dep,feedback_maxiter=1)


def test_stiff_cx_explicit_reduced(model,tmp_path):
    l,d,a,dep,g,b,p,tab=model;cx=make_cx(tmp_path,scale=1.);rad=field(g,1000.,1e12)
    kw=dict(charge_exchange=cx,primary_bands=p,deposition=dep,feedback_damping=1)
    with pytest.raises(ValueError,match='status 5'):
        rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,rad,cx_maxiter=5,**kw)
    r=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,.083],b,rad,cx_method='reduced',**kw)
    assert r.stationarity_residual[0]<1e-9
    assert r.feedback_rate_error[0]<1e-9

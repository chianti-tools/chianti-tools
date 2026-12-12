"""Manufactured tests for source-specific Athena++ diagnostic reconstruction."""
import numpy as np
import pytest
from chianti_tools.rt.superwind_audit import (
    PC, MP, KB, RHO_UNIT, PRESSURE_UNIT, V_UNIT, Z_PRIORITY, shell_volumes,
    reconstruct_eos, normalize_fractions, read_input, HistoricalCooling,
    stellar_luminosity, read_pair)
from chianti_tools.rt.cooling import _filename


def populations(n=2, stripped=False):
    blocks=[]
    for z in Z_PRIORITY:
        f=np.zeros((n,z+1)); f[:,-1 if stripped else 0]=1; blocks.append(f)
    return np.concatenate(blocks,axis=1)


def abundance():
    a=np.zeros(30); a[0]=1.; a[1]=.1; a[5]=.001; a[2]=.0001
    return a


def test_units():
    np.testing.assert_allclose([RHO_UNIT,V_UNIT,PRESSURE_UNIT], [6.768109983980882e-23,97779.22216807892,6.470838544802988e-13],rtol=1e-15)


def test_shell_partition():
    edges=np.array([1.,1.2,7.,250.]); v=shell_volumes(edges[:-1],edges[1:]); assert np.isclose(v.sum(),4*np.pi/3*PC**3*(250**3-1),rtol=1e-15)
    np.testing.assert_allclose(shell_volumes(edges[:-1],edges[1:],1e-6),v*1e-6/(4*np.pi),rtol=1e-15)


def test_invalid_shell():
    with pytest.raises(ValueError): shell_volumes(2,1)
    with pytest.raises(ValueError): shell_volumes(1,2,-1)


def test_fixed_eos():
    a=abundance(); rho=np.array([1.,3.]); p=rho*KB*1e4/(.61*MP*V_UNIT**2)
    d=reconstruct_eos(rho,p,populations(),a,nei=False)
    np.testing.assert_allclose(d['temperature_K'],1e4,rtol=1e-15)
    np.testing.assert_allclose(d['ne'],rho*RHO_UNIT/(1.16*MP),rtol=1e-15)
    assert np.all(d['ne_ionic']==0) and np.all(d['mu']==.61)


def test_multispecies_eos():
    a=abundance(); rho=np.array([1.,3.]); f=populations(stripped=True); electrons=1+.1*2+.001*6
    mu=1/(.76*(a.sum()+electrons)); p=rho*KB*2e4/(mu*MP*V_UNIT**2)
    d=reconstruct_eos(rho,p,f,a,nei=True)
    np.testing.assert_allclose(d['mu'],mu,rtol=1e-15)
    np.testing.assert_allclose(d['ne'],d['nH']*electrons,rtol=1e-15)
    np.testing.assert_allclose(d['temperature_K'],2e4,rtol=1e-15)


def test_mu_bounds():
    d=reconstruct_eos([1,2],[1,1],populations(),abundance(),nei=True,mu_ceiling=.8)
    np.testing.assert_array_equal(d['mu'],.8); np.testing.assert_array_equal(d['ne'],0.)


def test_population_validation():
    f=populations(); f[:,0]=1+1e-7
    np.testing.assert_array_equal(normalize_fractions(f),populations())
    with pytest.raises(ValueError): normalize_fractions(np.zeros_like(f))
    with pytest.raises(ValueError): normalize_fractions(-f)


@pytest.fixture
def historical(tmp_path):
    # Positive synthetic tables, intentionally nonuniform printed log knots.
    for d in ('cooling','cie_ion_fractions','pie_rates'): (tmp_path/d).mkdir()
    grid=np.array([1e4,1.05e4,1.2e4]); a=abundance()
    for z in range(1,31):
        values=1e-24*(np.arange(z+2)+1)[None,:]*np.array([1.,2.,8.])[:,None]
        np.savetxt(tmp_path/'cooling'/_filename(z),np.column_stack([grid,values]))
        if z in Z_PRIORITY:
            f=np.zeros((2,z+1)); f[:,z]=1 # N=Z neutral
            np.savetxt(tmp_path/'cie_ion_fractions'/f'cie_Z{z:02d}.dat',np.column_stack([[4.,5.],f]))
            g=np.zeros((2,1+4*(z+1))); g[:,0]=[4,5];g[:,-1]=z*1e-20
            np.savetxt(tmp_path/'pie_rates'/f'pie_Z{z:02d}.dat',g)
    return HistoricalCooling(tmp_path,a)


def test_cie_historical_uniform_grid(historical):
    c=historical; t=np.array([1e4,1.05e4,1.1e4,1.2e4,2.4e4,1e3]); y=c.cie(t)
    np.testing.assert_allclose(y[:2],c.aggregate[:2],rtol=1e-13)
    assert y[2]!=pytest.approx(c.cie_printed(t)[2],rel=1e-4,abs=0.)
    np.testing.assert_allclose(y[3:5],c.aggregate[-1]*np.sqrt(t[3:5]/1.2e4),rtol=1e-14)
    assert y[-1]==0


def test_nei_printed_grid_and_extra(historical):
    c=historical; t=np.array([1e4,1.2e4]); f=populations(stripped=True); ten,extra=c.nei(t,f)
    want=sum(c.a[z-1]*(z+1) for z in Z_PRIORITY)*1e-24*np.array([1.,8.]);
    np.testing.assert_allclose(ten,want,rtol=1e-14)
    np.testing.assert_allclose(extra,c.a[2]*5e-24*np.array([1.,8.]),rtol=1e-14)
    assert 3 in c.cie_fallback and len(c.cie_fallback)==20


def test_photoheating_dilution(historical):
    c=historical; f=populations(); nH=np.array([1.,1.]); h=c.thin_heating(nH,[1.,2.],f)
    expected=sum(c.a[z-1]*z for z in Z_PRIORITY)*1e-20
    np.testing.assert_allclose(h,expected*np.array([1.,.25]),rtol=1e-14)
    np.testing.assert_array_equal(c.thin_heating(nH,[1.,2.],populations(stripped=True)),0.)


def test_fixed_stellar_luminosity(tmp_path):
    # Constant L_nu gives an analytic band integral even outside native knots.
    p=tmp_path/'sed.dat'; wavelength=np.array([100.,1000.]); lnu=1e22
    ll=lnu*2.99792458e18/wavelength**2
    np.savetxt(p,np.column_stack([np.ones(2)*1e6,wavelength,np.log10(ll),np.log10(ll),np.zeros(2)]))
    d=stellar_luminosity(p,1.,1e5)
    np.testing.assert_allclose(d['luminosity_erg_s'],lnu*(1e5-1)*1.602176634e-12/6.62607015e-27,rtol=5e-14)
    assert d['endpoint_extension'] and d['age_yr']==1e6


def test_input_parser(tmp_path):
    p=tmp_path/'input.in';p.write_text('<cooling>\n# ignored=2\ncooling_factor = 1.0 # comment\n<nei>\nenabled = true\n')
    assert read_input(p)=={'cooling':{'cooling_factor':'1.0'},'nei':{'enabled':'true'}}


def test_hdf5_pair_order_and_mismatch(tmp_path):
    h5py=pytest.importorskip('h5py'); p=tmp_path/'p.h5';u=tmp_path/'u.h5'
    def write(path,dataset,var):
        with h5py.File(path,'w') as h:
            h.attrs.update(Coordinates=np.bytes_('spherical_polar'),Time=.1,NumCycles=3,NumMeshBlocks=2,MeshBlockSize=[2,1,1],RootGridSize=[4,1,1],MaxLevel=0,VariableNames=np.array([var],dtype='S'),DatasetNames=np.array([dataset],dtype='S'))
            h['LogicalLocations']=[[1,0,0],[0,0,0]];h['Levels']=[0,0];h['x1f']=[[3.,4.,5.],[1.,2.,3.]];h['x1v']=[[3.5,4.5],[1.5,2.5]];h['x2f']=[[1.,2.],[1.,2.]];h['x3f']=[[0.,1.],[0.,1.]];h[dataset]=np.array([3.,4.,1.,2.]).reshape(1,2,1,1,2)
    write(p,'prim','rho');write(u,'user_out_var','mu_local');s=read_pair(p,u)
    np.testing.assert_array_equal(s['r'],[1.5,2.5,3.5,4.5]); np.testing.assert_array_equal(s['prim']['rho'],[1,2,3,4]);
    with h5py.File(u,'a') as h: h.attrs['Time']=.2
    with pytest.raises(ValueError,match='metadata mismatch'): read_pair(p,u)


def synthetic_snapshot(historical, temperature, *, nei=True, heated=True, rt_on=True):
    from chianti_tools.rt.superwind_audit import SYMBOLS
    f=populations(len(temperature)); cfg={
        'ionization':{'ion_fraction_mode':'nei' if nei else 'cie'},
        'cooling':{'enable_cooling':'GnatFerland2012','cooling_mode':'ion_by_ion_NEI' if nei else 'ion_by_ion_CIE','cooling_factor':'1','wind_tracer_min':'-1','use_G17_cold':'false','metallicity':'1','x_H':'.76'},
        'photoheating':{'enable_photoheating':'Verner96' if heated else 'none','photoheating_factor':'1','wind_tracer_min':'-1','metallicity':'1','r_floor_pc':'1e-6'},
        'nei':{**{key:'true' for key in ('use_multispecies_eos','use_multispecies_eos_in_source_terms','use_multispecies_eos_in_hydro_temperature')},'mu_floor':'.5','mu_ceiling':'1.4'},
        'problem/ssc_superwind':{'geometry':'spherical','injection_mode':'boundary','mu':'.61'},
        'radiation_transfer':{'enabled':'true' if rt_on else 'false','attenuate_photoheating':'true'},'compton':{'enabled':'false'},
        'mesh':{'x2min':'1','x2max':'2','x3min':'0','x3max':'1'}}
    n=len(temperature); rho=np.ones(n); mu=min(1.4,1/(.76*historical.a.sum())) if nei else .61
    p={'rho':rho,'press':rho*np.asarray(temperature)*KB/(mu*MP*V_UNIT**2)};u={};i=1;j=0
    for z,s in zip(Z_PRIORITY,SYMBOLS):
        for q in range(z+1):
            u[f'f_{s}{q}'+('p' if q else '')]=f[:,j+q];p[f'r{i+z-q}']=f[:,j+q]
        i+=z+1;j+=z+1
    u.update(rt_heat_scale=np.full(n,.1),rt_luminosity_scale=np.full(n,2.),mu_local=np.full(n,mu),ne_local=np.zeros(n),cooling_rate=np.zeros(n),cooling_lambda=np.zeros(n),photoheating_rate=np.zeros(n),net_heating_rate=np.zeros(n))
    s=dict(prim=p,uov=u,r=np.arange(n)+1.5,lo=np.arange(n)+1.,hi=np.arange(n)+2.)
    return s,cfg


def test_rt_diagnostic_and_thin_request_are_separate(historical):
    from chianti_tools.rt.superwind_audit import audit_snapshot
    s,cfg=synthetic_snapshot(historical,[1.1e4,2e4]);d=audit_snapshot(s,historical,cfg)
    assert np.all(d['heat_thin']>0)
    np.testing.assert_allclose(d['heat_diagnostic'],d['heat_thin']*.2,rtol=1e-15)
    assert 'applied_heating' not in d
    cfg['radiation_transfer']['enabled']='false';d=audit_snapshot(s,historical,cfg)
    np.testing.assert_allclose(d['heat_diagnostic'],d['heat_thin'],rtol=1e-15)


def test_cutoff_is_not_a_cold_cooling_model(historical):
    from chianti_tools.rt.superwind_audit import audit_snapshot
    s,cfg=synthetic_snapshot(historical,[9990.,10000.0001,11000.],nei=False,heated=False,rt_on=False);d=audit_snapshot(s,historical,cfg)
    np.testing.assert_array_equal(d['floor_ambiguous'],[False,True,False])
    assert d['active_expected'][0]==0 and d['active_expected'][2]>0
    assert d['cooling_uncut'][0]>0

"""Independent synthetic electron cooling checks, no external database."""
import numpy as np
import pytest
from chianti_tools import rt, io
from chianti_tools.rt.chianti_cooling import _Ion, _upsilon, _K, _EV, _CM_EV, _EA_CONST, _RYD


def atom(three=False):
    levels=[io.Level(i+1,'','',1,'S',0.,g,e,e,e) for i,(g,e) in enumerate([(2,0.),(4,10000.),(6,25000.)][:3 if three else 2])]
    pairs=[(1,2,2.)]+([(1,3,.7),(2,3,1.3)] if three else [])
    cols=[io.CollisionTransition(l,u,(levels[u-1].energy-levels[l-1].energy)*_CM_EV/_RYD,0.,0.,2,1.,np.array([0.,.5,1.]),np.full(3,v),'scups') for l,u,v in pairs]
    rad=[io.RadiativeTransition(1,2,0.,0.,1.)]+([io.RadiativeTransition(2,3,-6000.,0.,2.)] if three else [])
    return _Ion(levels,rad,cols)

@pytest.mark.parametrize('typ',range(1,7))
def test_bt(typ):
    t=np.array([1e3,1e5,1e7]);u=_K*t/(_EV*_RYD);c=2.; y=.3
    row=io.CollisionTransition(1,2,1.,0.,0.,typ,c,np.array([0.,.5,1.]),np.full(3,y),'scups')
    ref=[y*np.log(u+np.e),np.full(3,y),y/(u+1),y*np.log(u+c),y/u,np.full(3,10**y)][typ-1]
    np.testing.assert_allclose(_upsilon(row,t),ref,rtol=1e-14)


def test_two_level():
    m=atom();t=2e4;de=10000*_CM_EV*_EV
    down=_EA_CONST*2/4/np.sqrt(t);up=2*down*np.exp(-de/(_K*t))
    assert m.two_photon==1
    np.testing.assert_allclose(m.low_density([t]),up*de,rtol=1e-14)
    for ne in (1e-3,1e2,1e7,1e10):
        rad,coll,p=m.finite_density(t,ne);p1=ne*up/(1+ne*(up+down));np.testing.assert_allclose(p,[1-p1,p1],rtol=1e-12);np.testing.assert_allclose(rad,p1*de/ne,rtol=1e-12);np.testing.assert_allclose(coll,rad,rtol=1e-7)


def test_multilevel():
    m=atom(True);t=3e4;ne=1e6;u,d=m.coefficients([t]);u=u[0];d=d[0];a=np.zeros((3,3))
    for l,k,v,w in zip(m.cl,m.cu,u,d):a[k,l]+=ne*v;a[l,k]+=ne*w
    for l,k,v in zip(m.rl,m.ru,m.a):a[l,k]+=v
    a-=np.diag(a.sum(0));a[-1]=1;p=np.linalg.solve(a,[0.,0.,1.]);rad,coll,actual=m.finite_density(t,ne)
    np.testing.assert_allclose(actual,p,rtol=1e-12);np.testing.assert_allclose(rad,coll,rtol=1e-12)
    np.testing.assert_allclose(m.finite_density(t,1e-3)[0],m.low_density([t])[0],rtol=1e-8)


def test_table():
    l=rt.IonLayout((1,2));a=np.arange(30,dtype=float).reshape(2,5,3)*1e-23;a[:,[1,4]]=0;a[:,2,0]=0
    tab=rt.ChiantiCoolingTable(l,[1e4,1e6],a,missing_cel=[False,False,True,False,False]);np.testing.assert_array_equal(tab.evaluate([1e4,1e6]),a)
    s=rt.PlasmaState(l,[1e4,1e5],[100,200],[1,.1],[[.4,.6,.2,.3,.5]]*2);r=tab.volume_rates(s);n=s.hydrogen_density_cm3[:,None]*s.fractions*np.repeat([1,.1],[2,3]);ne=n@np.array([0,1,0,1,2]);p=n[:,:,None]*ne[:,None,None]*tab.evaluate(s.temperature_K)
    np.testing.assert_allclose(r.total_power,p.sum((1,2)));np.testing.assert_allclose(r.line_power,p[:,:,0].sum(1));assert r.missing_cel[2];assert not r.total_power.flags.writeable
    with pytest.raises(ValueError):tab.evaluate(1e7)
    with pytest.raises(ValueError):rt.ChiantiCoolingTable(l,[1e4,1e6],a,density_cm3=1).volume_rates(s)


def test_trap():
    m=atom();m.a[:]=0
    with pytest.raises(ValueError,match='radiative path'):m.low_density([1e4])


def raw_hydrogen(root):
    (root/'VERSION').write_text('11.0.2\n'); (root/'ip').mkdir(); (root/'ip/chianti.ip').write_text('1 1 109678.77\n-1\n');base=root/'h/h_1/h_1';base.parent.mkdir(parents=True)
    base.with_suffix('.elvlc').write_text('1 1s 2 S 0.5 0.0 0.0\n2 2s 2 S 0.5 80000.0 80000.0\n-1\n')
    base.with_suffix('.wgfa').write_text('1 2 0.0 0.0 8.0\n-1\n');base.with_suffix('.scups').write_text('1 2 0.729 0.0 0.0 4 2 1.0\n0 .25 .75 1\n1 1 1 1\n-1\n')
    base.with_suffix('.diparams').write_text('1 1 4 1 0\n2 0 .25 .75 1\n13.6 0 1 2 3\n-1\n')
    rr=root/'h/h_2/h_2.rrparams';rr.parent.mkdir(parents=True);rr.write_text('3\n'+f'{1:5d}{2:5d}{1e-12:12.5e}{.7:12.5e}\n-1\n');return base


def test_raw_provider(tmp_path):
    base=raw_hydrogen(tmp_path);l=rt.IonLayout((1,));t=np.array([1e4,2e4,1e6]);p=rt.ChiantiCooling(tmp_path);table=p.prepare_table(l,t);ip=p.provider._ip[1,0]*_EV
    ref=rt.ChiantiElectronRates(tmp_path).prepare_table(l,t,fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',quadrature='split',ngl=24,temperature_scope='nonrelativistic')
    np.testing.assert_allclose(table.coefficients[:,0,1]/ip,ref.collisional_cm3_s[:,0],rtol=1e-14);assert np.all(table.coefficients[:,0,2]==0);assert np.all(table.coefficients[:,0,0]>0);assert np.all(table.coefficients[:,1]==0);assert len(table.source_sha256)==5
    de=80000*_CM_EV*_EV; expected=_EA_CONST/2/np.sqrt(t)*np.exp(-de/(_K*t))*de;np.testing.assert_allclose(table.coefficients[:,0,0],expected,rtol=1e-14)
    fixed=p.prepare_table(l,t,density_mode='fixed_density',electron_density_cm3=50.);assert np.all(fixed.coefficients[:,0,0]<=table.coefficients[:,0,0]);s=rt.PlasmaState(l,[2e4],[100.],[1.],[[.5,.5]]);assert fixed.volume_rates(s).total_power[0]>0
    inv=rt.inventory_chianti_cooling(tmp_path,l);assert inv['version']=='11.0.2' and inv['stages']['h_1']['scups']
    # Type 6 log-strength arrays may begin with -1, not a record terminator.
    from chianti_tools.rt.chianti_cooling import _read_scups
    sc=base.with_suffix('.scups');sc.write_text('1 2 0.729 0.0 0.0 4 6 1.0\n0 .25 .75 1\n-1 -1.2 -1.3 -1.4\n-1\n');assert _read_scups(sc)[0].scaled_y[0]==-1;assert p.prepare_table(l,t).coefficients[0,0,0]>0
    sc.write_text('1 2 0.729 0.0 0.0 4 2 1.0\n0 .25 .75 1\n1 1 1 1 1\n-1\n')
    with pytest.raises(ValueError,match='excess SCUPS'):p.prepare_table(l,t)
    base.with_suffix('.scups').unlink()
    with pytest.raises(ValueError,match='CEL Z=1'):p.prepare_table(l,t)
    partial=p.prepare_table(l,t,missing='partial');assert partial.missing_cel[0] and (1,0) in partial.issues;assert np.all(partial.coefficients[:,0,0]==0);np.testing.assert_array_equal(partial.coefficients[:,:,1:],table.coefficients[:,:,1:])
    base.with_suffix('.diparams').unlink()
    with pytest.raises(FileNotFoundError):p.prepare_table(l,t,missing='partial')


def test_nonconstant_splines():
    from scipy.interpolate import splrep,splev
    t=np.geomspace(1e3,1e8,51);x=np.array([0.,.12,.45,.76,1.]);y=np.array([.2,.7,.5,1.1,.9]);u=_K*t/(_EV*_RYD);c=1.7
    for k in range(1,7):
        row=io.CollisionTransition(1,2,1.,0.,0.,k,c,x,y,'scups');s=1-np.log(c)/np.log(u+c) if k in (1,4) else u/(u+c);v=splev(s,splrep(x,y,s=0));v=np.maximum(v,0) if k!=6 else v;ref={1:v*np.log(u+np.e),2:v,3:v/(u+1),4:v*np.log(u+c),5:v/u,6:10**v}[k];np.testing.assert_allclose(_upsilon(row,t),ref,rtol=2e-14,atol=1e-15)


def test_synthetic_ea_split(tmp_path):
    # Deliberately manufactured nonphysical H EA record to exercise the split.
    base=raw_hydrogen(tmp_path);p=base.with_suffix('.diparams');p.write_text(p.read_text().replace('1 1 4 1 0','1 1 4 1 1').replace('-1\n','1\n-1\n'));base.with_suffix('.easplups').write_text('  1  1'+''.join(f'{i:3d}' for i in [1,2,2])+''.join(f'{v:10.3e}' for v in [1.,3.,1.,1.,2.,3.,4.,5.])+'\n-1\n')
    l=rt.IonLayout((1,));t=np.array([1e5,1e6]);provider=rt.ChiantiCooling(tmp_path);a=provider.prepare_table(l,t).coefficients;ref=rt.ChiantiElectronRates(tmp_path).prepare_table(l,t,fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',quadrature='split',ngl=24,temperature_scope='nonrelativistic');assert np.all(a[:,0,2]>0) and np.all(a[:,0,1]>0);np.testing.assert_allclose(a[:,0,1:].sum(1),ref.collisional_cm3_s[:,0]*provider.provider._ip[1,0]*_EV,rtol=1e-14)

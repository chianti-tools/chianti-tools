import numpy as np
import pytest
from chianti_tools import rt,io
from test_m12_5f1 import lev,col,rad,build
from test_m12_5f import raw_hydrogen


def test_stiff_two_level():
    p=rt.stationary_level_populations(2,[0,1],[1,0],[1e-30,1e20]);np.testing.assert_allclose(p,[1,1e-50],rtol=1e-12,atol=0)


def test_transient_and_unreachable():
    p=rt.stationary_level_populations(4,[0,1,2],[1,2,1],[1,2,3]);np.testing.assert_allclose(p,[0,.6,.4,0],rtol=1e-14)


def test_multiple_closed():
    with pytest.raises(ValueError,match='multiple'):rt.stationary_level_populations(3,[0,0],[1,2],[1,1])


def test_zero_network():
    np.testing.assert_array_equal(rt.stationary_level_populations(2,[],[],[]),[1,0])


def test_stiff_multilevel():
    # reversible star, exact populations across 60 orders of magnitude
    u=np.geomspace(1e-30,1,80);d=np.geomspace(1,1e30,80);p=rt.stationary_level_populations(81,np.r_[np.zeros(80,int),np.arange(1,81)],np.r_[np.arange(1,81),np.zeros(80,int)],np.r_[u,d]);r=np.r_[1,u/d];np.testing.assert_allclose(p,r/r.sum(),rtol=1e-12,atol=0)


def trap():
    return build([lev(1,0,0),lev(2,1000,1000),lev(3,3000,3000)],[rad(1,3),rad(2,3)],[col(1,2),col(1,3),col(2,3)])[0]


def test_metastable_limit():
    m=trap();meta=rt.MetastableCoolingModel(m);r,c,p=meta.evaluate(1e4);assert p[1]>0 and p[2]==0;np.testing.assert_allclose(r,c,rtol=1e-12);np.testing.assert_allclose(meta.absorption[2],[.5,.5]);u,d=m.coefficients([1e4]);a=u[0,0]+.5*u[0,1];b=d[0,0]+.5*u[0,2];np.testing.assert_allclose(p[:2],[b/(a+b),a/(a+b)],rtol=1e-12)


def test_finite_limit():
    m=trap();r=rt.MetastableCoolingModel(m).evaluate(1e4)[0];v=[rt.robust_level_cooling(m,1e4,n)[0] for n in [1e4,1e2,1.]];assert abs(v[-1]-r)<abs(v[0]-r);np.testing.assert_allclose(v[-1],r,rtol=1e-6)


def test_metastable_disconnected():
    m=build([lev(1,0,0),lev(2,1000,1000),lev(3,2000,2000),lev(4,3000,3000)],[rad(1,3),rad(2,4)],[col(1,3),col(3,4)])[0];meta=rt.MetastableCoolingModel(m)
    with pytest.raises(ValueError,match='not irreducible'):meta.evaluate(1e4)


def test_ground_limit():
    m=build([lev(1,0,0),lev(2,1000,1000)],[rad(1,2)],[col(1,2)])[0];np.testing.assert_allclose(rt.MetastableCoolingModel(m).low_density([1e4,2e4]),m.low_density([1e4,2e4]),rtol=1e-12)


def test_preserve_provider(tmp_path):
    raw_hydrogen(tmp_path);p=rt.RobustChiantiCooling(tmp_path);a=p.prepare_table(rt.IonLayout((1,)),[1e4,2e4],generalized_metastable=True);np.testing.assert_array_equal(a.coefficients,p.compatibility_table.coefficients)


def test_positive_elimination_fallback(monkeypatch):
    import chianti_tools.rt.cooling_stationary as cs
    def fail(*args,**kwargs):raise RuntimeError('forced singular sparse solve')
    monkeypatch.setattr(cs,'splu',fail)
    p,method=rt.stationary_level_populations(3,[0,1,1,2],[1,0,2,1],[1e-20,1e10,1e-10,1e20],return_method=True)
    assert method=='positive_elimination';np.testing.assert_allclose(p,[1,1e-30,1e-60],rtol=1e-12,atol=0)


def test_raw_metastable_recovery(tmp_path):
    base=raw_hydrogen(tmp_path);base.with_suffix('.elvlc').write_text(''.join(f'{i:7d}{"1s":30s}{"":5s}{2:5d}{"S":5s}{.5:5.1f}{o:15.3f}{o:15.3f}\n' for i,o in [(1,0),(2,1000),(3,3000)])+'-1\n');base.with_suffix('.wgfa').write_text('1 3 1000 0 1\n2 3 1000 0 1\n-1\n');base.with_suffix('.scups').write_text(''.join(f'{i} {j} .1 0 0 3 2 1\n0 .5 1\n1 1 1\n' for i,j in [(1,2),(1,3),(2,3)])+'-1\n')
    p=rt.RobustChiantiCooling(tmp_path);t=p.prepare_table(rt.IonLayout((1,)),[1e4,2e4],generalized_metastable=True,missing='partial');assert p.compatibility_table.missing_cel[0] and not t.missing_cel[0];assert t.recovery_audit[1,0]['metastable_limit'];assert t.coefficients[0,0,0]>0;np.testing.assert_array_equal(t.coefficients[:,:,1:],p.compatibility_table.coefficients[:,:,1:])


def test_unreachable_metastable_sink():
    m=build([lev(1,0,0),lev(2,1000,1000),lev(3,2000,2000)],[rad(1,3)],[col(1,3)])[0];meta=rt.MetastableCoolingModel(m);assert meta.unreachable_sinks.tolist()==[1];np.testing.assert_allclose(meta.low_density([1e4]),m.low_density([1e4]),rtol=1e-12)


def test_large_stiff_network():
    # Known reversible stationary solution with 996 levels and loops.
    n=996;w=np.geomspace(1,1e-70,n);i=np.r_[np.zeros(n-1,int),np.arange(1,n-1)];j=np.r_[np.arange(1,n),np.arange(2,n)];flux=np.geomspace(1e-25,1e-6,len(i))*np.sqrt(w[i]*w[j]);p=rt.stationary_level_populations(n,np.r_[i,j],np.r_[j,i],np.r_[flux/w[i],flux/w[j]]);np.testing.assert_allclose(p,w/w.sum(),rtol=1e-10,atol=0)


def test_provider_finite_density(tmp_path):
    raw_hydrogen(tmp_path);p=rt.RobustChiantiCooling(tmp_path)
    with pytest.raises(ValueError,match='prepare'):p.finite_density(1,0,1e4,100)
    p.prepare_table(rt.IonLayout((1,)),[1e4,2e4]);r,c,pop,method=p.finite_density(1,0,1e4,100,return_method=True);np.testing.assert_allclose(r,c,rtol=1e-12);assert pop.sum()==pytest.approx(1) and method=='sparse_jump'
    with pytest.raises(ValueError,match='unavailable'):p.finite_density(1,1,1e4,100)


def test_invalid_rate_network():
    with pytest.raises(ValueError,match='index'):rt.stationary_level_populations(2,[0.5],[1],[1.])
    with pytest.raises(ValueError,match='invalid rate'):rt.stationary_level_populations(2,[0],[1],[-1.])

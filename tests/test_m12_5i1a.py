"""Cross-platform stationary solver: no native libraries or CHIANTI required."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix
from chianti_tools import rt
import chianti_tools.rt.cooling_stationary as cs


def stiff_network(n=996):
    w=np.geomspace(1,1e-70,n)
    i=np.r_[np.zeros(n-1,int),np.arange(1,n-1)]
    j=np.r_[np.arange(1,n),np.arange(2,n)]
    flux=np.geomspace(1e-25,1e-6,len(i))*np.sqrt(w[i]*w[j])
    return n,np.r_[i,j],np.r_[j,i],np.r_[flux/w[i],flux/w[j]],w/w.sum()


def test_reversible_stiff_without_lu(monkeypatch):
    def fail(*args,**kwargs):raise AssertionError('LU should not be needed')
    monkeypatch.setattr(cs,'splu',fail)
    n,i,j,r,ref=stiff_network()
    p,method=rt.stationary_level_populations(n,i,j,r,return_method=True)
    assert method=='reversible_log'
    np.testing.assert_allclose(p,ref,rtol=1e-10,atol=0)


def test_permuted_levels_and_edges():
    n,i,j,r,ref=stiff_network();rng=np.random.default_rng(53)
    perm=rng.permutation(n);edges=rng.permutation(len(r))
    p,m=rt.stationary_level_populations(n,perm[i[edges]],perm[j[edges]],r[edges],initial=int(perm[0]),return_method=True)
    assert m=='reversible_log';np.testing.assert_allclose(p[perm],ref,rtol=1e-10,atol=0)


def test_duplicate_aggregated_edges():
    n,i,j,r,ref=stiff_network(128)
    p,m=rt.stationary_level_populations(n,np.tile(i,2),np.tile(j,2),np.r_[r*.25,r*.75],return_method=True)
    assert m=='reversible_log';np.testing.assert_allclose(p,ref,rtol=1e-10,atol=0)


def ring(n=128):
    i=np.arange(n);j=(i+1)%n
    return np.r_[i,j],np.r_[j,i],np.r_[np.full(n,2.),np.ones(n)]


def test_nonreversible_cycle():
    i,j,r=ring();p,m=rt.stationary_level_populations(128,i,j,r,return_method=True)
    assert m=='sparse_jump';np.testing.assert_allclose(p,1/128,rtol=1e-10)


def test_nearly_reversible_cycle_rejected():
    i,j,r=ring();r[:]=1.;r[0]+=1e-9
    a=coo_matrix((r,(j,i)),shape=(128,128)).tocsc()
    assert cs._reversible_log_populations(a) is None
    _,m=rt.stationary_level_populations(128,i,j,r,return_method=True);assert m=='sparse_jump'


def test_one_way_cycle_rejected():
    i=np.arange(128);j=(i+1)%128
    p,m=rt.stationary_level_populations(128,i,j,np.ones(128),return_method=True)
    assert m=='sparse_jump';np.testing.assert_allclose(p,1/128,rtol=1e-10)


def test_transient_and_unreachable_reversible():
    n,i,j,r,ref=stiff_network(128)
    p,m=rt.stationary_level_populations(n+2,np.r_[i+1,0],np.r_[j+1,1],np.r_[r,1.],return_method=True)
    assert m=='reversible_log';assert p[0]==p[-1]==0
    np.testing.assert_allclose(p[1:-1],ref,rtol=1e-10,atol=0)


def test_extreme_reciprocal_rates():
    # Ratios remain representable even when naive reciprocal arithmetic fails.
    n=128;i=np.zeros(n-1,int);j=np.arange(1,n)
    r=np.r_[np.full(n-1,1e-320),np.full(n-1,1e-300)]
    p,m=rt.stationary_level_populations(n,np.r_[i,j],np.r_[j,i],r,return_method=True)
    ref=np.r_[1.,r[:n-1]/r[n-1:]];ref/=ref.sum()
    assert m=='reversible_log';np.testing.assert_allclose(p,ref,rtol=1e-10,atol=0)


def test_small_network_unchanged():
    p,m=rt.stationary_level_populations(2,[0,1],[1,0],[1.,2.],return_method=True)
    assert m=='sparse_jump';np.testing.assert_allclose(p,[2/3,1/3],rtol=1e-14)


def test_losing_positive_population_rejected():
    n=128;i=np.zeros(n-1,int);j=np.arange(1,n)
    a=coo_matrix((np.r_[np.full(n-1,1e-300),np.full(n-1,1e300)],(np.r_[j,i],np.r_[i,j])),shape=(n,n)).tocsc()
    assert cs._reversible_log_populations(a) is None

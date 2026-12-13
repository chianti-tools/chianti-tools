import numpy as np
import pytest
from pathlib import Path
from scipy.interpolate import CubicSpline
from chianti_tools import rt, cie
from chianti_tools.rt.electron_rates import _di_cross

ROOT=Path(__file__).resolve().parents[1]

def test_di_undershoot():
    spline=CubicSpline([0,.25,.5,.75,1],[0,0,1,1,1])
    x=np.linspace(.001,.999,200)
    energy=10*(np.exp(np.log(2)/(1-x[:150]))-1)
    diagnostics=[]; fits=[(2.,10.,spline)]
    a=_di_cross(energy,fits,diagnostics=diagnostics)
    b=_di_cross(energy,fits,negative='signed_reference')
    assert diagnostics and np.any(b<0) and np.all(a>=0)
    assert np.array_equal(a,np.maximum(b,0))
    with pytest.raises(ValueError,match='negative DI'): _di_cross(energy,fits,negative='error')

def test_legacy_cie_parity():
    provider=rt.LegacyElectronRates(ROOT/'atomic');l=rt.IonLayout((1,2,6,7,8,10,12));t=np.geomspace(1e4,1e7,61)
    tab=provider.prepare_table(l,t);c,r,d=tab.evaluate(t)
    for z,lo,hi in zip(l.atomic_numbers,l.offsets[:-1],l.offsets[1:]):
        with np.errstate(divide='ignore'):
            f=np.column_stack([np.zeros(len(t)),np.cumsum(np.log(c[:,lo:hi-1])-np.log((r+d)[:,lo+1:hi]),axis=1)])
        f=np.exp(f-np.max(f,axis=1,keepdims=True));f/=f.sum(axis=1,keepdims=True)
        ref=np.array([cie.calc_fit_fraction_grid_for_z(z,x,atomic_data=provider.data) for x in t]);assert np.max(np.abs(f-ref))<1e-13

def test_legacy_missing_and_supplement():
    p=rt.LegacyElectronRates(ROOT/'atomic');l=rt.IonLayout((1,14));t=[1e4,1e5];g=p.coverage(l);assert g['RR']==[(14,1),(14,2)]
    with pytest.raises(ValueError,match='missing legacy RR'): p.prepare_table(l,t)
    c=np.ones((2,l.nstages))*1e-12;r=c.copy();d=np.zeros_like(c)
    for lo,hi in zip(l.offsets[:-1],l.offsets[1:]): c[:,hi-1]=0;r[:,lo]=0
    ref=rt.ElectronRateTable(l,t,c,r,d,'synthetic supplement')
    tab=p.prepare_table(l,t,rr_supplement=ref)
    assert np.array_equal(tab.rr_cm3_s[:,l.stage_index(14,1)],r[:,l.stage_index(14,1)])
    assert 'synthetic supplement' in tab.provenance


def test_di_header_count_and_extrapolation(tmp_path):
    from chianti_tools.rt.electron_rates import _di_parameters
    p=tmp_path/'synthetic.diparams'
    # Synthetic record: six knots but a four-knot historical header.
    p.write_text('26 11 4 1 0\n'+' '.join(map(str,[2,0,.1,.2,.3,.6,1]))+'\n'+' '.join(map(str,[10,0,1,2,3,5,6]))+'\n-1\n')
    notes=[];full,_=_di_parameters(p,26,10,diagnostics=notes)
    compat,_=_di_parameters(p,26,10,fit_policy='chiantipy',diagnostics=notes)
    assert full[0][2].x.size==6 and compat[0][2].x.size==4
    assert [r['used_knots'] for r in notes]==[6,4]
    extrap=[];a=_di_cross(np.array([100.]),compat,extrapolation=extrap)
    assert a[0]>0 and extrap[0]['count']==1


def test_dr_bibliography_before_terminator(tmp_path):
    from chianti_tools.rt.electron_rates import _dr
    p=tmp_path/'synthetic.drparams'
    p.write_text('1\n26 8 1000 2000\n26 8 0.001 0.002\n%file: synthetic\nBibliography\n-1\n')
    t=np.array([10000.,20000.]);expected=(.001*np.exp(-1000/t)+.002*np.exp(-2000/t))/t**1.5
    assert np.allclose(_dr(p,26,7,t),expected,rtol=1e-14,atol=0)


def test_ea_full_and_compatibility(tmp_path):
    from chianti_tools.rt.electron_rates import _ea_rate
    p=tmp_path/'synthetic.easplups'
    row=' 26 10'+''.join(f'{i:3d}' for i in [1,2,2])+''.join(f'{v:10.3e}' for v in [1,3,1,1,2,3,4,5,6,7,8,9])
    p.write_text(row+'\n-1\n')
    t=np.array([1e5,1e6]);notes=[]
    full=_ea_rate(p,[1.],t,diagnostics=notes)
    compat=_ea_rate(p,[1.],t,fit_policy='chiantipy',diagnostics=notes)
    assert np.all(full>compat) and [r['used_knots'] for r in notes]==[9,5]

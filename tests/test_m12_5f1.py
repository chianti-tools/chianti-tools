import numpy as np
import pytest
from chianti_tools import rt,io
from chianti_tools.rt.cooling_compat import _modern_levels,_modern_radiative,_auto_upper
from chianti_tools.rt.chianti_cooling import _CM_EV,_RYD
from test_m12_5f import raw_hydrogen


def lev(i,o,t):return io.Level(i,'','',1,'S',0.,2.,o,o,t)
def col(i,j):return io.CollisionTransition(i,j,.1,0.,0.,2,1.,np.array([0.,.5,1.]),np.ones(3),'scups')
def rad(i,j):return io.RadiativeTransition(i,j,1000.,0.,1.)
def build(ls,rs,cs,**kw):return rt.prepare_bound_cooling_model(ls,rs,cs,13.6,**kw)
def test_collision_orientation():
    m,a=build([lev(1,0,0),lev(2,2000,2000),lev(3,1000,1000)],[rad(1,2),rad(1,3)],[col(1,2),col(1,3),col(2,3)])
    assert a['reversed_collision_pairs']==[[2,3]] and not a['partial_network']
    r,c,p=m.finite_density(1e4,1e6);np.testing.assert_allclose(r,c,rtol=1e-10)
    assert m.rows[-1].lower==3 and m.rows[-1].upper==2

def test_theoretical_map():
    m,a=build([lev(1,0,0),lev(2,2000,1000),lev(3,1000,2000)],[rad(1,2),rad(2,3)],[col(1,3)])
    assert a['energy_basis']=='theoretical' and a['preferred_inversions'][0][:2]==[2,3]
    assert m.low_density([1e4])[0]>0

def test_inverted_decay_policy():
    ls=[lev(1,0,0),lev(2,2000,2000),lev(3,1000,1000)];rs=[rad(1,2),rad(1,3),rad(2,3)];cs=[col(1,3)]
    with pytest.raises(ValueError,match='inverted'):build(ls,rs,cs)
    m,a=build(ls,rs,cs,exclude_inverted_radiative=True);assert a['partial_network'] and a['excluded_radiative'][0][:2]==[2,3];assert m.low_density([1e4])[0]>0

def test_bound_extraction():
    m,a=build([lev(1,0,0),lev(2,1000,1000),lev(3,1e6,1e6),lev(4,2000,2000)],[rad(1,2),rad(2,3),rad(1,4)],[col(1,2),col(1,3),col(1,4)],auto_upper=[4])
    assert a['excluded_level_ids']==[3,4] and len(a['excluded_collision'])==2 and m.n==2
    r,c,p=m.finite_density(1e4,1e4);np.testing.assert_allclose(r,c,rtol=1e-10)

def test_duplicate_pair():
    with pytest.raises(ValueError,match='duplicate'):build([lev(1,0,0),lev(2,1000,1000)],[rad(1,2)],[col(1,2),col(2,1)])

def test_raw_modern_and_auto(tmp_path):
    base=raw_hydrogen(tmp_path);l=rt.IonLayout((1,));t=[1e4,2e4];p=rt.CompatibleChiantiCooling(tmp_path)
    base.with_suffix('.elvlc').write_text(''.join(f'{i:7d}{"1s":30s}{"":5s}{2:5d}{"S":5s}{.5:5.1f}{o:15.3f}{o:15.3f}\n' for i,o in [(1,0),(2,80000),(3,120000)])+'-1\n')
    assert len(_modern_levels(base.with_suffix('.elvlc')))==3
    base.with_suffix('.wgfa').write_text('1 2 0 0 8\n-1 3 0 0 2\n1 3 500 0 1\n-1\n');assert len(_modern_radiative(base.with_suffix('.wgfa')))==3
    base.with_suffix('.auto').write_text('1 3 1e8\n-1\n');assert _auto_upper(base.with_suffix('.auto'))=={3}
    with pytest.raises(ValueError,match='unresolved'):p.prepare_table(l,t)
    a=p.prepare_table(l,t,missing='partial');assert not a.missing_cel.any();assert a.recovery_audit[1,0]['partial_network'];assert a.recovery_audit[1,0]['excluded_level_ids']==[3]
    np.testing.assert_array_equal(a.coefficients[:,:,1:],p.baseline_table.coefficients[:,:,1:])

def test_preserve_accepted(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.CompatibleChiantiCooling(tmp_path);a=p.prepare_table(l,[1e4,2e4]);np.testing.assert_array_equal(a.coefficients,p.baseline_table.coefficients);assert not a.recovery_audit

def test_unknown_id():
    with pytest.raises(ValueError,match='unknown SCUPS'):build([lev(1,0,0),lev(2,1000,1000)],[rad(1,2)],[col(1,3)])


def test_diagnostic_scups(tmp_path):
    from chianti_tools.rt.cooling_compat import _diagnostic_scups
    p=tmp_path/'x.scups';p.write_text('1 2 0.1 0 0 3 6 1\n0 .5 1\n-1 -2 -3\n-1\n');assert _diagnostic_scups(p)[0].scaled_y[0]==-1
    p.write_text('1 2 0.1 0 0 3 2 0\n0 .5 1\n1 2 3\n-1\n')
    with pytest.raises(ValueError) as exc:_diagnostic_scups(p)
    assert exc.value.details['scups_line']==1 and exc.value.details['scups_header'].endswith('2 0')


def test_partial_mask_contract(tmp_path):
    base=raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.CompatibleChiantiCooling(tmp_path)
    base.with_suffix('.elvlc').write_text(''.join(f'{i:7d}{"1s":30s}{"":5s}{2:5d}{"S":5s}{.5:5.1f}{o:15.3f}{o:15.3f}\n' for i,o in [(1,0),(2,80000),(3,120000)])+'-1\n');base.with_suffix('.auto').write_text('1 3 1e8\n-1\n')
    a=p.prepare_table(l,[1e4,2e4],missing='partial');s=rt.PlasmaState(l,[1e4],[100.],[1.],[[.5,.5]]);r=a.volume_rates(s)
    assert r.partial_cel.tolist()==[True,False] and not r.missing_cel.any();assert not r.partial_cel.flags.writeable

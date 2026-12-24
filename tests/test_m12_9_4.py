"""Focused observer-side integration; no atomic-physics campaigns reopened."""
import numpy as np
import unittest
import os
from numpy.testing import assert_allclose,assert_array_equal
from pathlib import Path
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,CellField,EnergyGrid,
    GroupedEmission,LineEmission,emergent_ray,emergent_cube,velocity_products,
    equivalent_width_eV,qualified_power_field)
from chianti_tools.rt.amr_emergent import FOURPI,C_KMS,HC_EV_A
from chianti_tools.rt.amr_geometry import projected_volume
from chianti_tools.rt.amr_spectral import FixedIonicState,AbsorptionTransition,DopplerLine,direct_spectrum
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.energy import GroupedSED
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.bhw_velocity_profiles import profile

ROOT=Path(__file__).resolve().parents[1]

def fixture(n=2):
    m=LeafMesh.uniform([0,0,0],[2,1,1],[n,1,1])
    p=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],2))
    return m,p,EnergyGrid([1,2,4])

def group(m,g,power,ok=None,name="CEL"):
    return GroupedEmission(name,g,CellField(m,np.broadcast_to(power,(m.nleaf,len(g.edges_eV)-1)),ok),"analytic fixture")

def test_slab(k):
    m,p,g=fixture();op=CellField(m,np.full((2,2),k));em=group(m,g,FOURPI*3)
    r=emergent_ray(p,g,[em],opacity=op,incident=[2,2])
    phi=1 if k==0 else -np.expm1(-2*k)/(2*k)
    assert_allclose(r["emergent"],[[2*np.exp(-2*k)]*2,[6*phi]*2],rtol=1e-13)
    assert_allclose(r["closure"],0,atol=2e-14)

def test_foreground_and_components():
    m,p,g=fixture();op=CellField(m,np.zeros((2,2)))
    r=emergent_ray(p,g,[group(m,g,FOURPI),group(m,g,2*FOURPI,name="RR")],opacity=op,incident=[1,2],foreground_tau=[.2,1.])
    assert_allclose(r["emergent"],r["intrinsic"]*np.exp(-np.array([.2,1.])))
    assert_allclose(r["foreground_absorbed"],r["intrinsic"]-r["emergent"])
    assert_allclose(r["closure"],0,atol=1e-14)

def test_order():
    m,p,g=fixture();op=CellField(m,[[0,0],[3,3]]);em=group(m,g,[[FOURPI,FOURPI],[0,0]])
    q=trace_ray(LeafIndex(m),Ray([2,.5,.5],[-1,0,0],2))
    assert_allclose(emergent_ray(p,g,[em],opacity=op)["emergent"][1],np.exp(-3))
    assert_allclose(emergent_ray(q,g,[em],opacity=op)["emergent"][1],1.)

def test_unknown_opacity_not_transparent():
    m,p,g=fixture();op=CellField(m,[[0,0],[0,0]],[[False,True],[True,True]])
    r=emergent_ray(p,g,[group(m,g,FOURPI)],opacity=op,incident=[1,1])
    assert np.isnan(r["emergent"][:,0]).all()
    assert_allclose(r["known_emergent"][:,0],[0,1])
    assert_allclose(r["missing_opacity_cm"],[1,0])
    assert np.isnan(r["internal_absorbed"][:,0]).all()

def test_unknown_emission_separate_from_background():
    m,p,g=fixture();em=group(m,g,FOURPI,[[False,True],[True,True]])
    r=emergent_ray(p,g,[em],opacity=CellField(m,np.zeros((2,2))),incident=[1,2])
    assert r["complete"][0,0] and not r["complete"][1,0]
    assert r["known_emergent"][1,0]==1 and np.isnan(r["emergent"][1,0])
    assert r["missing_emission_cm"][1,0]==1

def test_unknown_screen():
    m,p,g=fixture();r=emergent_ray(p,g,[group(m,g,FOURPI)],opacity=CellField(m,np.zeros((2,2))),foreground_tau=[np.nan,0],foreground_supported=[False,True])
    assert np.isnan(r["emergent"][:,0]).all()
    assert r["known_before_foreground"][1,0]==2 and r["known_emergent"][1,0]==0

def amr():
    return LeafMesh([0,0,0],[2,1,1],[2,1,1],[0]+[1]*8,
        [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])

def test_amr_finite_aperture(axis,sign):
    m=amr();g=EnergyGrid([1,2,4]);p=np.arange(1,m.nleaf+1.)
    em=group(m,g,p[:,None]*FOURPI);sky=[i for i in range(3) if i!=axis]
    h=np.linspace(-.13,m.domain_right_cm[sky[0]]-.11,4);v=np.linspace(.12,m.domain_right_cm[sky[1]]+.2,3)
    d=[.1,m.domain_right_cm[axis]-.1]
    c=emergent_cube(LeafIndex(m),g,h,v,axis=axis,sign=sign,depth_cm=d,emissions=[em],opacity=CellField(m,np.zeros((m.nleaf,2))))
    vol=projected_volume(m,axis,[h[0],v[0]],[h[-1],v[-1]],depth_cm=d)
    assert_allclose(c["emergent"][1].sum(axis=(0,1)),np.dot(p,vol))
    assert_allclose(c["material_volume_cm3"].sum(),vol.sum())

def test_unresolved_pixel_not_mean_opacity():
    m=LeafMesh.uniform([0,0,0],[1,2,1],[1,2,1]);g=EnergyGrid([1,2])
    c=emergent_cube(LeafIndex(m),g,[0,2],[0,1],axis=0,opacity=CellField(m,[0,4]),incident=[1])
    assert_allclose(c["emergent"][0,0,0,0],1+np.exp(-4))

def test_doppler_thin_profile():
    m,p,_=fixture();e0=10.;edges=np.linspace(-350,350,141);g=EnergyGrid(e0*(1-edges[::-1]/C_KMS))
    vel=np.array([[100,0,0],[-200,0,0]]);sig=np.array([30.,40.]);power=np.array([3.,7.])
    line=LineEmission("line",HC_EV_A/e0,CellField(m,power*FOURPI),vel,sig,"fixture")
    c=emergent_cube(LeafIndex(m),g,[0,1],[0,1],axis=0,emissions=[line],opacity=CellField(m,np.zeros((2,140))))
    pv=velocity_products(c,"line",HC_EV_A/e0)
    ref=profile(-vel[:,0],sig,power,edges)
    # Independent previously accepted optically thin profile binning.
    assert_allclose(pv["profile"],ref["thermal"],atol=2e-11)
    assert_allclose(pv["profile"].sum()+c["intrinsic_tail_known"][1].sum(),10)
    assert_allclose((pv["pv_horizontal"]*np.diff(pv["velocity_edges_kms"])).sum(),pv["profile"].sum())

def test_delta_and_tail():
    m,p,_=fixture();g=EnergyGrid([9,10]);line=LineEmission("line",HC_EV_A/10,CellField(m,[FOURPI,FOURPI]),np.zeros((2,3)),np.zeros(2),"fixture")
    r=emergent_ray(p,g,[line],opacity=CellField(m,[0,0]))
    assert_allclose(r["emergent"][1],2)
    assert_allclose(r["intrinsic_tail_known"][1],0)

def test_qualified_opacity_and_absorption_line():
    m=LeafMesh.uniform([0,0,0],[1e18,1,1],[2,1,1]);p=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],1e18))
    layout=IonLayout((1,));state=FixedIonicState(m,PlasmaState(layout,[1e4]*2,[1.]*2,[1.],[[.2,.8]]*2),m.ids)
    e0=HC_EV_A/1215.67;g=EnergyGrid(np.linspace(e0*.995,e0*1.005,1001))
    prep=PreparedIonicOpacity(ROOT/'atomic',layout,g,align_thresholds=False,library=os.environ.get("CHIANTI_M1294_LIBRARY"))
    line=DopplerLine(m,AbsorptionTransition(1215.67,.416,2,6,"fixture",1,0,1,2),np.full(2,.2),np.zeros(2),np.full(2,2e6),np.zeros((2,3)),m.ids)
    inc=np.ones(1000);r=emergent_ray(p,g,state=state,prepared=prep,absorption_lines=[line],incident=inc)
    d=direct_spectrum(p,state,prep,GroupedSED(g,inc,inc/(np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:])*EV_ERG)),lines=[line])
    assert_allclose(r["emergent"][0],d.escaped_energy_erg_s)
    assert_allclose(equivalent_width_eV(g,r["emergent"][0],inc),d.continuum_relative_ew_eV)

def test_status_and_limits():
    m,p,g=fixture()
    f=qualified_power_field(m,m.ids,[[0,2],[1,3]],[[1,4],[2,1]])
    assert_array_equal(f.supported,[[True,False],[False,True]])
    with unittest.TestCase().assertRaises(ValueError): qualified_power_field(m,m.ids[::-1],[1,1],[1,1])
    with unittest.TestCase().assertRaises(ValueError): emergent_cube(LeafIndex(m),g,[0,2],[0,1],axis=2,max_subrays=1,opacity=CellField(m,np.zeros((2,2))))
    with unittest.TestCase().assertRaises(ValueError): emergent_ray(p,g)

def test_continuum_real_verner():
    m,p,_=fixture(); layout=IonLayout((1,))
    state=FixedIonicState(m,PlasmaState(layout,[1e4]*2,[1e17]*2,[1.],[[1.,0.]]*2),m.ids)
    prep=PreparedIonicOpacity(ROOT/'atomic',layout,EnergyGrid([14,20,40,80]),library=os.environ.get("CHIANTI_M1294_LIBRARY"))
    g=prep.grid; ng=len(g.edges_eV)-1
    d=direct_spectrum(p,state,prep,GroupedSED(g,np.ones(ng),1/(np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:])*EV_ERG)))
    r=emergent_ray(p,g,[group(m,g,FOURPI)],state=state,prepared=prep,incident=np.ones(ng))
    assert np.all(d.total_tau>0)
    assert_allclose(r["emergent"][0],d.escaped_energy_erg_s)
    assert_allclose(r["emergent"][1],2*(-np.expm1(-d.total_tau))/d.total_tau)
    assert_allclose(r["closure"],0,atol=1e-14)

def test_observer_flux_and_response():
    from chianti_tools.rt import observer_spectrum,energy_response
    m,p,g=fixture()
    c=emergent_cube(LeafIndex(m),g,[0,1],[0,1],axis=0,emissions=[group(m,g,FOURPI)],opacity=CellField(m,np.zeros((2,2))))
    s=observer_spectrum(c,2.)
    assert_allclose(s["isotropic_equivalent_erg_s"],2*FOURPI)
    assert_allclose(s["flux_erg_s_cm2"],.5)
    r=energy_response(g,EnergyGrid([1.2,2.8,3.6]),[2,2],[True,True],.15)
    assert_allclose(r["emergent"].sum()+r["tails"].sum(),4)
    r=energy_response(g,EnergyGrid([1,2,4]),[2,1],[False,True],0.)
    assert_array_equal(r["complete"],[False,True])
    assert np.isnan(r["emergent"][0])
    assert r["known"][0]==2

def test_vacuum_and_empty_ray():
    m,p,g=fixture()
    c=emergent_cube(LeafIndex(m),g,[2,3],[2,3],axis=0,emissions=[group(m,g,FOURPI)],opacity=CellField(m,np.zeros((2,2))),incident=[1,2])
    assert_allclose(c["emergent"][0,0,0],[1,2]);assert_allclose(c["emergent"][1],0)
    assert c["complete"].all() and c["material_volume_cm3"].sum()==0


class Focused(unittest.TestCase):
    pass

# Separate test cases for every view and slab limit, with no pytest dependency.
for _name,_fn in list(globals().items()):
    if not _name.startswith("test_"): continue
    if _name=="test_slab":
        for _k in (0,1e-10,.7,1000.):
            setattr(Focused,"test_slab_"+str(_k),lambda self,k=_k: test_slab(k))
    elif _name=="test_amr_finite_aperture":
        for _a in range(3):
            for _s in (-1,1):
                setattr(Focused,f"test_amr_{_a}_{_s}",lambda self,a=_a,s=_s: test_amr_finite_aperture(a,s))
    else:
        setattr(Focused,_name,lambda self,fn=_fn: fn())

for _name,_fn in list(globals().items()):
    if _name.startswith("test_"): _fn.__test__=False

import numpy as np
import unittest
from scipy.integrate import quad
from chianti_tools.rt import relativistic_excitation as r, hydrogenic_born as h

def check_dirac_spin_trace(p,q):
    # Explicit normalized free Dirac spinors, transfer along z.
    delta=np.sqrt(1+p*p)-np.sqrt(1+q*q)
    t=(p+q+abs(p-q))/2
    z=(p*p-q*q+t*t)/(2*t);zp=z-t
    x=np.sqrt(p*p-z*z)
    sx=np.array([[0,1],[1,0]],complex)
    sy=np.array([[0,-1j],[1j,0]])
    sz=np.diag([1,-1])
    I=np.eye(2)
    def spinors(a,b):
        gamma=np.sqrt(1+a*a+b*b)
        return np.sqrt((gamma+1)/(2*gamma))*np.vstack((I,(a*sx+b*sz)/(gamma+1)))
    ui,uf=spinors(x,z),spinors(x,zp)
    alphas=[np.block([[np.zeros((2,2)),s],[s,np.zeros((2,2))]]) for s in (sx,sy)]
    gi,gf=np.sqrt(1+p*p),np.sqrt(1+q*q)
    trace=lambda A:gi*gf*np.sum(abs(uf.conj().T@A@ui)**2)/2
    assert np.isclose(trace(np.eye(4)),((gi+gf)**2-t*t)/4,rtol=2e-12,atol=0)
    assert np.isclose(sum(trace(A) for A in alphas),x*x+(t*t-delta*delta)/2,rtol=2e-12,atol=0)

def check_mj(theta):
    assert np.isclose(quad(lambda x:r.mj_density(x,theta),0,np.inf)[0],1,rtol=1e-8,atol=0)
    assert np.isclose(quad(lambda x:r._weight(x,theta)/r.C_CM_S,0,np.inf)[0],r.mj_mean_speed(theta)/r.C_CM_S,rtol=1e-8,atol=0)
    assert 0<r.mj_mean_speed(theta)<r.C_CM_S

def check_radial():
    for n,l in h.TERMS:
        for q in (.1,.5,2):
            assert np.isclose(r.current_radial(n,l,q),r.current_reference(n,l,q),rtol=2e-7,atol=2e-11)
        if l==1:
            q=1e-5
            assert np.isclose(r.current_radial(n,l,q)/h.radial_form(n,l,q),.5*(1-1/n**2),rtol=1e-8,atol=0)

def check_threshold_and_scope():
    D=h.threshold_ev(26,2)
    L,T=r.cross_sections('hydrogenic',26,2,1,[0,D,D+1,1e7])
    assert np.all(L[:2]==0) and np.all(T[:2]==0)
    assert np.all(L[2:]>0) and np.all(T[2:]>0)
    assert r.cross_sections('hydrogenic',26,2,0,1e7)[1]==0
    with unittest.TestCase().assertRaises(ValueError):r.cross_sections('hydrogenic',26,2,1,r.MAX_E_EV+1)
    with unittest.TestCase().assertRaises(ValueError):r.partial_rate('hydrogenic',26,2,1,1e11)
    with unittest.TestCase().assertRaises(ValueError):r.cross_sections('triplet',26,2,1,1e7)

def check_classical_low_energy():
    for n,l in h.TERMS:
        L,T=r.cross_sections('hydrogenic',1,n,l,100.)
        assert np.isclose(L+T,h.cross_section(1,n,l,100.),rtol=.002,atol=0)

def check_adaptive(family,Z,n,l):
    for E in (1e4,1e6,4e7):
        a=r.cross_sections(family,Z,n,l,E)
        b=r.sigma_reference(family,Z,n,l,E)
        assert np.allclose(a,b,rtol=2e-7,atol=1e-36)

class TestRelativistic(unittest.TestCase):
    def test_trace(self):
        for p,q in ((.02,.01),(1.,.8),(100.,99.9)):check_dirac_spin_trace(p,q)
    def test_mj(self):
        for theta in (1e-5,.017,.17,1.7):check_mj(theta)
    def test_radial(self):check_radial()
    def test_threshold_and_scope(self):check_threshold_and_scope()
    def test_classical(self):check_classical_low_energy()
    def test_adaptive(self):
        for case in (('hydrogenic',1,2,1),('helium_like',26,5,4),('hydrogenic',26,5,0)):check_adaptive(*case)

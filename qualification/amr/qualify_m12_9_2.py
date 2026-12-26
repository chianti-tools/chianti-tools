#!/usr/bin/env python3
"""Only M12.9.2 integration: real Verner+PG1211, analytic line and radial checks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import time
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh,LeafIndex
from chianti_tools.rt.amr_rays import Ray,trace_ray
from chianti_tools.rt.amr_spectral import (FixedIonicState,AbsorptionTransition,DopplerLine,
    direct_spectrum, HC_EV_A,H_EV_S,SIGMA_NU,C_CM_S)
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_transport import SphericalShellGrid,transport_photons
from chianti_tools.rt.native import native_rt_status
from chianti_tools.rt.spectral import PhotoCrossSections

ROOT=Path(__file__).resolve().parents[2]
TOL=2e-12
SHA=lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def require(v,msg):
    if not v: raise RuntimeError(msg)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--library',type=Path,required=True,help='existing accepted spectral ABI library (make rt)')
    p.add_argument('--chianti-root',type=Path,help='optional actual pinned H I Ly-alpha transition smoke')
    a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=False)
    lib=a.library.resolve()
    env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),CHIANTI_M1292_LIBRARY=str(lib),CHIANTI_TOOLS_NO_PROMPT='1')
    t=time.perf_counter()
    proc=subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-p','test_m12_9_2.py','-v'],
                        cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    (a.out_dir/'focused-tests.log').write_text(proc.stdout)
    match=re.search(r'Ran (\d+) tests?',proc.stdout)
    require(proc.returncode==0 and bool(match),'focused test failure; inspect log')
    ntests=int(match[1])
    # A real SED and accepted atomic tables, with manufactured prescribed
    # H/He/C/N/O/Ne/Mg/Si/S/Fe charge fractions (not an equilibrium model).
    sedfile=ROOT/'examples/sed/pg1211_spectrum.dat'
    sed=SED.from_shape(sedfile,ionizing_luminosity_erg_s=1.567e45)
    layout=IonLayout((1,2,6,7,8,10,12,14,16,26))
    nh=np.array([1.,2.,.5,3.])
    length=1e19
    m=LeafMesh.uniform([0,0,0],[length,1,1],[4,1,1])
    path=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],length))
    f=np.zeros((4,layout.nstages))
    for z in layout.atomic_numbers:
        f[:,layout.stage_index(z,z-1)]=.8;f[:,layout.stage_index(z,z)]=.2
    state=FixedIonicState(m,PlasmaState(layout,[1e4,1e5,1e6,1e7],nh,
        [1.,.1,3e-4,7e-5,5e-4,1e-4,4e-5,3e-5,1e-5,3e-5],f),m.ids)
    records=[]; spectra=None
    data=PhotoCrossSections(ROOT/'atomic')
    band=(13.6,13600.)
    # Fine log energy quadrature split at every relevant Verner threshold
    # and SED knot. Integrate each interval separately (no edge bridging).
    thresholds=data.thresholds(layout)
    boundaries=np.unique(np.r_[band,thresholds[(thresholds>band[0])&(thresholds<band[1])],
                       sed.energy_eV[(sed.energy_eV>band[0])&(sed.energy_eV<band[1])]])
    # independent 12-point Gauss-Legendre quadrature, same accepted cross sections
    nodes,weights=np.polynomial.legendre.leggauss(12)
    low=boundaries[:-1]; high=boundaries[1:]
    E=(.5*(high-low)[:,None]*nodes+.5*(high+low)[:,None]).ravel()
    W=(.5*(high-low)[:,None]*weights).ravel()
    column=(nh.sum()*length/4)*.8
    tau=np.zeros(E.size)
    for z,ab in zip(layout.atomic_numbers,state.plasma.abundance_per_H):
        sigma,_=data.evaluate(z,z-1,E,library=lib)
        tau+=column*ab*sigma
    from chianti_tools.rt.sed import EV_ERG
    Le=sed.evaluate(E);atten=np.exp(-tau)
    reference_L=float(np.dot(W,Le*atten))
    reference_Q=float(np.dot(W,Le*atten/(E*EV_ERG)))
    for n in (64,256,1024):
        grid=EnergyGrid.logarithmic(*band,n)
        prepared=PreparedIonicOpacity(ROOT/'atomic',layout,grid,align_thresholds=True,library=lib)
        grouped=prepared.grid.bin(sed)
        r=direct_spectrum(path,state,prepared,grouped)
        native=direct_spectrum(path,state,prepared,grouped,backend='native')
        radial=transport_photons(SphericalShellGrid(np.linspace(0,length,5)),
                                 prepared.opacity(state.plasma,backend='numpy'),grouped.photon_rate_s)
        qerr=float(np.max(np.abs(r.photon_closure))); lerr=float(np.max(np.abs(r.energy_closure)))
        # normalized by incident values, empty groups excluded
        def diff(a,b,scale):
            return float(np.max(np.abs(np.divide(a-b,scale,out=np.zeros_like(a),where=scale>0))))
        radialerr=diff(r.escaped_photon_s,radial.escaped_photon_rate_s,grouped.photon_rate_s)
        nativeerr=diff(r.escaped_energy_erg_s,native.escaped_energy_erg_s,grouped.luminosity_erg_s)
        require(max(qerr,lerr,radialerr,nativeerr)<TOL,'transport closure/parity failed')
        records.append(dict(requested_groups=n,actual_groups=len(r.total_tau),
            photon_closure=qerr,energy_closure=lerr,radial_parity=radialerr,native_numpy_parity=nativeerr,
            escaped_energy_erg_s=float(r.escaped_energy_erg_s.sum()),escaped_photon_s=float(r.escaped_photon_s.sum()),
            energy_relative_error=abs(r.escaped_energy_erg_s.sum()/reference_L-1),
            photon_relative_error=abs(r.escaped_photon_s.sum()/reference_Q-1)))
        spectra=r
    require(records[-1]['energy_relative_error']<1e-4 and records[-1]['photon_relative_error']<1e-4,'group quadrature convergence failed')
    require(records[-1]['energy_relative_error']<records[0]['energy_relative_error'] and records[-1]['photon_relative_error']<records[0]['photon_relative_error'],'fine grid did not improve')
    np.savez_compressed(a.out_dir/'pg1211_fixed_state_spectrum.npz',
        energy_edges_eV=spectra.energy_edges_eV,incident_photon_s=spectra.incident_photon_s,
        incident_energy_erg_s=spectra.incident_energy_erg_s,escaped_photon_s=spectra.escaped_photon_s,
        escaped_energy_erg_s=spectra.escaped_energy_erg_s,optical_depth=spectra.total_tau,
        absorbed_photon_s=spectra.absorbed_photon_s,absorbed_energy_erg_s=spectra.absorbed_energy_erg_s)
    line_smoke={'status':'NOT_REQUESTED','scope':'actual external CHIANTI file/transition; manufactured populations'}
    if a.chianti_root is not None:
        from chianti_tools.io import read_aij_raw
        rows=[v for v in read_aij_raw(a.chianti_root/'h/h_1/h_1.wgfa')
              if v.lower==1 and 1214<v.wavelength<1217 and v.gf>0]
        require(bool(rows),'no eligible H I Ly-alpha component')
        row=max(rows,key=lambda x:x.gf)
        tr=AbsorptionTransition.from_accepted_chianti(a.chianti_root,1,0,row.lower,row.upper)
        lm=LeafMesh.uniform([0,0,0],[1e15,1,1],[2,1,1])
        lp=trace_ray(LeafIndex(lm),Ray([0,.5,.5],[1,0,0],1e15))
        ls=FixedIonicState(lm,PlasmaState(IonLayout((1,)),[1e4,1e4],[1.,1.],[1.],[[1.,0.],[1.,0.]]),lm.ids)
        line=DopplerLine(lm,tr,[1e-5,1e-5],[0.,0.],[1e6,1e6],np.zeros((2,3)),lm.ids)
        e0=HC_EV_A/tr.wavelength_A
        g=line.refine_grid(lp,EnergyGrid.logarithmic(.99*e0,1.01*e0,8),samples_per_width=32)
        pr=PreparedIonicOpacity(ROOT/'atomic',ls.plasma.layout,g,align_thresholds=True,library=lib)
        lr=direct_spectrum(lp,ls,pr,pr.grid.bin(SED.powerlaw(g.edges_eV[0],g.edges_eV[-1],-1)),lines=[line])
        expected=1e10*tr.f_lu*SIGMA_NU*H_EV_S
        err=abs(lr.continuum_relative_ew_eV/expected-1)
        require(err<.02,'actual transition thin equivalent width test failed')
        line_smoke=dict(status='PASS',wavelength_A=tr.wavelength_A,f_lu=tr.f_lu,lower=tr.lower,upper=tr.upper,
                       provenance=tr.provenance,ew_relative_error=err,scope='pinned transition, manufactured populations')
    files=['src/chianti_tools/rt/amr_spectral.py','tests/test_m12_9_2.py','qualification/amr/qualify_m12_9_2.py',
           'src/chianti_tools/rt/radial_opacity.py','src/chianti_tools/rt/spectral.py','src/chianti_tools/cpp/ct_rt_spectral.cpp']
    report=dict(milestone='M12.9.2',status='PASS',focused_tests=ntests,scope='fixed-state direct spectral absorption only',
        prior_campaigns_repeated=False,physical_equilibrium_validation=False,
        python=sys.version,numpy=np.__version__,platform=platform.platform(),wall_s=time.perf_counter()-t,
        source_sha256={f:SHA(ROOT/f) for f in files},accepted_verner_sha256=dict(prepared.source_sha256),
        sed_sha256=SHA(sedfile),native_library=native_rt_status(lib),
        tolerance=TOL,pg1211_fixture=dict(scope='real SED and atomic data, manufactured plasma',band_eV=band,
            reference_escaped_energy_erg_s=reference_L,reference_escaped_photon_s=reference_Q,groups=records),
        chianti_line_smoke=line_smoke)
    (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(f'PASS M12.9.2: {ntests} focused tests, PG1211 fixed-state spectral transfer, radial parity')
    print(json.dumps(records[-1],sort_keys=True))
    print('Actual CHIANTI line smoke:',line_smoke['status'])


if __name__=='__main__':
    main()

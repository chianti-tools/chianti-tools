#!/usr/bin/env python3
"""Independent continuous thick spectral fixture; distributed local FS10 parity."""
import argparse,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'tests'))
from test_m12_10_3 import (ATOMIC,LIB,LAYOUT,SED_FIX,BAND,COL,prepared,fixture_state,quadrature,group_result)
from chianti_tools.rt.bhw_frequency_refinement import source_grid,source_check,adaptive_grid,local_rates,relative_l1
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.sed import SED

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=LIB);p.add_argument('--atomic-root',type=Path,default=ATOMIC)
    p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--mpi',action='store_true')
    p.add_argument('--reference',type=Path);a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD;rank=comm.rank;size=comm.size
    else:comm=None;rank=0;size=1
    if size>3:raise ValueError('fixture supports at most 3 ranks')
    d=PhotoCrossSections(a.atomic_root);p0=prepared(source_grid(d,LAYOUT,SED_FIX,16,band=BAND),a.library,a.atomic_root)
    base=p0.grid;fine=source_grid(d,LAYOUT,SED_FIX,512,base.edges_eV,include_sed_knots=True,band=BAND)
    adaptive,h=adaptive_grid(d,LAYOUT,SED_FIX,base,COL,extra=64,tolerance=1e-5,library=a.library)
    if rank==0:
        truth=quadrature(d,a.library);report={}
        for n,g in [('coarse',base),('fine',fine),('adaptive',adaptive)]:
            source_check(g.bin(SED_FIX),SED_FIX);r=group_result(d,g,a.library)
            report[n]={'actual_groups':len(g.edges_eV)-1,**{k:float(relative_l1(r[k],v)) for k,v in truth.items()}}
        for k in truth:
            for n in ('fine','adaptive'):
                if not report[n][k]<min(.01,report['coarse'][k]):raise ValueError('thick fixture '+n+' '+k)
        sed=SED.from_shape(ROOT/'examples/sed/pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
        baseline=prepared(source_grid(d,WARM_LAYOUT,sed,64),a.library,a.atomic_root).grid
        if len(baseline.edges_eV)-1!=486:raise ValueError('accepted baseline count')
        report['PG1211_groups']={}
        for n in (64,128,256,512,1024):
            g=source_grid(d,WARM_LAYOUT,sed,n,baseline.edges_eV)
            np.testing.assert_array_equal(g.edges_eV,prepared(g,a.library,a.atomic_root).grid.edges_eV)
            source_check(g.bin(sed),sed);report['PG1211_groups'][str(n)]=len(g.edges_eV)-1
    else:report=None
    p=prepared(adaptive,a.library,a.atomic_root);src=p.grid.bin(SED_FIX);st=fixture_state()
    ix=np.arange(rank,3,size);sub=PlasmaState(LAYOUT,st.temperature_K[ix],st.hydrogen_density_cm3[ix],st.abundance_per_H,st.fractions[ix])
    c=np.c_[np.arange(1.,4.),np.zeros((3,2))]
    r=local_rates(p,src,sub,(COL@p.branches.base.sigma_cm2)[ix],c[ix],np.zeros(3),library=a.library)
    got=comm.gather((ix,r),root=0) if comm else [(ix,r)]
    if rank==0:
        allr={k:np.empty((3,*v.shape[1:])) for k,v in r.items()}
        for rows,rr in got:
            for k in rr:allr[k][rows]=rr[k]
        ref=local_rates(p,src,st,COL@p.branches.base.sigma_cm2,c,np.zeros(3),library=a.library)
        for k in ref:np.testing.assert_allclose(allr[k],ref[k],rtol=1e-12,atol=0)
        if a.reference:
            with np.load(a.reference) as z:
                for k in allr:np.testing.assert_allclose(allr[k],z[k],rtol=1e-12,atol=0)
        a.out_dir.mkdir(parents=True,exist_ok=False);np.savez_compressed(a.out_dir/'result.npz',**allr)
        report.update(status='PASS',rank_count=size,refinement_history=h,scope='manufactured fixed ionic columns, continuous Verner quadrature and FS10 local MPI parity; not BHW coupled-state convergence')
        (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
        print('PASS M12.10.3 thick spectral fixture',size,'ranks',json.dumps(report),flush=True)

if __name__=='__main__':main()

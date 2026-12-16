"""M12.8c official HEASoft XSTAR adapter. No external data fabricated."""
from __future__ import annotations
import csv
import math
import os
import re
from pathlib import Path
import numpy as np
from .reference_models import SYMBOLS, BAND_EV, moments, xstar_abundances, zone_diagnostics, read_xstar
from .sed import SED, EV_ERG

# Published XSTAR xdef input table, NOT evidence of the installed table.
# Independently verify effective abundances from native output/source before
# accepting physical comparisons, especially the metals.
XDEF = dict(zip(SYMBOLS, (1., .1, 1e-10, 1e-10, 1e-10, 3.7e-4, 1.1e-4,
    6.8e-4, 3.98e-8, 2.8e-5, 1.78e-6, 3.5e-5, 2.45e-6, 3.5e-5,
    3.31e-7, 1.6e-5, 3.98e-7, 4.5e-6, 8.91e-8, 2.1e-6, 1.66e-9,
    1.35e-7, 2.51e-8, 7.08e-7, 2.51e-7, 2.5e-5, 1.26e-7, 2e-6,
    3.16e-8, 1.58e-8)))
FLOOR=1e-28
WING=1e-4
NATIVE_L1=.01
MOMENT_RTOL=.001
THIN_TAU=.01

def require(ok,message):
    if not ok:raise ValueError(message)


def resolve_heasoft_installation(headas, executable, data, par):
    """Require exact initialized installation entries, allowing symlink targets.

    HEASoft's top-level architecture directory may link to component build
    directories outside HEADAS. Compare each resolved target against the
    canonical entrypoint, not containment of its target in HEADAS.
    """
    headas=Path(headas).resolve(strict=True)
    expected=dict(executable=headas/'bin'/'xstar',data=headas/'refdata',
                  parameter_template=headas/'syspfiles'/'xstar.par')
    supplied=dict(executable=Path(executable),data=Path(data),parameter_template=Path(par))
    actual={k:v.resolve(strict=True) for k,v in supplied.items()}
    for k,v in expected.items():
        require(actual[k]==v.resolve(strict=True),'not initialized HEASoft '+k+' entrypoint')
    require(actual['executable'].is_file() and os.access(actual['executable'],os.X_OK)
            and actual['data'].is_dir() and actual['parameter_template'].is_file(),
            'invalid native installation')
    return dict(headas=str(headas),entrypoints={k:str(v) for k,v in expected.items()},
                supplied={k:str(v.absolute()) for k,v in supplied.items()},
                resolved={k:str(v) for k,v in actual.items()})

def shape(case):
    """Counted, peak-relative F_E (spectun=0); bound floor and wing changes."""
    s=case.spectrum
    e=s.energy_eV; f=s.luminosity_erg_s_eV; peak=float(f.max())
    lo,hi=e[[0,-1]]
    x=np.r_[min(.001,lo*(1-2*WING)),lo*(1-WING),e,hi*(1+WING),max(1e6,hi*(1+2*WING))]
    y=np.r_[FLOOR,FLOOR,np.maximum(f/peak,FLOOR),FLOOR,FLOOR]
    require(np.all(np.diff(x)>0),'nonincreasing XSTAR spectrum table')
    mapped=SED(x,y*peak,'loglog')
    loss={}
    for key,integral in [('energy','ionizing_luminosity'),('photons','photon_rate')]:
        a=getattr(s,integral);b=getattr(mapped,integral)
        original=a(lo,hi); added=b(x[0],lo)+b(hi,x[-1])
        internal=b(lo,hi)-original
        # Flooring only raises the original interpolant except intervals
        # touching exact zero (bound those separately using endpoint maxima).
        floor_bound=2*peak*FLOOR*(hi-lo)
        if key=='photons':floor_bound/=lo*EV_ERG
        loss[key]=float((abs(internal)+added+floor_bound)/original)
    require(max(loss.values())<=.001,'nonnegligible XSTAR input wings/floor')
    text=str(len(x))+'\n'+''.join(f'{a:.17e} {b:.17e}\n' for a,b in zip(x,y))
    return text,loss

def parameters(case,column,*,ncn2=19999,baseline=XDEF):
    """Explicit standalone 2.59 parameter deck, checked against installed .par."""
    require(column in (case.column_cm2,case.column_cm2/10),'unregistered column')
    require(ncn2 in (9999,19999,39999),'unregistered continuum resolution')
    ab=xstar_abundances(case.abundance,baseline)
    xi=moments(case.spectrum,case.n_H)['xi_erg_cm_s']
    p=dict(cfrac=0.,temperature=(case.temperature_K or 2e4)/1e4,
           lcpres=0,pressure=.03,density=case.n_H,spectrum='file',
           spectrum_file='shape.dat',spectun=0,trad=-1.,rlrad38=1e-6,
           column=column,rlogxi=math.log10(xi),abundtbl='xdef',
           modelname=case.name, nsteps=1,niter=-99 if case.mode=='fixed_T' else 99,
           lwrite=0,lprint=0,lstep=0,npass=1,emult=.5,taumax=5.,
           xeemin=1e-4,critf=1e-10,vturbi=1.,radexp=0.,ncn2=ncn2,loopcontrol=0)
    p.update({s.lower()+'abund':v for s,v in ab.items()})
    return p

def parameter_args(p):
    return [f'{k}={v:.17g}' if isinstance(v,float) else f'{k}={v}' for k,v in p.items()]

def check_par_file(path,params):
    """Discover supported parameter names; never silently omit a switch."""
    with Path(path).open() as f:
        keys={r[0].strip() for r in csv.reader(f) if r and not r[0].startswith('#')}
    missing=set(params)-keys
    require(not missing,'installed XSTAR parameter file lacks '+str(sorted(missing)))

def reported_version(log):
    versions=set(re.findall(r'(?i)\bxstar\s+version\s+([0-9]+\.[0-9]+[a-z0-9]*)\b',log))
    require(len(versions)==1,'missing/ambiguous native XSTAR version')
    return next(iter(versions))

def input_audit(case,e,incident,transmitted,radius_cm):
    """Actual native continuum points, no amplitude fitting or extrapolation.

    The FITS specific luminosity is in 1e38 erg/s/erg. Sample and integrate
    the native spectrum with its explicit piecewise-linear reconstruction.
    Exact canonical integrations provide independent reference moments.
    """
    e=np.asarray(e,float); l=np.asarray(incident,float); tr=np.asarray(transmitted,float)
    require(e.ndim==1 and len(e)>2 and e.shape==l.shape==tr.shape and
            np.isfinite(e).all() and np.isfinite(l).all() and np.isfinite(tr).all()
            and e[0]>0 and np.all(np.diff(e)>0) and np.all(l>=0) and np.all(tr>=0)
            and math.isfinite(radius_cm) and radius_cm>0,'invalid native continuum')
    s=case.spectrum; lo,hi=s.energy_eV[[0,-1]]
    # If coverage fails, record omitted physical energy; cannot qualify.
    left=s.ionizing_luminosity(lo,min(hi,e[0])) if e[0]>lo else 0.
    right=s.ionizing_luminosity(max(lo,e[-1]),hi) if e[-1]<hi else 0.
    missing=(left+right)/s.bolometric_luminosity()
    require(e[0]<=lo and e[-1]>=hi,
            f'native grid does not span canonical support; omitted energy fraction {missing:.8g}')
    factor=1e38*EV_ERG/(4*math.pi*radius_cm**2)
    actual=SED(e,l*factor,'linear')
    mm=moments(s,case.n_H); observed=moments(actual,case.n_H)
    errors={k:abs(observed[k]/mm[k]-1) for k in mm}
    # Integrate true interval totals, compare on native adjacent nodes,
    # including each support edge; never infer native bin widths.
    x=np.unique(np.r_[e,lo,hi]); a=x[:-1];b=x[1:]
    v=actual.evaluate(x); ae=(v[:-1]+v[1:])*(b-a)/2
    ratio=(b-a)/a; logr=np.log1p(ratio)
    rem=np.where(ratio<1e-4,a*ratio**2*(.5-ratio/3+ratio**2/4),b-a-a*logr)
    ap=(v[:-1]*logr+(v[1:]-v[:-1])*rem/(b-a))/EV_ERG
    ce=np.zeros_like(a); cp=np.zeros_like(a)
    for i in np.flatnonzero((b>lo)&(a<hi)):
        ce[i]=s.ionizing_luminosity(a[i],b[i]);cp[i]=s.photon_rate(a[i],b[i])
    l1e=float(np.sum(abs(ae-ce))/s.bolometric_luminosity())
    l1p=float(np.sum(abs(ap-cp))/s.photon_rate())
    # All intervals with material incident continuum count toward optical depth.
    w=np.zeros_like(e);w[0]=(e[1]-e[0])/2;w[-1]=(e[-1]-e[-2])/2;w[1:-1]=(e[2:]-e[:-2])/2
    flux=l*factor; energy=flux*w;photons=energy/(e*EV_ERG)
    mask=(energy>1e-12*s.bolometric_luminosity())|(photons>1e-12*s.photon_rate())
    require(mask.any() and np.all(tr[mask]>0),'opaque or missing direct continuum')
    tau=-np.log(tr[mask]/l[mask])
    excl=dict(energy=float(energy[~mask].sum()/s.bolometric_luminosity()),
              photons=float(photons[~mask].sum()/s.photon_rate()))
    report=dict(support_eV=[float(e[0]),float(e[-1])],energy_L1=l1e,photon_L1=l1p,
                moment_errors=errors,actual_moments=observed,maximum_abs_tau=float(np.max(abs(tau))),excluded=excl)
    require(max(l1e,l1p)<=NATIVE_L1 and max(errors.values())<=MOMENT_RTOL,'XSTAR incident spectrum mismatch '+str(report))
    require(report['maximum_abs_tau']<=THIN_TAU and max(excl.values())<=1e-8,'XSTAR direct continuum not thin '+str(report))
    return report

def native_geometry(tables, case, params):
    """Recognize a single finite cell with optional zero-width face and padding.

    Reject additional finite cells, nonzero padding, misplaced face samples,
    and mismatched heating/cooling geometry. Never pick an arbitrary row.
    """
    a=tables['ABUNDANCES']
    fields=('radius','delta_r','n_p','temperature','ion_parameter','x_e')
    n=len(a['radius'])
    require(n>0,'empty XSTAR zone table')
    for name,t in tables.items():
        require(all(len(v)==n and np.isfinite(v).all() for v in t.values()),
                'native table row count or nonfinite: '+name)
        for k in fields:
            require(np.array_equal(t[k],a[k]),'native geometry mismatch '+name+' '+k)
    active=np.flatnonzero(a['delta_r']>0)
    require(len(active)==1 and np.all(a['delta_r']>=0),'not exactly one finite physical cell')
    cell=int(active[0])
    require(cell in (0,1),'unexpected face sample layout')
    face=0
    for i in range(cell+1,n):
        require(all(v[i]==0 for t in tables.values() for v in t.values()),
                'nonzero trailing native row')
    radius=float(a['radius'][face]); dr=float(a['delta_r'][cell])
    expected=math.sqrt(params['rlrad38']*1e38/(case.n_H*10**params['rlogxi']))
    require(radius>0 and abs(radius/expected-1)<=.001,'native illuminated radius mismatch')
    require(abs(dr*float(a['n_p'][cell])/params['column']-1)<=.01,'native column mismatch')
    for i in range(cell+1):
        require(abs(a['n_p'][i]/case.n_H-1)<=.001 and
                abs(a['ion_parameter'][i]-params['rlogxi'])<=.001 and
                abs(a['radius'][i]/radius-1)<=.001,'native face/cell physical mismatch')
    require(dr/radius<=.001,'native shell not geometrically thin')
    return dict(rows=n,face=face,finite_cell=cell,padding_rows=list(range(cell+1,n)),
                radius_cm=radius,delta_r_cm=dr,column_cm2=dr*float(a['n_p'][cell]))


def abundance_audit(case, log):
    """Read actual effective abundances, not the proposed xdef multipliers."""
    pattern=r"(?im)^\s*([A-Za-z]{1,2})\s*abund\s*=\s*(\S+)\s+(\S+)\s+(\S+)\s*$"
    effective={}
    for m in re.finditer(pattern,log):
        sym=m[1].capitalize()
        require(sym in SYMBOLS and sym not in effective,'ambiguous native abundance '+sym)
        effective[sym]=float(m[3])
    require(set(effective)==set(SYMBOLS),'incomplete native effective abundance table')
    for sym,expected in case.abundance.items():
        got=effective[sym]
        require(math.isfinite(got) and (abs(got/expected-1)<=.001 if expected else got==0),
                'native effective abundance mismatch '+sym+': '+str(got)+' vs '+str(expected))
    return effective


def read_native_probe(case,root,params):
    """Read only geometrically and spectrally audited native results."""
    from astropy.io import fits
    from .reference_models import compare_zones
    root=Path(root)
    with fits.open(root/'xout_abund1.fits',memmap=False) as h:
        tables={name:{k.lower():np.asarray(h[name].data[k],float) for k in h[name].columns.names}
                for name in ('ABUNDANCES','HEATING','COOLING')}
        g=native_geometry(tables,case,params)
    zones=[]
    for i in sorted({g['face'],g['finite_cell']}):
        z=read_xstar(root/'xout_abund1.fits',abundance=case.abundance,row=i,rows=g['rows'],
                     density_convention='n_p=n_H;x_e=n_e/n_H')
        diag=zone_diagnostics(case,z)
        require(abs(diag['charge_residual_per_H'])<=.001,'native XSTAR charge closure')
        if case.mode=='thermal_equilibrium':
            require(diag['thermal_residual'] is not None and abs(diag['thermal_residual'])<=.01,'native thermal residual')
        zones.append((z,diag))
    z,diag=zones[0]
    cmp=compare_zones(z,zones[-1][0])
    require(max(x['total_variation'] for x in cmp['ions'].values())<=.002 and
            max(x['symmetric_relative'] for x in cmp['scalars'].values())<=.01,'face/finite-cell disagreement')
    diag['geometry']=g;diag['face_cell_comparison']=cmp
    diag['effective_abundances']=abundance_audit(case,(root/'xout_step.log').read_text())
    with fits.open(root/'xout_cont1.fits',memmap=False) as h:
        a=h['XSTAR_SPECTRA'].data
        report=input_audit(case,a['energy'],a['incident'],a['transmitted'],g['radius_cm'])
    return z,diag,report

def triad(xstar,chianti,cloudy):
    """No forced agreement: report signed shifts and all pairwise distances."""
    from .reference_models import compare_zones
    result=dict(xstar_chianti=compare_zones(xstar,chianti),
                xstar_cloudy=compare_zones(xstar,cloudy),
                chianti_cloudy=compare_zones(chianti,cloudy))
    if 'Fe' in xstar.fractions:
        a,b,c=(z.fractions['Fe'] for z in (xstar,chianti,cloudy))
        result['Fe']=dict(stages=[dict(charge=q,xstar=float(x),chianti=float(y),cloudy=float(z),
                        xstar_minus_chianti=float(x-y),xstar_minus_cloudy=float(x-z))
                        for q,(x,y,z) in enumerate(zip(a,b,c))],
                        mean_charge=[float(np.dot(np.arange(len(v)),v)) for v in (a,b,c)])
    return result

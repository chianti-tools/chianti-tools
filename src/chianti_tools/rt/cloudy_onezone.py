"""M12.8b Cloudy C24 one-zone adapter. Native files, no fitted reference data.

The finite-volume continuum audit is separate from M12.8a's exact canonical
SED identity. Cloudy outputs are never rescaled to force agreement.
"""
import math
from pathlib import Path
import numpy as np
from .reference_models import BAND_EV, SYMBOLS, Zone, moments, zone_diagnostics
from .sed import RYD_EV, EV_ERG, C_CM_S

NAMES = dict(zip(SYMBOLS, ('hydrogen helium lithium beryllium boron carbon nitrogen oxygen fluorine neon sodium magnesium aluminium silicon phosphorus sulphur chlorine argon potassium calcium scandium titanium vanadium chromium manganese iron cobalt nickel copper zinc').split()))
# Explicit provisional C24 acceptance thresholds, never adjusted after runs.
SPECTRAL_L1 = .01
MOMENT_RTOL = .001
COLUMN_RTOL = .01
THIN_TAU = .01
COLUMN_TV = .002
CHARGE_ATOL = .001

def require(ok, message):
    if not ok:
        raise ValueError(message)

def deck(case, column, resolution=.1):
    """Return deck, relative F_nu table and omitted canonical tail fractions."""
    require(column in (case.column_cm2, case.column_cm2/10), 'unregistered column')
    require(resolution in (.1,.05), 'unregistered continuum resolution')
    s=case.spectrum
    f=s.luminosity_erg_s_eV
    good=np.flatnonzero(f/f.max()>=1e-60)
    require(len(good)>=2 and good[0]==0 and np.array_equal(good,np.arange(good[-1]+1)), 'unsupported SED zeros')
    e=s.energy_eV[:good[-1]+1]; v=f[:len(e)]/f.max()
    losses=dict(energy=0.,photons=0.)
    if e[-1]<s.energy_eV[-1]:
        losses=dict(energy=s.ionizing_luminosity(e[-1],s.energy_eV[-1])/s.bolometric_luminosity(),
                    photons=s.photon_rate(e[-1],s.energy_eV[-1])/s.photon_rate())
    require(max(losses.values())<=1e-12, 'nonnegligible removed SED tail')
    lines=['title M12.8b '+case.name, 'table SED "shape.sed"',
           f'ionization parameter {math.log10(moments(s,case.n_H)["U_H"]):.16g}',
           f'hden {math.log10(case.n_H):.16g}', 'no molecules',
           'set trimming off', f'set continuum resolution {resolution:g}',
           f'set dr {math.log10(column/case.n_H):.16g}', 'stop zone 1',
           'iterate 2']
    for sym in SYMBOLS[1:]:
        a=case.abundance[sym]
        lines.append(f'element {NAMES[sym]} abundance {math.log10(a):.16g}' if a else f'element {NAMES[sym]} off')
    if case.mode=='fixed_T':
        lines.append(f'constant temperature {math.log10(case.temperature_K):.16g}')
    lines += ['save overview "overview.dat" last no hash',
              'save cooling "cooling.dat" last no hash',
              'save radius "radius.dat" last no hash',
              'save continuum "continuum.dat" units Ryd no isotropic last no hash',
              'save continuum bins "bins.dat" units Ryd last no hash']
    for sym,a in case.abundance.items():
        if a: lines.append(f'save element {NAMES[sym]} "ion_{sym}.dat" density last no hash')
    shape=''.join(f'{x/RYD_EV:.17g} {y:.17g}\n' for x,y in zip(e,v))
    return '\n'.join(lines)+'\n',shape,losses

def rows(path, min_cols, header=None, prefix=None):
    """C24 tab/space numeric columns; ignore only explicit comment records."""
    lines=Path(path).read_text().splitlines()
    if header:
        require(any(x.lstrip().startswith('#') and header.lower() in x.lower() for x in lines), f'{path}: unrecognized header')
    result=[]
    for ln in lines:
        ln=ln.strip()
        if not ln or ln.startswith('#'):continue
        vals=ln.split()
        require(len(vals)>=min_cols, f'{path}: short numeric row')
        take=vals[:prefix] if prefix else vals
        try: result.append([float(x) for x in take])
        except ValueError as e: raise ValueError(f'{path}: invalid numeric row') from e
    a=np.array(result,dtype=float)
    require(a.ndim==2 and a.shape[0]>0 and np.isfinite(a).all(),f'{path}: invalid data')
    return a

def one(path, min_cols, header=None, prefix=None):
    a=rows(path,min_cols,header,prefix)
    require(len(a)==1,f'{path}: expected exactly one final zone')
    return a[0]

def read_zone(case, root, column):
    root=Path(root)
    # C24 save overview: depth, Te, Htot, hden, eden.
    o=one(root/'overview.dat',5,'hden',5)
    # C24 cooling: depth, temperature, total heating, total cooling.
    c=one(root/'cooling.dat',4,'depth',4)
    r=one(root/'radius.dat',4,'dr',4)
    require(r[0]==1 and r[3]>0 and abs(r[3]*o[3]/column-1)<=COLUMN_RTOL,'actual one-zone column mismatch')
    require(abs(c[0]-o[0])<=.001*max(abs(o[0]),1) and abs(c[1]/o[1]-1)<.001,'inconsistent overview/cooling zone')
    frac={}; closure={}
    for sym,ab in case.abundance.items():
        if not ab:continue
        n=SYMBOLS.index(sym)+2
        # First field depth, then all charge-state number densities. Extra
        # iso-level/molecular fields are not included in the atomic sum.
        a=one(root/f'ion_{sym}.dat',n+1,None,n+1)
        require(abs(a[0]-o[0])<=.001*max(abs(o[0]),1),'ion zone mismatch')
        v=a[1:]; actual=v.sum()
        require(np.all(v>=0) and actual>0,'invalid ionic densities')
        closure[sym]=float(actual/(ab*o[3])-1)
        require(abs(closure[sym])<=.001,'atomic abundance closure '+sym)
        frac[sym]=v/actual
    z=Zone(o[3],o[4],o[1],c[2],c[3],frac,('Cloudy total heat/cooling; ionic fractions from absolute densities',))
    d=zone_diagnostics(case,z)
    require(abs(d['charge_residual_per_H'])<=CHARGE_ATOL,'reference charge closure')
    return z,dict(actual_column_cm2=float(r[3]*o[3]),abundance_closure=closure,**d)

def audit_continuum(case, root):
    """Compare actual native incident nuFnu and transmitted direct continuum.

    Use native center/width bins, piecewise constant F_E, exact canonical
    integrals over the same intervals. No artificial zero-tail extension or
    flux rescaling. Rounding of the tabulated grid is not used to renormalize.
    """
    root=Path(root)
    b=rows(root/'bins.dat',3,'Ryd',3)
    c=rows(root/'continuum.dat',3,'incident',3)
    require(len(b) in (len(c),len(c)+1) and len(c)>2,'continuum/bin length mismatch')
    sentinel=int(len(b)-len(c)); b=b[:len(c)]
    e=b[:,0]*RYD_EV; dw=b[:,2]*RYD_EV
    require(np.all(e>0) and np.all(dw>0) and np.all(np.diff(e)>0)
            and np.allclose(b[:,0],b[:,1],rtol=5e-4,atol=0)
            and np.allclose(c[:,0],b[:,0],rtol=5e-4,atol=0),'native continuum grid mismatch')
    require(np.all(c[:,1:3]>=0),'negative continuum')
    lo=e-dw/2; hi=e+dw/2
    require(np.all(lo>0) and np.all(np.abs(lo[1:]-hi[:-1])<=.003*np.maximum(dw[1:],dw[:-1])+5e-4*e[1:]),'discontinuous bin grid')
    s=case.spectrum; mm=moments(s,case.n_H)
    require(lo[0]<=s.energy_eV[0] and hi[-1]>=s.energy_eV[-1],'native mesh does not cover canonical support')
    fe=c[:,1]/e
    actualE=fe*dw
    actualP=fe*np.log(hi/lo)/EV_ERG
    expectedE=np.zeros_like(e); expectedP=np.zeros_like(e)
    for i in np.flatnonzero((hi>s.energy_eV[0])&(lo<s.energy_eV[-1])):
        expectedE[i]=s.ionizing_luminosity(lo[i],hi[i])
        expectedP[i]=s.photon_rate(lo[i],hi[i])
    totalE=s.bolometric_luminosity(); totalP=s.photon_rate()
    l1E=float(np.sum(abs(actualE-expectedE))/totalE)
    l1P=float(np.sum(abs(actualP-expectedP))/totalP)
    def integrate(a,b):
        l=np.maximum(lo,a); h=np.minimum(hi,b); m=h>l
        return float(np.sum(fe[m]*(h[m]-l[m]))),float(np.sum(fe[m]*np.log(h[m]/l[m]))/EV_ERG)
    F,P=integrate(*BAND_EV); _,PH=integrate(BAND_EV[0],hi[-1])
    vals=dict(F_ion_erg_cm2_s=F,phi_common_cm2_s=P,phi_H_cm2_s=PH,U_common=P/(case.n_H*C_CM_S),U_H=PH/(case.n_H*C_CM_S),xi_erg_cm_s=4*math.pi*F/case.n_H,mean_energy_erg=F/P,F_total_erg_cm2_s=float(actualE.sum())) if P>0 else {}
    require(vals,'empty ionizing continuum')
    errors={k:abs(vals[k]/mm[k]-1) for k in mm}
    # Exclude only energetically negligible bins, recording excluded fraction.
    mask=(actualE>1e-12*totalE)|(actualP>1e-12*totalP)
    require(mask.any() and np.all(c[mask,2]>0),'opaque or empty continuum')
    tau=-np.log(c[mask,2]/c[mask,1])
    exclusions=dict(energy=float(actualE[~mask].sum()/totalE),photons=float(actualP[~mask].sum()/totalP))
    report=dict(bins=len(e),trailing_check_bin=sentinel,energy_L1=l1E,photon_L1=l1P,actual_moments=vals,moment_errors=errors,
                tau_max=float(np.max(tau)),tau_min=float(np.min(tau)),excluded=exclusions)
    require(l1E<=SPECTRAL_L1 and l1P<=SPECTRAL_L1 and max(errors.values())<=MOMENT_RTOL,'actual incident spectrum mismatch: '+str(report))
    require(np.max(abs(tau))<=THIN_TAU and max(exclusions.values())<=1e-8,'direct continuum not optically thin: '+str(report))
    return report

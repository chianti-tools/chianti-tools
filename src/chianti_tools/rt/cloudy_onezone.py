"""M12.8b Cloudy C25.00 / C23.01 one-zone adapter. Native files, no fitted reference data.

The finite-volume continuum audit is separate from M12.8a's exact canonical
SED identity. Cloudy outputs are never rescaled to force agreement.
"""
import math
import os
import re
from pathlib import Path
import numpy as np
from .reference_models import BAND_EV, SYMBOLS, Zone, moments, zone_diagnostics
from .sed import RYD_EV, EV_ERG, C_CM_S

NAMES = dict(zip(SYMBOLS, ('hydrogen helium lithium beryllium boron carbon nitrogen oxygen fluorine neon sodium magnesium aluminium silicon phosphorus sulphur chlorine argon potassium calcium scandium titanium vanadium chromium manganese iron cobalt nickel copper zinc').split()))
# Explicit provisional acceptance thresholds, never adjusted after runs.
SPECTRAL_L1 = .01
MOMENT_RTOL = .001
COLUMN_RTOL = .01
THIN_TAU = .01
COLUMN_TV = .002
CHARGE_ATOL = .001

def require(ok, message):
    if not ok:
        raise ValueError(message)

# Public stable releases; do not accept arbitrary releases or RCs.
CLOUDY_RELEASES = ("25.00", "23.01")

def validate_cloudy_version(version):
    require(version in CLOUDY_RELEASES,
            "real run requires a supported stable Cloudy release: 25.00 or 23.01")
    return version

def cloudy_search_path(case_root, data_root):
    """Explicit per-process local SED search followed by immutable release data."""
    case=Path(case_root).resolve(strict=True)
    data=Path(data_root).resolve(strict=True)
    require(case.is_dir() and data.is_dir() and case!=data
            and not case.is_relative_to(data) and not data.is_relative_to(case),
            'Cloudy case and release-data directories must be separate')
    require((case/'shape.sed').is_file() and not (case/'shape.sed').is_symlink(),
            'missing local canonical shape.sed')
    require(not (data/'shape.sed').exists() and not (data/'SED'/'shape.sed').exists()
            and not (case/'SED'/'shape.sed').exists(),
            'ambiguous Cloudy shape.sed search')
    parts=[str(case),str(data)]
    require(all(os.pathsep not in p for p in parts),'unsupported separator in Cloudy path')
    return os.pathsep.join(parts)

def validate_cloudy_log(log, version):
    """Check the actual release banner and successful termination, not a filename."""
    validate_cloudy_version(version)
    banners = re.findall(r"(?im)^[ \t]*Cloudy[ \t]+c?(\d+\.\d+(?:\.\d+)?)[ \t\r]*$", log)
    require(banners == [version], "Cloudy release banner absent, ambiguous or mismatched")
    require(re.search(r"(?i)Cloudy exited OK", log) is not None,
            "Cloudy success marker absent")
    # C25.00 emits this advisory for intentionally finite-support incident
    # spectra. Preserve it in the report; never bypass the actual continuum
    # energy/photon/attenuation checks. Only the exact observed line is exempt.
    advisories=[]
    for line in log.splitlines():
        line=line.strip()
        zero_advisory=(version=="25.00" and re.fullmatch(
            r"[0-9]+ cells in the incident continuum have zero intensity\.  Problems\?\?\?",line) is not None)
        if zero_advisory:
            advisories.append(line)
            continue
        require(not re.search(r"(?i)PROBLEM|DISASTER|ABORT|convergence failure|failed to converge",line),
                "Cloudy problem/convergence marker: "+line)
        if re.search(r"(?i)warning|caution",line):
            advisories.append(line)
    return advisories

def species_labels(case):
    """Cloudy charge-state labels, in canonical element and charge order."""
    return [sym + ('' if q == 0 else '+' if q == 1 else f'+{q}')
            for sym, ab in case.abundance.items() if ab
            for q in range(SYMBOLS.index(sym)+2)]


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
    # SAVE ELEMENT DENSITY rounds to three significant digits in C25.
    # Retain these exports, but request the native higher-precision species
    # densities for the unchanged abundance and charge-closure gates.
    lines += ['save species densities "species.dat" last no hash']
    lines += [f'"{label}"' for label in species_labels(case)]
    lines += ['end of species']
    shape=''.join(f'{x/RYD_EV:.17g} {y:.17g}\n' for x,y in zip(e,v))
    return '\n'.join(lines)+'\n',shape,losses

def rows(path, min_cols, header=None, prefix=None):
    """Expected tab/space numeric columns; ignore only explicit comment records."""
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

def read_species(case, path):
    """Read one absolute-density row with explicit ordered species labels."""
    labels=species_labels(case)
    lines=Path(path).read_text().splitlines()
    headers=[line.strip().split() for line in lines if line.lstrip().startswith('#')]
    require(headers == [['#depth','densities',*labels]],
            'unexpected species density header/order: '+str(headers))
    vals=[line.split() for line in lines if line.strip() and not line.lstrip().startswith('#')]
    require(len(vals)==1 and len(vals[0])==len(labels)+1,
            'expected exactly one complete species density row')
    try: a=np.asarray(vals[0],dtype=float)
    except ValueError as e: raise ValueError('invalid species density row') from e
    require(np.isfinite(a).all() and np.all(a[1:]>=0),'invalid species density row')
    # Native SAVE SPECIES densities prints six significant digits (or zero).
    # Fail closed if a different release emits a rounded positive value.
    require(all(x==0 or re.fullmatch(r'[0-9]\.[0-9]{4,}[eE][+-]?[0-9]+',token)
                for x,token in zip(a[1:],vals[0][1:])),
            'species density output lacks required precision')
    return a


def read_zone(case, root, column):
    root=Path(root)
    # Expected save overview: depth, Te, Htot, hden, eden.
    o=one(root/'overview.dat',5,'hden',5)
    # Expected cooling: depth, temperature, total heating, total cooling.
    c=one(root/'cooling.dat',4,'depth',4)
    r=one(root/'radius.dat',4,'dr',4)
    require(r[0]==1 and r[3]>0 and abs(r[3]*o[3]/column-1)<=COLUMN_RTOL,'actual one-zone column mismatch')
    require(abs(c[0]-o[0])<=.001*max(abs(o[0]),1) and abs(c[1]/o[1]-1)<.001,'inconsistent overview/cooling zone')
    sp=read_species(case,root/'species.dat')
    require(abs(sp[0]-o[0])<=.001*max(abs(o[0]),1),'species zone mismatch')
    frac={}; closure={}; coarse_closure={}; coarse_difference={}; offset=1
    for sym,ab in case.abundance.items():
        if not ab:continue
        n=SYMBOLS.index(sym)+2
        # First field depth, then all charge-state number densities. Extra
        # iso-level/molecular fields are not included in the atomic sum.
        a=one(root/f'ion_{sym}.dat',n+1,None,n+1)
        require(abs(a[0]-o[0])<=.001*max(abs(o[0]),1),'ion zone mismatch')
        coarse=a[1:]
        v=sp[offset:offset+n]; offset+=n; actual=v.sum()
        require(np.all(coarse>=0) and np.all(v>=0) and actual>0,'invalid ionic densities')
        expected=ab*o[3]
        coarse_closure[sym]=float(coarse.sum()/expected-1)
        coarse_difference[sym]=float(np.max(abs(v-coarse))/expected)
        closure[sym]=float(actual/expected-1)
        require(abs(closure[sym])<=.001,'atomic abundance closure '+sym)
        frac[sym]=v/actual
    require(offset==len(sp),'species charge-state count mismatch')
    z=Zone(o[3],o[4],o[1],c[2],c[3],frac,('Cloudy total heat/cooling; ionic fractions from native high-precision species densities',))
    d=zone_diagnostics(case,z)
    require(abs(d['charge_residual_per_H'])<=CHARGE_ATOL,'reference charge closure')
    return z,dict(actual_column_cm2=float(r[3]*o[3]),abundance_closure=closure,coarse_element_abundance_closure=coarse_closure,
                  coarse_element_max_stage_difference_per_element=coarse_difference,**d)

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


def group_reference_spectrum(grid, sed):
    """B-only binary64 source adapter; omit only bounded underflow groups.

    No change to the canonical SED, grid, normal group moments or strict
    GroupedSED/RadiationField invariants. Bound omitted energy and photons
    using the maximum of enclosing tabulated samples (both interpolants
    are monotone within each segment).
    """
    from .energy import GroupedSED
    e=grid.edges_eV
    require(e[0]==sed.energy_eV[0] and e[-1]==sed.energy_eV[-1],
            'reference grid must cover exact SED support')
    l=np.array([sed.ionizing_luminosity(a,b) for a,b in zip(e[:-1],e[1:])])
    q=np.array([sed.photon_rate(a,b) for a,b in zip(e[:-1],e[1:])])
    tiny=np.finfo(float).tiny
    mask=(l<tiny)|(q*EV_ERG<tiny)
    indices=[]; energy_bounds=[]; photon_bounds=[]
    for i in np.flatnonzero(mask):
        a,b=e[i:i+2]
        start=max(0,int(np.searchsorted(sed.energy_eV,a,side='right'))-1)
        stop=min(len(sed.energy_eV),int(np.searchsorted(sed.energy_eV,b,side='left'))+1)
        peak=float(np.max(sed.luminosity_erg_s_eV[start:stop]))
        if peak==0:
            require(l[i]==0 and q[i]==0,'nonzero integral in empty interval')
            continue
        # Factor two and a normal-number floor keep the bound conservative
        # even when the product itself rounds or underflows.
        bound=max(tiny,2*peak*(b-a))
        energy_bounds.append(bound)
        photon_bounds.append(max(tiny,bound/(a*EV_ERG)))
        indices.append(int(i))
    ef=math.fsum(energy_bounds)/sed.bolometric_luminosity()
    pf=math.fsum(photon_bounds)/sed.photon_rate()
    require(max(ef,pf)<=1e-12,'nonnegligible underflow-limited source groups')
    l[mask]=0.;q[mask]=0.
    return GroupedSED(grid,l,q),dict(policy='binary64_underflow_only',
        omitted_nonempty_group_indices=indices,energy_fraction_upper_bound=ef,
        photon_fraction_upper_bound=pf)

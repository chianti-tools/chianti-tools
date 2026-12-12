"""Historical Athena++ spherical benchmark EOS and diagnostic normalization.

This is a source-specific reference, not a general Athena++ EOS or an applied
energy ledger. Only the audited May 20 2026 hydrodynamic benchmark is supported.
"""
from pathlib import Path
import hashlib
import numpy as np
from .cooling import _load_element, _filename, _interp
from .cooling_comparison import read_superwind_abundance

PC = 3.0856775814913673e18
MYR = 3.15576e13
MSUN = 1.98847e33
MP = 1.67262192369e-24
KB = 1.380649e-16
PLANCK = 6.62607015e-27
EV_ERG = 1.602176634e-12
LIGHT_A_S = 2.99792458e18
RHO_UNIT = MSUN / PC**3
V_UNIT = PC / MYR
PRESSURE_UNIT = RHO_UNIT * V_UNIT**2
Z_PRIORITY = (1, 2, 6, 7, 8, 10, 12, 14, 16, 26)
SYMBOLS = ('H','He','C','N','O','Ne','Mg','Si','S','Fe')
SOURCE_SHA256 = 'ee98f2c6742b4a293188aad94f49a005f3ea2b909afcaa57667def97d34b8816'
# Float32 output, including cancellation in the reconstruction of mu and T.
FLOOR_RTOL = 1e-6


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()


def read_input(path):
    """Parse actual Athena++ block parameters, ignoring comments."""
    result = {}; block = None
    for line in Path(path).read_text().splitlines():
        s = line.split('#', 1)[0].strip()
        if s.startswith('<') and s.endswith('>'):
            block = s[1:-1]; result.setdefault(block, {})
        elif '=' in s and block is not None:
            key, value = s.split('=', 1); result[block][key.strip()] = value.strip()
    return result


def shell_volumes(lo, hi, solid_angle=4*np.pi):
    """Exact disjoint spherical shell volumes in cm^3 (faces in pc)."""
    lo, hi = np.broadcast_arrays(np.asarray(lo, float), np.asarray(hi, float))
    if not np.isfinite(lo).all() or not np.isfinite(hi).all() or np.any(lo<0) or np.any(hi<=lo) or not 0 < solid_angle <= 4*np.pi:
        raise ValueError('invalid shell geometry')
    return (solid_angle/3)*PC**3*(hi-lo)*(hi*hi+hi*lo+lo*lo)


def normalize_fractions(fractions):
    blocks = []; offset = 0
    a = np.asarray(fractions, float)
    if a.ndim != 2 or a.shape[1] != sum(z+1 for z in Z_PRIORITY) or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError('invalid packed ionic fractions')
    for z in Z_PRIORITY:
        f = a[:,offset:offset+z+1]; offset += z+1
        s = f.sum(1)
        if np.any(s<=0) or np.any(abs(s-1)>1e-5): raise ValueError('invalid ionic population sum')
        blocks.append(f/s[:,None])
    return np.concatenate(blocks, axis=1)


def reconstruct_eos(rho_code, pressure_code, fractions, abundance, *, nei,
                    x_h=.76, mu_fixed=.61, mu_e=1.16, mu_floor=.5, mu_ceiling=1.4):
    """Use exact pgen units and source's fixed/multispecies EOS conventions."""
    rho, p = np.asarray(rho_code,float), np.asarray(pressure_code,float)
    a = np.asarray(abundance,float); f = normalize_fractions(fractions)
    if rho.ndim!=1 or p.shape!=rho.shape or len(f)!=len(rho) or a.shape!=(30,) or not np.isfinite(a).all() or np.any(a<0) or not np.isfinite(rho).all() or not np.isfinite(p).all() or np.any(rho<=0) or np.any(p<=0):
        raise ValueError('invalid EOS inputs')
    if not (0<x_h<=1 and 0<mu_floor<=mu_ceiling and mu_fixed>0 and mu_e>0): raise ValueError('invalid EOS parameters')
    nH=x_h*rho*RHO_UNIT/MP
    q=np.concatenate([np.arange(z+1) for z in Z_PRIORITY]); weights=np.repeat(a[np.array(Z_PRIORITY)-1],[z+1 for z in Z_PRIORITY])
    ne_per_H=f@(q*weights)
    mu=np.clip(1/(x_h*(a.sum()+ne_per_H)),mu_floor,mu_ceiling) if nei else np.full_like(rho,mu_fixed)
    ne=nH*ne_per_H if nei else rho*RHO_UNIT/(mu_e*MP)
    return dict(temperature_K=p/rho*mu*MP*V_UNIT**2/KB, rho_cgs=rho*RHO_UNIT, pressure_cgs=p*PRESSURE_UNIT, nH=nH, ne=ne, mu=mu, ne_ionic=nH*ne_per_H, fractions=f)


class HistoricalCooling:
    """Reproduce the printed-node NEI and aggregate uniform-log CIE algorithms."""
    def __init__(self, atomic_root, abundance):
        root=Path(atomic_root); self.a=np.asarray(abundance,float)
        if self.a.shape!=(30,) or not np.isfinite(self.a).all() or np.any(self.a<0): raise ValueError('invalid abundance')
        self.tables={z:_load_element(root/'cooling'/_filename(z),z)[0] for z in range(1,31)}
        self.grid=self.tables[1][:,0]; self.aggregate=np.zeros_like(self.grid); self.cie_fallback=[]
        self.gamma=[]; self.cie_tables={}
        for z,table in self.tables.items():
            if not np.array_equal(table[:,0],self.grid): raise ValueError('inconsistent GF grid')
            file=root/'cie_ion_fractions'/f'cie_Z{z:02d}.dat'
            if file.is_file():
                b=np.loadtxt(file,ndmin=2); frac=b[:,1:]
                if b.shape[1]!=z+2 or not np.isfinite(b).all() or np.any(frac<0) or np.any(np.diff(b[:,0])<=0) or np.any(frac.sum(1)<=0): raise ValueError('invalid CIE table')
                frac=frac/frac.sum(1,keepdims=True)
                self.cie_tables[z]=(b[:,0],frac)
                f=np.stack([np.interp(np.log10(self.grid),b[:,0],frac[:,z-q]) for q in range(z+1)],axis=1)
                val=np.sum(f/f.sum(1,keepdims=True)*table[:,1:-1],axis=1)
            else:
                self.cie_fallback.append(z); val=table[:,-1]
            self.aggregate+=self.a[z-1]*val
            if z in Z_PRIORITY:
                b=np.loadtxt(root/'pie_rates'/f'pie_Z{z:02d}.dat',ndmin=2)
                if b.shape[1]!=1+4*(z+1): raise ValueError('invalid PIE table')
                self.gamma.extend(b[0,-(z+1):][::-1])
        self.gamma=np.asarray(self.gamma)
    def cie(self, temperature):
        t=np.asarray(temperature,float); x=np.log10(t); g=np.log10(self.grid); y=np.log10(self.aggregate)
        # Historical code uses first printed interval for ALL aggregate intervals.
        d=g[1]-g[0]; i=np.clip(((x-g[0])/d).astype(int),0,len(g)-2)
        result=10**(y[i]+(x-g[0]-i*d)/d*(y[i+1]-y[i]))
        result=np.where(x>=g[-1],self.aggregate[-1]*np.sqrt(t/self.grid[-1]),result)
        return np.where(t<self.grid[0],0,result)
    def cie_printed(self, temperature):
        """Counterfactual aggregate interpolation on the actual printed knots."""
        t=np.asarray(temperature,float)
        return np.where(t<self.grid[0],0.,_interp(self.grid,self.aggregate[:,None],t,'superwind')[:,0])
    def cie_fractions(self, temperature):
        """Archived CIE population prescription, including endpoint clamping."""
        x=np.log10(temperature); blocks=[]
        for z in Z_PRIORITY:
            logt,f=self.cie_tables[z]
            block=np.stack([np.interp(x,logt,f[:,z-q]) for q in range(z+1)],axis=1)
            blocks.append(block/block.sum(1,keepdims=True))
        return np.concatenate(blocks,axis=1)
    def nei(self, temperature, fractions):
        t=np.asarray(temperature,float); f=normalize_fractions(fractions); priority=np.zeros(len(t)); extra=np.zeros(len(t)); offset=0
        for z,b in self.tables.items():
            if z in Z_PRIORITY:
                coeff=_interp(self.grid,b[:,1:-1],t,'superwind')
                priority+=self.a[z-1]*np.sum(coeff*f[:,offset:offset+z+1],axis=1); offset+=z+1
            else: extra+=self.a[z-1]*_interp(self.grid,b[:,-1:],t,'superwind')[:,0]
        return priority,extra
    def thin_heating(self, nH, radius_pc, fractions, *, r_floor=1e-6, factor=1.):
        f=normalize_fractions(fractions); weights=np.repeat(self.a[np.array(Z_PRIORITY)-1],[z+1 for z in Z_PRIORITY])
        return nH*(f@(weights*self.gamma))*factor/np.maximum(radius_pc,r_floor)**2


def stellar_luminosity(path, emin_ev, emax_ev, *, nbin=1000):
    """Exact historical fixed Starburst99 luminosity quadrature convention.

    The original code uses first age, LOG STELLAR, log-log interpolation,
    constant endpoint L_nu extrapolation and 1000 geometric-midpoint bins.
    This reproduces the historical estimate, not a new SED normalization.
    """
    a=np.loadtxt(path,ndmin=2); a=a[a[:,0]==a[:,0].min()]
    if a.shape[1]<5 or len(a)<2 or not np.isfinite(a).all() or np.any(a[:,1]<=0) or not 0<emin_ev<emax_ev or nbin<1:
        raise ValueError('invalid fixed stellar spectrum or energy interval')
    val=a[:,3]; ll=10**val if val.max()<100 and val.min()>-100 else val
    energy=PLANCK*LIGHT_A_S/(a[:,1]*EV_ERG); lnu=ll*a[:,1]**2/LIGHT_A_S
    mask=lnu>0; order=np.argsort(energy[mask]); e=energy[mask][order]; lnu=lnu[mask][order]
    if len(e)<2 or np.any(np.diff(e)<=0): raise ValueError('invalid SED energy knots')
    edges=np.geomspace(emin_ev,emax_ev,nbin+1); mid=np.sqrt(edges[1:]*edges[:-1])
    value=np.exp(np.interp(np.log(mid),np.log(e),np.log(lnu)))
    return dict(luminosity_erg_s=float(np.sum(value*np.diff(edges)*EV_ERG/PLANCK)),
                native_energy_min_ev=float(e[0]),native_energy_max_ev=float(e[-1]),
                age_yr=float(a[0,0]),endpoint_extension=bool(emin_ev<e[0] or emax_ev>e[-1]))


def read_pair(prim, uov):
    """Read a paired uniform spherical 1D hydro snapshot, sorted by logical block."""
    import h5py
    with h5py.File(prim,'r') as p, h5py.File(uov,'r') as u:
        for key in ('Coordinates','Time','NumCycles','NumMeshBlocks','MeshBlockSize','RootGridSize','MaxLevel'):
            if not np.array_equal(p.attrs[key],u.attrs[key]): raise ValueError('paired metadata mismatch: '+key)
        if p.attrs['Coordinates']!=b'spherical_polar' or p.attrs['MaxLevel']!=0 or tuple(p.attrs['MeshBlockSize'][1:])!=(1,1): raise ValueError('only uniform spherical 1D supported')
        for key in ('LogicalLocations','Levels','x1f','x1v','x2f','x3f'):
            if not np.array_equal(p[key][:],u[key][:]): raise ValueError('paired geometry mismatch: '+key)
        loc=p['LogicalLocations'][:]; order=np.argsort(loc[:,0]); n=len(order)
        if not np.array_equal(loc[order,0],np.arange(n)) or np.any(loc[:,1:]!=0) or np.any(p['Levels'][:]!=0): raise ValueError('invalid block partition')
        faces=p['x1f'][:][order].astype(float)
        if not np.array_equal(faces[:-1,-1],faces[1:,0]): raise ValueError('noncontiguous radial shells')
        lo=faces[:,:-1].ravel(); hi=faces[:,1:].ravel(); r=p['x1v'][:][order].astype(float).ravel()
        if np.any(r<=lo) or np.any(r>=hi) or len(r)!=p.attrs['RootGridSize'][0]: raise ValueError('invalid centers')
        theta=p['x2f'][:].astype(float); phi=p['x3f'][:].astype(float)
        if not np.all(theta==theta[0]) or not np.all(phi==phi[0]) or theta.shape!=(n,2) or phi.shape!=(n,2): raise ValueError('invalid common angular wedge')
        omega=float((np.cos(theta[0,0])-np.cos(theta[0,1]))*(phi[0,1]-phi[0,0]))
        if not 0<omega<=4*np.pi: raise ValueError('invalid angular solid angle')
        def fields(h):
            names=[x.decode() for x in h.attrs['VariableNames']]; arrays=[]
            for name in h.attrs['DatasetNames']:
                arr=h[name.decode()][:]
                if arr.ndim!=5 or arr.shape[1:]!=(n,1,1,len(r)//n): raise ValueError('invalid field dataset shape')
                arrays.append(arr[:,order,:,:,:])
            a=np.concatenate(arrays,axis=0).astype(float)
            if a.shape[0]!=len(names) or len(set(names))!=len(names): raise ValueError('invalid field names')
            a=a.reshape(len(names),-1)
            if not np.isfinite(a).all(): raise ValueError('nonfinite field')
            return dict(zip(names,a))
        return dict(time=float(p.attrs['Time']),cycles=int(p.attrs['NumCycles']),r=r,lo=lo,hi=hi,solid_angle_hdf5=omega,prim=fields(p),uov=fields(u))


def audit_snapshot(snapshot, cooling, config):
    """Reconstruct stored diagnostics; do not infer actual capped step energies."""
    p,u=snapshot['prim'],snapshot['uov']; c=config['cooling']; ph=config['photoheating']; ni=config['nei']; sw=config['problem/ssc_superwind']; rt=config['radiation_transfer']
    nei=config['ionization']['ion_fraction_mode']=='nei'; enabled=c['enable_cooling']!='none'; heated=ph['enable_photoheating']!='none'; atten=rt['enabled']=='true'
    if config['ionization']['ion_fraction_mode'] not in ('cie','nei') or c['enable_cooling'] not in ('none','GnatFerland2012') or ph['enable_photoheating'] not in ('none','Verner96') or float(c['cooling_factor'])<0 or float(ph['photoheating_factor'])<0 or (atten and rt['attenuate_photoheating']!='true'):
        raise ValueError('unsupported cooling/heating mode')
    if (sw['injection_mode']!='boundary' or sw['geometry']!='spherical' or float(c['wind_tracer_min'])>0 or float(ph['wind_tracer_min'])>0 or c['use_G17_cold']!='false' or config['compton']['enabled']!='false' or float(c['metallicity'])!=1 or float(ph['metallicity'])!=1 or (nei and any(ni[k]!='true' for k in ('use_multispecies_eos','use_multispecies_eos_in_source_terms','use_multispecies_eos_in_hydro_temperature'))) or (enabled and c['cooling_mode']!=('ion_by_ion_NEI' if nei else 'ion_by_ion_CIE')) or (heated and not nei)):
        raise ValueError('unsupported historical benchmark configuration')
    uov_f=normalize_fractions(np.stack([u[f'f_{s}{q}'+('p' if q else '')] for z,s in zip(Z_PRIORITY,SYMBOLS) for q in range(z+1)],axis=1))
    # For NEI, use independently reconstructed primitive passive scalars, not
    # the UOV fractions that are the output reference being audited.
    if nei:
        blocks=[]; i=1
        for z in Z_PRIORITY:
            blocks.append(np.stack([p[f'r{j}'] for j in range(i+z,i-1,-1)],axis=1)); i+=z+1
        independent_f=normalize_fractions(np.concatenate(blocks,axis=1))
    else:
        fixed_t=p['press']/p['rho']*float(sw['mu'])*MP*V_UNIT**2/KB
        independent_f=cooling.cie_fractions(fixed_t)
    fraction_error=np.max(np.abs(independent_f-uov_f))
    eos=reconstruct_eos(p['rho'],p['press'],independent_f,cooling.a,nei=nei,x_h=float(c['x_H']),mu_fixed=float(sw['mu']),mu_e=float(c.get('GnatFerland2012_mu_e',1.16)),mu_floor=float(ni['mu_floor']),mu_ceiling=float(ni['mu_ceiling']))
    t=eos['temperature_K']; nH=eos['nH']; ne=eos['ne']; f=eos['fractions']; v=shell_volumes(snapshot['lo'],snapshot['hi'])
    floor=max(cooling.grid[0],float(c.get('Tfloor',0))); near=abs(t/floor-1)<=FLOOR_RTOL
    # Evaluate coefficients just above the cutoff independently of its Boolean branch.
    tc=np.maximum(t,cooling.grid[0]); ten,extra=cooling.nei(tc,f)
    lam=ten+extra if nei else cooling.cie(tc)
    factor=float(c['cooling_factor']); raw=nH*ne*factor*lam
    expected=np.where(enabled & (t>floor),raw,0.); expected_lambda=np.where(enabled & (t>floor),lam,0.)
    # The printed float32 primitive state cannot recover the exact cutoff decision.
    # Verify both zero and active alternatives in the ambiguity band.
    heat_thin=cooling.thin_heating(nH,snapshot['r'],f,r_floor=float(ph['r_floor_pc']),factor=float(ph['photoheating_factor'])) if heated else np.zeros_like(t)
    heat_scale=u['rt_heat_scale']*u['rt_luminosity_scale'] if atten else np.ones_like(t)
    heat=heat_thin*heat_scale
    mesh=config['mesh']; omega=float((np.cos(float(mesh['x2min']))-np.cos(float(mesh['x2max'])))*(float(mesh['x3max'])-float(mesh['x3min'])))
    wedge=shell_volumes(snapshot['lo'],snapshot['hi'],omega)
    return dict(**eos,volume_cm3=v,wedge_volume_cm3=wedge,solid_angle_input_sr=omega,fraction_error=float(fraction_error),cie_printed_lambda=cooling.cie_printed(tc),floor_ambiguous=near,active_expected=expected,lambda_expected=expected_lambda,lambda_uncut=lam,cooling_uncut=raw,priority_lambda=ten,extra_published_lambda=extra,heat_thin=heat_thin,heat_diagnostic=heat,stored_cooling=u['cooling_rate'],stored_lambda=u['cooling_lambda'],stored_heat=u['photoheating_rate'],stored_net=u['net_heating_rate'],stored_ne=u['ne_local'],stored_mu=u['mu_local'],enabled=enabled,heated=heated,nei=nei,atten=atten)

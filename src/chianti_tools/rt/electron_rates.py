"""Source-independent low-density electron rates for M12.4.

Tables are explicitly bounded in temperature. The workstation comparison
reader consumes evaluated reference rates; it is not an independent fit
reader. The raw CHIANTI 11.0.2 reader implements the ground-level total-rate
formats only, pending full-database parity qualification. Neither uses
ChiantiPy at runtime. No advanced/density-dependent models,
three-body recombination, or fallback to missing/nearest-stage data.

Physics references: Dere (2007), A&A 466, 771; Burgess & Tully (1992),
A&A 254, 436; Fontes et al. (1999), PRA 59, 1329; Badnell (2006),
ApJS 167, 334; CHIANTI technical reports 7, 14 and total ionization rate
file documentation. ChiantiPy 0.16.1 serves as an external diagnostic
reference for the historical fit conventions and high-Z sequence choices.
"""
from __future__ import annotations
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.special import roots_laguerre, roots_legendre
from .state import IonLayout, _array, _integer

# CGS and eV conversions, CODATA/SI exact h,c,k,e where applicable.
_K=1.380649e-16
_EV=1.602176634e-12
_K_EV=_K/_EV
_CM_EV=6.62607015e-27*2.99792458e10/_EV
_RYD=13.605693122994
_ME=9.1093837139e-28
_A0=5.29177210544e-9
_EA_CONST=8.629132e-6
_SYMBOLS=('', 'h','he','li','be','b','c','n','o','f','ne','na','mg','al','si','p','s','cl','ar','k','ca','sc','ti','v','cr','mn','fe','co','ni','cu','zn')
PRIORITY_ELEMENTS=(1,2,6,7,8,10,12,14,16,26)


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

@dataclass(frozen=True)
class ElectronRateTable:
    """Temperature nodes and packed DI+EA, RR and DR arrays [cm3/s].

    All arrays have shape (nT,nstage), C belongs to the initial charge,
    RR and DR to the recombining (upper) charge. Bare C and DR and neutral
    RR/DR are physical zeros. RR must be positive for charged stages.
    Interpolate positive rates in log(T),log(rate); intervals with a zero
    endpoint use linear rate versus log(T). No extrapolation or clipping.
    The label/provenance describes the provider, not a qualification claim.
    """
    layout: IonLayout
    temperature_K: np.ndarray
    collisional_cm3_s: np.ndarray
    rr_cm3_s: np.ndarray
    dr_cm3_s: np.ndarray
    provenance: str
    total_recombination_cm3_s: np.ndarray | None = None

    def __post_init__(self):
        if not isinstance(self.layout,IonLayout) or not isinstance(self.provenance,str) or not self.provenance:
            raise ValueError('layout and nonempty provider provenance required')
        t=_array(self.temperature_K,1,'temperature_K')
        if t.size<2 or np.any(t<=0) or np.any(np.diff(t)<=0): raise ValueError('need at least two positive ordered rate temperatures')
        object.__setattr__(self,'temperature_K',t)
        for name in ('collisional_cm3_s','rr_cm3_s','dr_cm3_s'):
            a=_array(getattr(self,name),2,name)
            if a.shape!=(t.size,self.layout.nstages) or np.any(a<0): raise ValueError(f'invalid {name} table')
            object.__setattr__(self,name,a)
        c,rr,dr=self.collisional_cm3_s,self.rr_cm3_s,self.dr_cm3_s
        for lo,hi in zip(self.layout.offsets[:-1],self.layout.offsets[1:]):
            if np.any(c[:,hi-1]) or np.any(rr[:,lo]) or np.any(dr[:,lo]) or np.any(dr[:,hi-1]) or np.any(rr[:,lo+1:hi]<=0):
                raise ValueError('invalid physical boundary or missing/nonpositive RR coefficient')

        # A zero column denotes no override; positive columns are complete
        # total rates, not a fourth additive recombination process.
        if self.total_recombination_cm3_s is not None:
            total=_array(self.total_recombination_cm3_s,2,'total_recombination_cm3_s')
            if total.shape!=c.shape or np.any(total<0): raise ValueError('invalid total recombination table')
            active=np.any(total>0,axis=0)
            if np.any(total[:,active]<=0) or np.any(active[list(self.layout.offsets[:-1])]):
                raise ValueError('total recombination override must cover entire charged-stage column')
            object.__setattr__(self,'total_recombination_cm3_s',total)

    def evaluate_balance(self,temperature_K):
        """Return (C, effective total recombination), including selected TR.

        Use this method for charge balance; evaluate() retains physical RR
        and DR components for diagnostics. TR replaces, never adds to, RR+DR.
        """
        c,rr,dr=self.evaluate(temperature_K)
        r=rr+dr
        if self.total_recombination_cm3_s is not None:
            total=self.total_recombination_cm3_s
            active=np.any(total>0,axis=0)
            if np.any(active):
                t=np.asarray(temperature_K,float); nodes=self.temperature_K
                for j in np.flatnonzero(active):
                    r[:,j]=np.exp(np.interp(np.log(t),np.log(nodes),np.log(total[:,j])))
                    i=np.searchsorted(nodes,t).clip(0,len(nodes)-1)
                    exact=t==nodes[i];r[exact,j]=total[i[exact],j]
        return c,r

    def iter_balance(self, temperature_K, *, batch_size=8192):
        """Yield ``(slice, C, alpha)`` for bounded contiguous cell batches.

        The input temperatures must be a one-dimensional finite array inside
        the prepared table. Only a batch of packed coefficients is allocated
        at a time; callers should consume each batch before requesting the
        next. This does not store or concatenate the returned arrays.
        """
        batch_size=_integer(batch_size)
        if batch_size<1: raise ValueError('batch_size must be positive')
        t=np.asarray(temperature_K,dtype=float)
        if t.ndim!=1 or not np.isfinite(t).all(): raise ValueError('invalid temperature_K array')
        if np.any(t<self.temperature_K[0]) or np.any(t>self.temperature_K[-1]):
            raise ValueError('temperature outside rate table')
        for start in range(0,len(t),batch_size):
            sl=slice(start,min(start+batch_size,len(t)))
            c,r=self.evaluate_balance(t[sl])
            yield sl,c,r

    def evaluate(self,temperature_K):
        """Return (C,RR,DR) arrays at supplied temperatures; no extrapolation."""
        t=_array(temperature_K,1,'temperature_K')
        nodes=self.temperature_K
        if np.any(t<nodes[0]) or np.any(t>nodes[-1]):
            raise ValueError(f'temperature outside rate table [{nodes[0]:g},{nodes[-1]:g}] K')
        i=np.clip(np.searchsorted(nodes,t,side='right')-1,0,nodes.size-2)
        w=(np.log(t)-np.log(nodes[i]))/(np.log(nodes[i+1])-np.log(nodes[i])); w=w[:,None]
        outputs=[]
        for table in (self.collisional_cm3_s,self.rr_cm3_s,self.dr_cm3_s):
            if table.shape!=(nodes.size,self.layout.nstages): raise ValueError('rate table dimensions changed')
            a,b=table[i],table[i+1]
            both=(a>0)&(b>0)
            loga=np.log(a,where=both,out=np.zeros_like(a));logb=np.log(b,where=both,out=np.zeros_like(b))
            out=np.where(both,np.exp((1-w)*loga+w*logb),(1-w)*a+w*b)
            # Preserve exact node values, including numerical underflow zeros.
            out=np.where((t==nodes[i])[:,None],a,out)
            out=np.where((t==nodes[i+1])[:,None],b,out)
            if not np.isfinite(out).all() or np.any(out<0): raise ValueError('invalid interpolated rate')
            outputs.append(out)
        return tuple(outputs)

    @classmethod
    def from_comparison(cls,path,*,layout=None):
        """Read a complete M12.3 ChiantiPy diagnostic export, explicitly.

        Requires all requested transitions and successful evaluations; DR is
        zero only for an explicitly not-applicable bare initial ion. The
        source version and SHA256 of this export are retained in provenance.
        This is a reference-table bridge, not independent raw-fit validation.
        """
        path=Path(path); obj=json.loads(path.read_text())
        if obj['inventory']['version']!='11.0.2': raise ValueError('only CHIANTI 11.0.2 reference tables supported')
        if layout is None: layout=IonLayout(PRIORITY_ELEMENTS)
        t=np.asarray(obj['temperature_K'],float); rows={}
        for row in obj['transitions']:
            z,q=_integer(row['Z']),_integer(row['q_lower']); key=(z,q)
            if not 1<=z<=30 or not 0<=q<z or key in rows: raise ValueError(f'invalid/duplicate transition {key}')
            rows[key]=row
        c=np.zeros((len(t),layout.nstages)); rr=np.zeros_like(c); dr=np.zeros_like(c)
        for z in layout.atomic_numbers:
            for q in range(z):
                if (z,q) not in rows: raise ValueError(f'missing transition {(z,q)}')
                row=rows[z,q]; i=layout.stage_index(z,q)
                for label,array,j in [('ionization',c,i),('RR',rr,i+1),('DR',dr,i+1)]:
                    val=row[label]
                    if label=='DR' and q+1==z:
                        if val['status']!='not_applicable_bare_ion' or val['rate_cm3_s'] is not None: raise ValueError('invalid bare-ion DR record')
                        continue
                    if val['status']!='evaluated_diagnostic' or not val['files'] or val['rate_cm3_s'] is None:
                        raise ValueError(f'{label} missing/failed for {(z,q)}')
                    # Require named files to be represented in source inventory.
                    if any(f not in obj['inventory']['files'] for f in val['files']): raise ValueError('reference source file absent from inventory')
                    v=np.asarray(val['rate_cm3_s'],float)
                    if v.shape!=t.shape or not np.isfinite(v).all() or np.any(v<0) or not np.any(v>0): raise ValueError(f'invalid {label} for {(z,q)}')
                    array[:,j]=v
        return cls(layout,t,c,rr,dr,f'CHIANTI 11.0.2 ChiantiPy {obj.get("chiantipy_version")} diagnostic export; sha256={_sha(path)}')


def _records(path):
    """Numeric lines before a CHIANTI -1 terminator, strict file availability."""
    out=[]
    for line in Path(path).read_text().splitlines():
        s=line.strip()
        if s=='-1': break
        if s.startswith('%'): break
        if not s: continue
        out.append(line.rstrip())
    if not out: raise ValueError(f'empty rate file {path}')
    return out


def _numbers(line,widths=None):
    """Read a documented fixed-width record, with whitespace variant fallback."""
    def number(x): return float(x.replace('D','E').replace('d','e'))
    if widths is not None:
        try:
            pos=0; vals=[]
            for w in widths:
                vals.append(number(line[pos:pos+w].strip()));pos+=w
            if not line[pos:].strip() and np.isfinite(vals).all(): return np.asarray(vals,float)
        except ValueError: pass
    vals=np.array([number(x) for x in line.split()],float)
    if widths is not None and len(vals)!=len(widths): raise ValueError('unexpected rate record width/count')
    if not np.isfinite(vals).all(): raise ValueError('nonfinite rate parameter')
    return vals


def _identity(v,z,q):
    if len(v)<2 or v[0]!=z or v[1]!=q+1: raise ValueError(f'wrong CHIANTI ion record: expected Z={z}, stage={q+1}')


def _rr(path,z,q,t):
    lines=_records(path);kind=int(lines[0].strip())
    widths={1:[5]*3+[12,10,12,12],2:[5]*3+[12,10,11,11,10,12],3:[5]*2+[12,12]}
    if kind not in widths or len(lines)!=2: raise ValueError(f'unsupported RR format {path}')
    v=_numbers(lines[1],widths[kind]);_identity(v,z,q)
    if kind==3:
        A,b=v[2:];result=A*np.exp(-b*np.log(t/1e4))
    else:
        A,b,t0,t1=v[3:7]
        if min(A,t0,t1)<=0: raise ValueError(f'invalid RR fit {path}')
        if kind==2: b=b+v[7]*np.exp(-v[8]/t)
        x=np.sqrt(t/t0);y=np.sqrt(t/t1)
        result=np.exp(np.log(A)-np.log(x)-(1-b)*np.log1p(x)-(1+b)*np.log1p(y))
    if not np.isfinite(result).all() or np.any(result<=0): raise ValueError(f'nonpositive/nonfinite RR {path}')
    return result


def _dr(path,z,q,t):
    lines=_records(path);kind=int(lines[0].strip())
    if kind==1 and len(lines)==3:
        # Tabulated energies in K and coefficients in cm^3/s K^1.5.
        try:
            n=(len(lines[1])-10)//12
            e=_numbers(lines[1],[5,5]+[12]*n); c=_numbers(lines[2],[5,5]+[12]*n)
        except ValueError:
            e=_numbers(lines[1]);c=_numbers(lines[2])
        _identity(e,z,q);_identity(c,z,q)
        if e.shape!=c.shape or e.size<3 or np.any(e[2:]<0): raise ValueError(f'invalid DR rows {path}')
        energies,coefficients=e[2:],c[2:]
        if np.any((energies==0)&(coefficients!=0)): raise ValueError('ambiguous zero-energy DR coefficient')
        result=np.exp(-energies[None,:]/t[:,None])@coefficients/t**1.5
    elif kind==2 and len(lines)==2:
        v=_numbers(lines[1],[5,5]+[12]*4);_identity(v,z,q);A,B,t0,t1=v[2:]
        result=A*np.exp(-t0/t)*(1+B*np.exp(-t1/t))/t**1.5
    else: raise ValueError(f'unsupported DR format {path}')
    if not np.isfinite(result).all() or np.any(result<0): raise ValueError(f'negative/nonfinite DR {path}')
    return result


def _tr(path,t):
    """CHIANTI tabulated total RR+DR, log-log interpolation, no extrapolation."""
    lines=_records(path);n=int(lines[0].strip())
    if n<2 or len(lines)!=n+1: raise ValueError(f'invalid TR row count {path}')
    v=np.asarray([_numbers(line) for line in lines[1:]])
    if v.shape!=(n,2) or np.any(v<=0) or np.any(np.diff(v[:,0])<=0):
        raise ValueError(f'invalid TR table {path}')
    if np.any(t<v[0,0]) or np.any(t>v[-1,0]):
        raise ValueError(f'TR temperature outside [{v[0,0]:g},{v[-1,0]:g}] K: {path}')
    out=np.exp(np.interp(np.log(t),np.log(v[:,0]),np.log(v[:,1])))
    i=np.searchsorted(v[:,0],t).clip(0,n-1);exact=t==v[i,0];out[exact]=v[i[exact],1]
    return out,(float(v[0,0]),float(v[-1,0]))


class _NonnegativeDISpline:
    """Preserve cubic intervals unless an interior minimum is negative.

    Replace only offending intervals by shape-preserving Hermite interpolation.
    A constant scaled tail outside the last knot is an explicit model choice.
    Values are continuous at knots; derivatives need not match across repairs.
    """
    def __init__(self,x,y):
        if x[0]>0: x=np.r_[0.,x];y=np.r_[0.,y]
        self.x=x;self.cubic=CubicSpline(x,y,extrapolate=False)
        self.pchip=PchipInterpolator(x,y,extrapolate=False)
        extrema=self.cubic.derivative().roots(extrapolate=False)
        extrema=extrema[np.isfinite(extrema)&(extrema>x[0])&(extrema<x[-1])]
        negative=extrema[self.cubic(extrema)<0]
        self.repaired_intervals=np.unique(np.searchsorted(x,negative,side='right')-1)
    def __call__(self,x):
        v=np.clip(x,self.x[0],self.x[-1]);i=np.clip(np.searchsorted(self.x,v,side='right')-1,0,len(self.x)-2)
        return np.maximum(np.where(np.isin(i,self.repaired_intervals),self.pchip(v),self.cubic(v)),0.)


def _di_parameters(path,z,q,*,fit_policy="full",diagnostics=None,interpolation="cubic"):
    if interpolation not in ("cubic","pchip","local_pchip"): raise ValueError("invalid DI interpolation")
    lines=_records(path);h=_numbers(lines[0]);_identity(h,z,q)
    if len(h)!=5 or np.any(h!=h.astype(int)): raise ValueError(f'invalid DI header {path}')
    ns,nfac,nea=map(int,h[2:]); expected=1+2*nfac+bool(nea)
    if ns<4 or nfac<1 or nea<0 or len(lines)!=expected: raise ValueError(f'invalid DI row count {path}')
    fits=[]
    for j in range(nfac):
        # Fixed-width CHIANTI records may include additional knots beyond
        # the historical header count (Fe XI in 11.0.2). Parse all data.
        def knot_record(line):
            # Prefer full fixed-width fields, with whitespace fallback.
            nfields=(len(line)+9)//10
            return _numbers(line,[10]*nfields) if len(line)%10==0 else _numbers(line)
        x=knot_record(lines[1+2*j]);y=knot_record(lines[2+2*j])
        if len(x)!=len(y) or len(x)<ns+1: raise ValueError(f"invalid DI knots {path}")
        if len(x)!=ns+1:
            if diagnostics is not None:
                diagnostics.append(dict(Z=z,q=q,process="DI",shell=j,
                    header_knots=ns,record_knots=len(x)-1,used_knots=ns if fit_policy=="chiantipy" else len(x)-1))
            if fit_policy=="chiantipy": x=x[:ns+1];y=y[:ns+1]
        scale,threshold=x[0],y[0]
        if scale<=1 or threshold<=0 or np.any(np.diff(x[1:])<=0) or np.any(x[1:]<0) or np.any(x[1:]>1) or np.any(y[1:]<0): raise ValueError(f'invalid DI spline {path}')
        if interpolation=="pchip":
            # Enforce threshold zero if the record starts above scaled x=0.
            xx,yy=x[1:],y[1:]
            if xx[0]>0: xx=np.r_[0.,xx]; yy=np.r_[0.,yy]
            spline=PchipInterpolator(xx,yy,extrapolate=False)
        elif interpolation=="local_pchip":
            spline=_NonnegativeDISpline(x[1:],y[1:])
            if diagnostics is not None and len(spline.repaired_intervals):
                diagnostics.append(dict(Z=z,q=q,process="DI_nonnegative_repair",shell=j,
                    intervals=[[float(spline.x[k]),float(spline.x[k+1])] for k in spline.repaired_intervals]))
        else: spline=CubicSpline(x[1:],y[1:],extrapolate=True)
        fits.append((scale,threshold,spline))
    ea=_numbers(lines[-1]) if nea else np.empty(0)
    if np.any(ea<0) or (nea and not ea.size): raise ValueError('invalid EA factors')
    return fits,ea


def _di_cross(energy,fits,*,negative="clip", diagnostics=None, extrapolation=None):
    if negative not in ("clip", "signed_reference", "error"):
        raise ValueError("unknown DI negative policy")
    sigma=np.zeros_like(energy)
    for scale,th,spline in fits:
        mask=energy>th; u=energy[mask]/th
        # Dere (2007) BTI scaling, scaled sigma in 1e-14 cm^2 eV^2.
        x=1-np.log(scale)/np.log(u-1+scale)
        outside=(x<spline.x[0])|(x>spline.x[-1])
        if extrapolation is not None and np.any(outside):
            extrapolation.append(dict(threshold_eV=float(th),count=int(outside.sum()),
                knot_min=float(spline.x[0]),knot_max=float(spline.x[-1]),
                evaluated_min=float(x.min()),evaluated_max=float(x.max())))
        # PCHIP is bounded on the supplied domain. Beyond the final knot
        # hold the scaled cross section constant (explicit candidate tail).
        # The unscaled cross section then falls as log(E)/E.
        y=spline(np.clip(x,spline.x[0],spline.x[-1])) if isinstance(spline,PchipInterpolator) else spline(x)
        if not np.isfinite(y).all(): raise ValueError("nonfinite DI spline")
        # ChiantiPy's reference spline is signed; physical cross sections
        # are nonnegative. Track the correction rather than hiding it.
        if np.any(y < 0):
            if diagnostics is not None:
                diagnostics.append(dict(threshold_eV=float(th), count=int(np.count_nonzero(y<0)),
                    min_scaled=float(y.min()), max_knot_scaled=float(np.max(np.abs(spline(spline.x)))),
                    min_energy_eV=float(energy[mask][y<0].min()),
                    max_energy_eV=float(energy[mask][y<0].max())))
            if negative == "error": raise ValueError("negative DI spline cross section")
        used = y if negative == "signed_reference" else np.maximum(y,0.)
        sigma[mask]+=1e-14*used*(1+np.log(u))/(u*th**2)
    return sigma


def _sequence_cross(z,n,energy,ip):
    # Fontes et al. (1999) Eq. 2.12, sequence approximations used in
    # the conventional CHIANTI/ChiantiPy ground-state ionization model.
    u=energy/ip; inv=1/u; v=1-inv
    B,C,D,E=(3.70590,-0.28394,1.95270,0.20594) if z>=16 else (3.82652,-0.80414,2.32431,0.14424)
    if z>20: E+=((z-20)/50.5)**1.11
    y=(1.13*np.log(u)+B*v*v+E*u*v**4+(C*inv+D*inv*inv)*v)*inv
    factor=(140+(z/20)**3.2)/141 if z>=20 else 1.
    return np.where(u>1,np.maximum(y,0.),0.)*n*np.pi*_A0**2*factor/((ip/_RYD)**2)



def _split_di_rate(t, ip, fits, *, z, n, sequence, order, negative, extrapolation=None, tail_xmax=80.):
    """Threshold- and spline-knot-resolved nonrelativistic quadrature.

    Integrate each shell from its own threshold in excess energy x=(E-I)/kT.
    Split at transformed spline knots and thermal breakpoints; omit x>80.
    """
    nodes, weights = roots_legendre(order)
    result = np.zeros_like(t)
    thermal = np.array([0., 1e-4, 1e-3, .01, .1, .5, 1., 2., 4., 8., 16., 32., 48., 64.])
    thermal = np.r_[thermal[thermal<tail_xmax],tail_xmax]
    channels = [(None, ip, None)] if sequence else fits
    for scale, threshold, spline in channels:
        if sequence:
            energy_breaks = threshold * np.array([1.01, 1.1, 2., 10., 100.])
        else:
            knots = spline.x[spline.x < 1.]
            with np.errstate(over='ignore'):
                energy_breaks = threshold * (1. + np.exp(np.log(scale)/(1.-knots)) - scale)
        # Bound temporary storage by temperature blocks. Sorting a rectangular
        # edge array introduces only zero-width intervals at clipped edges.
        for start in range(0,len(t),128):
            stop=min(start+128,len(t)); kt=t[start:stop]*_K_EV
            ratio=threshold/kt
            extra=(energy_breaks[None,:]-threshold)/kt[:,None]
            edges=np.sort(np.concatenate((np.broadcast_to(thermal,(len(kt),len(thermal))),
                                          np.clip(extra,0,tail_xmax)),axis=1),axis=1)
            half=.5*np.diff(edges,axis=1)
            x=.5*(edges[:,1:]+edges[:,:-1])[:,:,None]+half[:,:,None]*nodes
            E=threshold+kt[:,None,None]*x
            sigma=(_sequence_cross(z,n,E,ip) if sequence else
                   _di_cross(E,[(scale,threshold,spline)],negative=negative))
            integral=np.sum(half[:,:,None]*weights*(x+ratio[:,None,None])*sigma*np.exp(-x),axis=(1,2))
            result[start:stop]+=np.sqrt(8*_K*t[start:stop]/(np.pi*_ME))*np.exp(-ratio)*integral
    return result

def _ea_rate(path,weights,t,*,fit_policy="full",diagnostics=None):
    lines=_records(path);out=np.zeros_like(t)
    if len(weights)==1: weights=np.repeat(weights,len(lines))
    if len(weights)!=len(lines): raise ValueError('EA branch factors do not match transition count')
    for line,branch in zip(lines,weights):
        # CHIANTI easplups: 6-character prefix, 3i3, then 8 or 12 e10 fields.
        try:
            body=line[6:]; nf=(len(body)-9)//10
            if nf not in (8,12): raise ValueError('invalid EA width')
            v=_numbers(body,[3]*3+[10]*nf)
        except ValueError:
            v=_numbers(line[6:])
        if len(v) not in (11,15): raise ValueError(f'unsupported EA record {path}')
        kind=int(v[2]);de=v[4]*_RYD;scale=v[5];y=v[6:]
        if len(y)==9:
            if diagnostics is not None:
                diagnostics.append(dict(process="EA",file=Path(path).name,
                    transition=[int(v[0]),int(v[1])],record_knots=9,used_knots=5 if fit_policy=="chiantipy" else 9))
            if fit_policy=="chiantipy": y=y[:5]
        if v[2]!=kind or kind not in range(1,6) or de<=0 or scale<=0 or (kind in (1,4) and scale<=1): raise ValueError('invalid EA fit')
        u=_K_EV*t/de
        x=1-np.log(scale)/np.log(u+scale) if kind in (1,4) else u/(u+scale)
        ups=CubicSpline(np.linspace(0,1,len(y)),y)(x)
        if kind==1: ups*=np.log(u+np.e)
        elif kind==3: ups/=u+1
        elif kind==4: ups*=np.log(u+scale)
        elif kind==5: ups/=u
        # Conventional CHIANTI scaled EA model sets negative interpolated
        # effective collision strengths to zero, not missing data to zero.
        out+=branch*_EA_CONST*np.maximum(ups,0.)*np.exp(-1/u)/np.sqrt(t)
    if not np.isfinite(out).all(): raise ValueError(f'nonfinite EA rates {path}')
    return out


class ChiantiElectronRates:
    """Provisional independent CHIANTI 11.0.2 ground-state rate provider.

    Requires an external complete database. DI uses Maxwellian Gauss-Laguerre
    integration of scaled cross sections (20 points by default for comparison
    to ChiantiPy); EA uses effective collision-strength splines. RR types 1–3
    and DR types 1–2 are implemented. Special hydrogenic/helium-like sequences
    follow the Fontes prescription. Unknown or missing fits raise. This is
    not the advanced density-dependent CHIANTI model and does not apply
    suppression, metastables or CT. Optional TR replacement is explicit. Full raw-data verification is
    required before production use.
    """
    def __init__(self,root):
        self.root=Path(root).resolve(strict=True)
        if (self.root/'VERSION').read_text().strip()!='11.0.2': raise ValueError('raw rate provider restricted to CHIANTI 11.0.2')
        ipfile=self.root/'ip/chianti.ip';self._ip={};self.di_diagnostics=[];self.fit_diagnostics=[];self.extrapolation_diagnostics=[];self._source={'ip/chianti.ip':_sha(ipfile)}
        for line in _records(ipfile):
            v=_numbers(line)
            if len(v)<3: raise ValueError('invalid ionization potential row')
            z,stage=map(int,v[:2]);q=stage-1
            if (z,q) in self._ip or v[0]!=z or v[1]!=stage or not 0<=q<z or v[2]<=0: raise ValueError('invalid/duplicate ionization potential')
            self._ip[z,q]=v[2]*_CM_EV

    @property
    def source_sha256(self): return dict(self._source)

    def _file(self,z,q,ext):
        s=_SYMBOLS[z];name=f'{s}_{q+1}';p=self.root/s/name/f'{name}.{ext}'
        if not p.is_file(): raise FileNotFoundError(p)
        self._source[p.relative_to(self.root).as_posix()]=_sha(p)
        return p

    def prepare_table(self,layout,temperature_K,*,ngl=20,di_negative="clip",fit_policy="full",di_interpolation="cubic",recombination="rr_dr",quadrature="laguerre",temperature_scope="diagnostic"):
        """Evaluate source-independent rates on explicit temperature nodes.

        Use a dense enough grid and independently qualify interpolation and
        high-temperature behavior for the intended simulation. No extrapolation
        from the generated table is permitted. ``di_negative="clip"`` clips
        negative spline evaluations and records their locations.
        ``"signed_reference"`` is only a reference-diagnostic convention;
        ``"error"`` preserves the strict failure policy. None certifies the
        raw provider before full-database parity is established.
        ``fit_policy="full"`` uses all supplied knots; ``"chiantipy"``
        reproduces the reference header-count and five-knot EA conventions.
        ``di_interpolation="pchip"`` uses shape-preserving DI splines and a
        constant scaled high-energy tail. ``local_pchip`` repairs only cubic
        intervals with negative minima, and uses the same bounded tail.
        ``recombination="prefer_total"``
        replaces RR+DR where a TR file exists, within its tabulated range.
        ``temperature_scope="nonrelativistic"`` restricts the requested grid to
        100–1e8 K (an explicit investigation window, not a fit-validity proof).
        The backwards-compatible ``"diagnostic"`` scope does not impose this
        additional bound. TR always rejects out-of-table temperatures.
        ``quadrature="split"`` requires a bounded nonnegative DI interpolation
        and strict error policy; it uses finite-interval Gauss-Legendre at each
        shell threshold and scaled spline knot, with an excess-energy cutoff
        of 80 kT. ``ngl`` specifies order per interval. Legacy Laguerre is
        unchanged. Default cubic DI extrapolation in scaled energy is as in the reference,
        and is explicitly recorded. It is not a validated high-energy model.
        """
        if not isinstance(layout,IonLayout) or max(layout.atomic_numbers)>30: raise ValueError('require layout of H..Zn')
        t=_array(temperature_K,1,'temperature_K'); ngl=_integer(ngl)
        if len(t)<2 or np.any(t<=0) or np.any(np.diff(t)<=0) or not 8<=ngl<=128: raise ValueError('invalid temperature/quadrature grid')
        if temperature_scope not in ("diagnostic", "nonrelativistic"):
            raise ValueError("invalid temperature scope")
        if temperature_scope=="nonrelativistic" and (t[0]<100. or t[-1]>1e8):
            raise ValueError("nonrelativistic investigation window is 100–1e8 K; outside requires explicit diagnostic scope")
        if quadrature=="split" and (di_interpolation not in ("local_pchip","pchip") or di_negative!="error"):
            raise ValueError("split quadrature requires bounded nonnegative DI interpolation and strict error policy")
        if quadrature not in ("laguerre", "split"): raise ValueError("invalid DI quadrature")
        if di_negative not in ("clip", "error", "signed_reference"): raise ValueError("invalid DI policy")
        if fit_policy not in ("full","chiantipy"): raise ValueError("invalid fit policy")
        if di_interpolation not in ('cubic','pchip','local_pchip'): raise ValueError('invalid DI interpolation')
        if recombination not in ('rr_dr','prefer_total'): raise ValueError('invalid recombination policy')
        if di_interpolation!='cubic' and di_negative=='signed_reference': raise ValueError('signed reference requires cubic interpolation')
        self.di_diagnostics=[];self.fit_diagnostics=[];self.extrapolation_diagnostics=[];self.total_recombination_diagnostics=[]
        ip_hash=_sha(self.root/'ip/chianti.ip')
        if ip_hash!=self._source['ip/chianti.ip']: raise ValueError('ionization potential file changed; recreate provider')
        self._source={'ip/chianti.ip':ip_hash}
        x,w=roots_laguerre(ngl);tev=t*_K_EV
        c=np.zeros((len(t),layout.nstages));rr=np.zeros_like(c);dr=np.zeros_like(c)
        total=np.zeros_like(c) if recombination=="prefer_total" else None
        for z in layout.atomic_numbers:
            for q in range(z):
                i=layout.stage_index(z,q)
                if (z,q) not in self._ip: raise ValueError(f'missing ionization potential for {(z,q)}')
                ip=self._ip[z,q]; n=z-q; E=ip+tev[:,None]*x
                # Read exact DI record even for analytic sequence choices,
                # so missing atomic-data coverage cannot be silently hidden.
                fits,ea=_di_parameters(self._file(z,q,'diparams'),z,q,fit_policy=fit_policy,diagnostics=self.fit_diagnostics,interpolation=di_interpolation)
                sequence=(n==1 and z>=6) or (n==2 and z>=10)
                diagnostic=[]; extrapolation=[]
                # <sigma v> = sqrt(8 kT/pi m_e) exp(-I/kT) * int
                # (x+I/kT) sigma(I+x*kT) exp(-x) dx.
                ratio=ip/tev
                prefactor=np.sqrt(8*_K*t/(np.pi*_ME))*np.exp(-ratio)
                weight=w*(x+ratio[:,None])
                try:
                    if quadrature=="split":
                        c[:,i]=_split_di_rate(t,ip,fits,z=z,n=n,sequence=sequence,order=ngl,
                                             negative=di_negative,extrapolation=extrapolation)
                    else:
                        sigma=_sequence_cross(z,n,E,ip) if sequence else _di_cross(E,fits,negative=di_negative,diagnostics=diagnostic,extrapolation=extrapolation)
                        c[:,i]=prefactor*np.sum(weight*sigma,axis=1)
                except ValueError as exc:
                    raise ValueError(f"DI Z={z} q={q}: {exc}") from exc
                if extrapolation: self.extrapolation_diagnostics.append(dict(Z=z,q=q,shells=extrapolation))
                if diagnostic:
                    clipped=prefactor*np.sum(weight*_di_cross(E,fits,negative="clip"),axis=1)
                    signed=prefactor*np.sum(weight*_di_cross(E,fits,negative="signed_reference"),axis=1)
                    delta=np.abs(clipped-signed)
                    significant=clipped>1e-80
                    self.di_diagnostics.append(dict(Z=z,q=q,shells=diagnostic,
                        max_absolute_DI_change_cm3_s=float(delta.max()),
                        max_relative_DI_change_vs_clipped=float(np.max(np.divide(delta,clipped,out=np.zeros_like(delta),where=significant))),
                        signed_negative_temperature_count=int(np.count_nonzero(signed<0))))
                if ea.size and not sequence: c[:,i]+=_ea_rate(self._file(z,q,'easplups'),ea,t,fit_policy=fit_policy,diagnostics=self.fit_diagnostics)
                rr[:,i+1]=_rr(self._file(z,q+1,'rrparams'),z,q+1,t)
                if q+1<z: dr[:,i+1]=_dr(self._file(z,q+1,'drparams'),z,q+1,t)
                if total is not None:
                    name=f'{_SYMBOLS[z]}_{q+2}'
                    if (self.root/_SYMBOLS[z]/name/f'{name}.trparams').is_file():
                        path=self._file(z,q+1,'trparams')
                        total[:,i+1],bounds=_tr(path,t)
                        ratio=total[:,i+1]/(rr[:,i+1]+dr[:,i+1])
                        self.total_recombination_diagnostics.append(dict(Z=z,q=q+1,file=path.relative_to(self.root).as_posix(),temperature_range_K=bounds,min_ratio=float(ratio.min()),max_ratio=float(ratio.max())))
        provenance='CHIANTI 11.0.2 ground-state raw-fit candidate; DI policy='+di_negative+'; fit policy='+fit_policy+'; DI interpolation='+di_interpolation+'; recombination='+recombination+'; temperature scope='+temperature_scope+'; quadrature='+quadrature+'; ngl='+str(ngl)+'; source_manifest_sha256='+hashlib.sha256(json.dumps(self._source,sort_keys=True).encode()).hexdigest()
        return ElectronRateTable(layout,t,c,rr,dr,provenance,total)

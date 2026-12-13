"""External MAPPINGS CHXDAT v5.2.0 fits, with explicit validity policy."""
from pathlib import Path
import hashlib
import numpy as np
from .state import _array

class ChargeExchangeFits:
    """Read user-supplied CHXDAT; charge is stage minus one. No extrapolation."""
    def __init__(self,path):
        raw=Path(path).read_bytes();self.sha256=hashlib.sha256(raw).hexdigest()
        lines=[s.strip() for s in raw.decode().splitlines() if s.strip() and not s.lstrip().startswith('%')]
        if len(lines)<2 or lines[0]!='Charge Transfer Data v5.2.0' or lines[1]!='4': raise ValueError('unsupported CHXDAT format')
        i=2;self.rows={};counts=[];titles=[]
        for sec in range(4):
            if i+1>=len(lines):raise ValueError('truncated CHXDAT section')
            titles.append(lines[i]);n=int(lines[i+1]);i+=2
            if n<0 or i+n>len(lines):raise ValueError('invalid CHXDAT section count')
            counts.append(n)
            for line in lines[i:i+n]:
                v=list(map(float,line.split()))
                if len(v)!=12: raise ValueError("invalid CHXDAT row width")
                if not np.isfinite(v).all():raise ValueError('nonfinite CHXDAT row')
                p,z,stage=map(int,v[:3]);q=stage-1
                if tuple(v[:3])!=(p,z,stage):raise ValueError('nonintegral CHXDAT ion identifier')
                if p!=(sec%2)+1: raise ValueError('wrong collision partner')
                key=(z,q,p,0) if sec<2 else (p,1,z,q)
                zr,qr,zi,qi=key
                if zr==zi or not 0<qr<=zr or not 0<=qi<zi or not np.isfinite(v).all() or v[5]>=v[6]: raise ValueError('invalid charge exchange record')
                self.rows.setdefault(key,[]).append((sec,*v[5:]))
            i+=n
        # MAPPINGS appends a disabled-reaction appendix. The supplied file
        # has only its four section headings; never parse those as active.
        if lines[i:] not in ([],titles):raise ValueError('unexpected trailing CHXDAT records')
        self.section_counts=tuple(counts)
        for key,rows in self.rows.items():
            rows.sort(key=lambda r:r[1]);
            if any(a[2]>b[1] for a,b in zip(rows,rows[1:])): raise ValueError(f'overlapping fits {key}')

    def evaluate(self,layout,temperature_K,*,outside='raise',invalid='raise',return_diagnostics=False):
        """Return reaction keys, rate coefficients and validity mask.

        outside='zero' explicitly disables reactions outside fitted ranges;
        this is not a physical assertion that their rates vanish there.
        invalid='zero' separately disables negative/nonfinite fits within
        their stated range (valid=False). The default raises. Optional
        diagnostics distinguish out-of-range from invalid-fit entries.
        """
        if outside not in ('raise','zero') or invalid not in ('raise','zero'): raise ValueError('invalid validity policy')
        t=_array(temperature_K,1,'temperature_K')
        if np.any(t<=0): raise ValueError('positive temperature required')
        keys=tuple(sorted(k for k in self.rows if k[0] in layout.atomic_numbers and k[2] in layout.atomic_numbers))
        values=np.zeros((len(t),len(keys)));valid=np.zeros_like(values,dtype=bool);within=np.zeros_like(valid);bad=np.zeros_like(valid);lt=np.log10(t)
        for j,key in enumerate(keys):
            rows=self.rows[key]
            for i,(sec,lo,hi,a,b,c,d,e) in enumerate(rows):
                m=(lt>=lo)&((lt<=hi) if i==len(rows)-1 or rows[i+1][1]>hi else (lt<hi));x=t[m]/1e4
                with np.errstate(over='ignore',invalid='ignore',under='ignore'):
                    k=1e-9*a*x**b
                    if sec==3: k*=np.exp(-c*x)
                    elif c!=0: k*=1+c*np.exp(d*x)
                    if sec>=2:k*=np.exp(-max(e,0)/x)
                good=np.isfinite(k)&(k>=0)
                if invalid=='raise' and not good.all():
                    raise ValueError(f'invalid evaluated CX rate {key} at T={t[m][~good][0]:.9g} K; explicitly select invalid="zero" to disable unsupported fits')
                values[m,j]=np.where(good,k,0.);valid[m,j]=good;within[m,j]=True;bad[m,j]=~good
        if outside=='raise' and not within.all():raise ValueError('CX outside fit range; explicitly select outside="zero" to disable unsupported reactions')
        if return_diagnostics:
            return keys,values,valid,{'within_fit_range':within,'invalid_fit':bad,'source_sha256':self.sha256}
        return keys,values,valid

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
        if lines[0]!='Charge Transfer Data v5.2.0' or lines[1]!='4': raise ValueError('unsupported CHXDAT format')
        i=2;self.rows={}
        for sec in range(4):
            n=int(lines[i+1]);i+=2
            for line in lines[i:i+n]:
                v=list(map(float,line.split()))
                if len(v)!=12: raise ValueError("invalid CHXDAT row width")
                p,z,stage=map(int,v[:3]);q=stage-1
                if p!=(sec%2)+1: raise ValueError('wrong collision partner')
                key=(z,q,p,0) if sec<2 else (p,1,z,q)
                zr,qr,zi,qi=key
                if zr==zi or not 0<qr<=zr or not 0<=qi<zi or not np.isfinite(v).all() or v[5]>=v[6]: raise ValueError('invalid charge exchange record')
                self.rows.setdefault(key,[]).append((sec,*v[5:]))
            i+=n
        for key,rows in self.rows.items():
            rows.sort(key=lambda r:r[1]);
            if any(a[2]>b[1] for a,b in zip(rows,rows[1:])): raise ValueError(f'overlapping fits {key}')

    def evaluate(self,layout,temperature_K,*,outside='raise'):
        """Return reaction keys, rate coefficients and validity mask.

        outside='zero' explicitly disables reactions outside fitted ranges;
        this is not a physical assertion that their rates vanish there.
        """
        if outside not in ('raise','zero'): raise ValueError('invalid validity policy')
        t=_array(temperature_K,1,'temperature_K')
        if np.any(t<=0): raise ValueError('positive temperature required')
        keys=tuple(sorted(k for k in self.rows if k[0] in layout.atomic_numbers and k[2] in layout.atomic_numbers))
        values=np.zeros((len(t),len(keys)));valid=np.zeros_like(values,dtype=bool);lt=np.log10(t)
        for j,key in enumerate(keys):
            rows=self.rows[key]
            for i,(sec,lo,hi,a,b,c,d,e) in enumerate(rows):
                m=(lt>=lo)&((lt<=hi) if i==len(rows)-1 or rows[i+1][1]>hi else (lt<hi));x=t[m]/1e4
                k=1e-9*a*x**b
                if sec==3: k*=np.exp(-c*x)
                else: k*=1+c*np.exp(d*x)
                if sec>=2:k*=np.exp(-max(e,0)/x)
                if np.any(~np.isfinite(k)) or np.any(k<0):raise ValueError(f'invalid evaluated CX rate {key}')
                values[m,j]=k;valid[m,j]=True
        if outside=='raise' and not valid.all():raise ValueError('CX outside fit range; explicitly select outside="zero" to disable unsupported reactions')
        return keys,values,valid

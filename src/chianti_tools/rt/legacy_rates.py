"""Independent legacy electron-rate adapter, without changing frozen CIE.

Historical DR absence is an explicit approximation, not evidence of physical
zero. RR gaps are errors unless a named supplemental table is supplied.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
from .. import cie
from .state import IonLayout, _array
from .electron_rates import ElectronRateTable

class LegacyElectronRates:
    """Voronov, Badnell RR, historical HDR/LDR; source-independent preparation."""
    def __init__(self, atomic_path=None):
        self.data=cie.read_atomic_fit_data(atomic_path)
        self.source_sha256={str(p.relative_to(self.data.path)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [cie._find_atomic_file(self.data.path,c) for c in [('col/cfit.dat','cfit.dat'),('rec/table1.dat','table1.dat'),('die/hdr.dat','hdr.dat'),('die/ldr.dat','ldr.dat')]]}

    def coverage(self, layout):
        """Return missing exact fits in (Z, initial ionic charge) order."""
        d=self.data
        return {'ionization':[(z,q) for z in layout.atomic_numbers for q in range(z) if (z,z-q) not in d.col],
                'RR':[(z,q) for z in layout.atomic_numbers for q in range(1,z+1) if (z,z-q) not in d.rr],
                'DR':[(z,q) for z in layout.atomic_numbers for q in range(1,z) if (z,z-q+1) not in d.hdr and (z,z-q+1) not in d.ldr]}

    def prepare_table(self,layout,temperature_K,*,rr_supplement=None,missing_dr='error'):
        """Prepare tables; optional RR-only supplement with explicit provenance.

        missing_dr='historical_zero' reproduces the historical omission of
        absent DR fits. No validity extension or missing RR inference is made.
        """
        if not isinstance(layout,IonLayout): raise ValueError('IonLayout required')
        if missing_dr not in ('error','historical_zero'): raise ValueError('invalid missing DR policy')
        t=_array(temperature_K,1,'temperature_K')
        if len(t)<2 or np.any(t<=0) or np.any(np.diff(t)<=0): raise ValueError('invalid temperature grid')
        gaps=self.coverage(layout)
        if gaps['ionization']: raise ValueError(f"missing legacy ionization {gaps['ionization']}")
        if gaps['RR'] and rr_supplement is None: raise ValueError(f"missing legacy RR {gaps['RR']}")
        if gaps['DR'] and missing_dr=='error': raise ValueError(f"missing legacy DR {gaps['DR']}")
        sup=None
        if rr_supplement is not None:
            if not isinstance(rr_supplement,ElectronRateTable): raise ValueError('ElectronRateTable supplement required')
            sup=rr_supplement.evaluate(t)[1]
        c=np.zeros((len(t),layout.nstages));r=np.zeros_like(c);dr=np.zeros_like(c);d=self.data
        for z in layout.atomic_numbers:
            for q in range(z):
                i=layout.stage_index(z,q);n=z-q
                c[:,i]=[cie._col_rate(x,d.col[z,n]) for x in t]
                if (z,n-1) in d.rr: r[:,i+1]=[cie._rr_rate(x,d.rr[z,n-1]) for x in t]
                else: r[:,i+1]=sup[:,rr_supplement.layout.stage_index(z,q+1)]
                if q+1<z: dr[:,i+1]=[cie._hdr_rate(x,d.hdr.get((z,n)))+cie._ldr_rate(x,d.ldr.get((z,n))) for x in t]
        provenance={'provider':'legacy','source_sha256':self.source_sha256,'missing_DR_policy':missing_dr,'missing_DR':gaps['DR'],'supplemented_RR':gaps['RR'],'RR_supplement':None if rr_supplement is None else rr_supplement.provenance}
        return ElectronRateTable(layout,t,c,r,dr,json.dumps(provenance,sort_keys=True))

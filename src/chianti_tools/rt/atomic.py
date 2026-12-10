"""M12.1 coverage audit using the existing, unchanged PIE data readers.

Record presence is not a guarantee of physical validity or a complete
reaction network. Missing fits are never substituted or counted as zero.
"""
from __future__ import annotations
import hashlib
import math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from .state import _integer

_FILES = {
    'collisional': ('col/cfit.dat', 'cfit.dat', 'col/cfit.txt', 'cfit.txt'),
    'rr': ('rec/table1.dat', 'rec/table1.txt', 'table1.dat', 'table1.txt'),
    'dr_high': ('die/hdr.dat', 'die/hdr.txt', 'hdr.dat', 'hdr.txt'),
    'dr_low': ('die/ldr.dat', 'die/ldr.txt', 'ldr.dat', 'ldr.txt'),
    'photo_total': ('photo/verner96/photo.dat', 'photo/verner96/photo.txt', 'verner96/photo.dat', 'verner96/photo.txt', 'photo/photo.dat', 'photo.dat', 'heating/verner96/photo.dat'),
    'photo_subshell': ('photo/verner95/table1.dat', 'photo/verner95/table1.txt', 'verner95/table1.dat', 'verner95/table1.txt', 'photo/table1.dat', 'table1.dat', 'heating/verner95/table1.dat'),
}


def _digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def audit_atomic_coverage(atomic_root, *, elements=(1,2,6,7,8,10,12,14,16,26),
                          temperatures_K=(1e4,1e5,1e6,1e7), chianti_root=None):
    """Inventory exact fits for adjacent charge transitions in an atomic tree.

    `atomic_root` is explicit; accepts the bundled atomic/ tree or the legacy
    tree with heating/verner*. `elements` are nuclear charges, 1..30. Rate
    samples in cm^3/s are diagnostic only, not qualified validity intervals.
    No nearest-neighbor RR fallback is enabled. Sample evaluation does not
    enforce published validity ranges. Missing records have null samples. DR for a bare initial ion is not applicable.
    Optional CHIANTI root inventories matching filenames and hashes and
    compares existing legacy-fit CIE with tabulated fractions where complete
    exact collisional/RR chains exist. It does not evaluate CHIANTI rates.
    """
    from .. import pie, cie
    root=Path(atomic_root).resolve(strict=True)
    elements=tuple(_integer(z) for z in elements)
    if not elements or len(set(elements))!=len(elements) or any(not 1<=z<=30 for z in elements):
        raise ValueError('elements must be distinct nuclear charges in 1..30')
    t=np.asarray(temperatures_K,dtype=float)
    if t.ndim!=1 or not t.size or not np.all(np.isfinite(t)) or np.any(t<=0) or np.any(np.diff(t)<=0):
        raise ValueError('sample temperatures must be positive and strictly increasing')
    # Do not use recursive basename fallback: the RR and subshell tables
    # both have a file named table1.dat. Missing paths must be explicit.
    paths={}
    for k, candidates in _FILES.items():
        path=next((root/n for n in candidates if (root/n).is_file()), None)
        if path is None:
            raise FileNotFoundError(f'missing {k} data in {root}')
        paths[k]=path
    if len(set(paths.values())) != len(paths):
        raise ValueError('ambiguous atomic tables: one file selected for multiple processes')
    data=SimpleNamespace(col=pie.parse_col(paths['collisional']),rr=pie.parse_rec(paths['rr']),
        hdr=pie.parse_hdr(paths['dr_high']),ldr=pie.parse_ldr(paths['dr_low']),
        v96=pie.parse_v96(paths['photo_total']),v95=pie.parse_v95(paths['photo_subshell']),
        v95_by_zn={},charge_exchange=[])
    for row in data.v95:
        data.v95_by_zn.setdefault((row.Z,row.N),[]).append(row)
    if any(not getattr(data,k) for k in ('col','rr','hdr','ldr','v96','v95')):
        raise ValueError('required legacy atomic table is empty or unparseable')
    symbol={z:s for s,z in pie.ATOMIC_NUMBERS.items()}
    files={k:{'path':str(p.relative_to(root)), 'sha256':_digest(p)} for k,p in paths.items()}
    for k, candidates in {'charge_exchange':('ionization/CHXDAT.txt','CHXDAT.txt'), 'auger':('auger/table2',), 'charge_exchange_heating':('ionization/coheat.dat',)}.items():
        for name in candidates:
            p=root/name
            if p.is_file():
                files[k]={'path':name,'sha256':_digest(p)}; break
    if 'charge_exchange' in files:
        data.charge_exchange=pie.parse_charge_exchange(root/files['charge_exchange']['path'])
    report={'schema':1,'scope':'record coverage and legacy fit sample diagnostics, not a qualified RT network',
            'source_files':files,'sample_temperatures_K':t.tolist(),
            'parsed_counts':{k:len(getattr(data,k)) for k in ('col','rr','hdr','ldr','v96','v95','v95_by_zn','charge_exchange')},
            'elements':[], 'chianti':None}
    cr=None
    iq_table=None
    cie_data=None
    if chianti_root is not None:
        cr=Path(chianti_root).resolve(strict=True)
        if not cr.is_dir(): raise ValueError('chianti_root must be a database directory')
        ver=cr/'VERSION'
        iq=cr/'ioneq/chianti.ioneq'
        report['chianti']={'version':ver.read_text().strip() if ver.is_file() else None,
            'ioneq_sha256':_digest(iq) if iq.is_file() else None, 'scope':'file inventory and optional legacy-fit CIE comparison; independent CHIANTI rate evaluation pending'}
        if iq.is_file():
            iq_table=cie.read_ioneq(path=iq)
            cie_data=cie.read_atomic_fit_data(root)
    def samples(func,fit):
        if fit is None: return None
        values=[]
        for T in t:
            try: v=float(func(float(T),fit))
            except (ArithmeticError,ValueError): v=math.nan
            values.append(v if math.isfinite(v) and v>=0 else None)
        return values
    for Z in sorted(elements):
        s=symbol[Z]; transitions=[]
        for q in range(Z):
            N=Z-q
            col=data.col.get((Z,N)); rr=data.rr.get((Z,N-1)); hdr=data.hdr.get((Z,N)); ldr=data.ldr.get((Z,N))
            total=data.v96.get((Z,N)); partial=data.v95_by_zn.get((Z,N),[])
            row={'q_lower':q,'q_upper':q+1,'N_lower':N,
                 'collisional_fit':col is not None,'rr_exact_fit':rr is not None,
                 'dr_high_fit':hdr is not None,'dr_low_fit':ldr is not None,
                 'dr_applicable':N>1,'photo_total_fit':total is not None,'photo_subshell_count':len(partial),
                 'collisional_cm3_s':samples(pie.col_rate,col),'rr_cm3_s':samples(pie.rr_rate,rr),
                 'dr_high_cm3_s':samples(pie.hdr_rate,hdr),'dr_low_cm3_s':samples(pie.ldr_rate,ldr),
                 'photo_threshold_eV':float(total.Eth) if total else (min(p.Eth for p in partial) if partial else None),
                 'photo_total_upper_eV':float(total.Emax) if total else None,
                 'photo_switch_relative_difference':None, 'photo_switch_sigma_cm2':None}
            if total and partial:
                # Compare the two fits at their shared boundary; no stitching or acceptance gate.
                a=pie.sigma_1996(total.Emax,total)
                b=sum(pie.sigma_1995(total.Emax,p) for p in partial)
                row['photo_switch_sigma_cm2']=[a,b]
                if max(a,b)>0:
                    row['photo_switch_relative_difference']=abs(a-b)/max(a,b)
            if cr is not None:
                ion_lower=f'{s.lower()}_{q+1}'; ion_upper=f'{s.lower()}_{q+2}'
                row['chianti_files']={}
                for ion,suffix in ((ion_lower,'diparams'),(ion_lower,'easplups'),(ion_upper,'rrparams'),(ion_upper,'drparams')):
                    # CHIANTI ion stage = q+1, not bound-electron count.
                    p=cr/s.lower()/ion/f'{ion}.{suffix}'
                    row['chianti_files'][suffix]={'path':str(p.relative_to(cr)),'sha256':_digest(p) if p.is_file() else None}
            transitions.append(row)
        summary={'Z':Z,'element':s,'transitions':transitions,
             'missing_collisional_q':[r['q_lower'] for r in transitions if not r['collisional_fit']],
             'missing_rr_initial_q':[r['q_upper'] for r in transitions if not r['rr_exact_fit']],
             'dr_no_fit_initial_q':[r['q_upper'] for r in transitions if r['dr_applicable'] and not (r['dr_high_fit'] or r['dr_low_fit'])],
             'missing_photo_q':[r['q_lower'] for r in transitions if not (r['photo_total_fit'] or r['photo_subshell_count'])],
             'photo_subshell_only_q':[r['q_lower'] for r in transitions if not r['photo_total_fit'] and r['photo_subshell_count']]}
        if iq_table is not None:
            # Compare two existing methods at exact CHIANTI nodes. This is
            # not a zero-radiation equivalence gate: their rates differ.
            if summary['missing_collisional_q'] or summary['missing_rr_initial_q']:
                summary['legacy_fit_cie_vs_ioneq']={'status':'not_compared_missing_exact_rates'}
            elif not all((Z,q+1) in iq_table.fractions for q in range(Z+1)):
                summary['legacy_fit_cie_vs_ioneq']={'status':'not_compared_missing_ioneq_stages'}
            else:
                grid=iq_table.temperature
                # Compare only requested temperature interval and avoid clipping.
                use=np.flatnonzero((grid>=t[0]) & (grid<=t[-1]))
                if not use.size:
                    summary['legacy_fit_cie_vs_ioneq']={'status':'not_compared_no_overlap'}
                else:
                    ref=np.stack([iq_table.fractions[(Z,q+1)][use] for q in range(Z+1)],axis=1)
                    fit=np.stack([cie.calc_fit_fraction_grid_for_z(Z,float(grid[i]),atomic_data=cie_data) for i in use])
                    if not np.all(np.isfinite(ref)) or not np.all(np.isfinite(fit)):
                        raise ValueError('nonfinite CIE comparison arrays')
                    summary['legacy_fit_cie_vs_ioneq']={'status':'diagnostic_only','nodes':int(use.size),
                        'temperature_min_K':float(grid[use[0]]),'temperature_max_K':float(grid[use[-1]]),
                        'max_fraction_abs_difference':float(np.max(np.abs(fit-ref))),
                        'max_stage_l1_difference':float(np.max(np.sum(np.abs(fit-ref),axis=1))),
                        'max_ioneq_normalization_error':float(np.max(np.abs(ref.sum(axis=1)-1)))}
        report['elements'].append(summary)
    return report

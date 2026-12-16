"""H3-only portable replay guard: unchanged accepted F/G artifacts.

A digest mismatch does NOT prove roundoff. Original G stores a single combined
hash, not per-row reference values. Allow new sample consumption only after
exact F row/flag replay, independent analytic per-row checks, original G
partition and global range closure. Disclose non-bitwise replay explicitly.
No accepted G/H1/H2 sources, thresholds, products or receipts are altered.
"""
import math
from itertools import zip_longest
import numpy as np
from .bhw_prepare import require,json_sha,iter_prepared_cells
from .bhw_illumination import (CentralAGN,SCHEMA,FIELDS,SOURCE_EXCLUSION,
                               illuminate,record,catalog_digest)
from .sed import C_CM_S,EV_ERG
from ..synth.readers._common import PC

RTOL=2e-12

def compare_numeric(a,b,label):
    a=np.asarray(a,float);b=np.asarray(b,float)
    require(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),
            'portable '+label+' shape/NaN mask')
    ok=~np.isnan(a)
    require(np.all(np.isfinite(a[ok])) and np.all(np.isfinite(b[ok])) and
            np.allclose(a[ok],b[ok],rtol=RTOL,atol=0),'portable '+label+' numerical mismatch')
    nz=ok&(b!=0)
    return float(np.max(np.abs(a[nz]/b[nz]-1))) if nz.any() else 0.

def independent_analytic(q,source,m,*,reject_ambiguous):
    """Distinct scaled Euclidean norm instead of nested np.hypot."""
    p=q.prepared;c=p.cells
    d=np.abs(np.asarray(c.members['source_center_cm'],float)-np.array(source.position_pc)*PC)
    half=np.asarray(c.members['source_width_cm'],float)/2
    def norm(v):
        scale=np.max(np.abs(v),axis=1)
        z=np.divide(v,scale[:,None],out=np.zeros_like(v),where=scale[:,None]>0)
        return scale*np.sqrt(np.sum(z*z,axis=1))
    r,near,far=norm(d),norm(np.maximum(d-half,0)),norm(d+half)
    boundary=source.inner_radius_pc*PC*(1+8*np.finfo(float).eps)
    if reject_ambiguous:
        require(not np.any(np.abs(near-boundary)<=RTOL*boundary),
                'portable mask ambiguous at original source boundary; require original per-row reference')
    valid=near>boundary
    flags=p.flags.copy();flags[~valid]|=SOURCE_EXCLUSION
    require(np.array_equal(q.flags,flags),'portable analytic source mask mismatch')
    D=np.full(len(r),np.nan);D[valid]=1/(4*np.pi*r[valid]**2)
    nh=p.hydrogen_density_adopted
    F=m['L_band_erg_s']*D;phi=m['Q_band_s']*D
    U=phi/(nh*C_CM_S);xi=4*np.pi*F/nh
    return {k:compare_numeric(getattr(q,k),v,k) for k,v in zip(FIELDS,(r,near,far,D,F,phi,U,xi),strict=True)}

def compare_bins(actual,expected,label):
    require(set(actual)==set(expected),'portable '+label+' flag inventory')
    error=0.
    for k,v in expected.items():
        a=actual[k];require(a['cells']==v['cells'],'portable '+label+' exact flag count')
        for x in ('mass_g','volume_cm3'):
            error=max(error,compare_numeric(a[x],v[x],label+' '+k+' '+x))
    return error

def iter_portable_illumination(snapshot,prepared_catalog,illumination_catalog,audit,*,allow_portable=False):
    """Strict by default; record new per-chunk hashes and independent checks."""
    require(illumination_catalog['schema']==SCHEMA and
            illumination_catalog['snapshot_sha256']==prepared_catalog['snapshot_sha256'],
            'illumination snapshot mismatch')
    require(catalog_digest(prepared_catalog)==illumination_catalog['prepared_catalog_sha256'],
            'prepared catalog identity')
    source=CentralAGN.from_descriptor(illumination_catalog['source'])
    require(json_sha(source.descriptor())==illumination_catalog['source_sha256'],'illumination source mismatch')
    m=source.moments()
    audit.update(policy='strict_or_explicit_analytic_portable',portable_authorized=bool(allow_portable),
        tolerance=RTOL,original_fields_available=False,all_original_hashes_equal=True,
        complete=False,records=[],max_analytic_relative_error={k:0. for k in FIELDS},
        max_partition_relative_error=0.,max_range_relative_error=0.)
    ranges={'source_defined':{},'provisional_candidate':{}}
    for p,old in zip_longest(iter_prepared_cells(snapshot,prepared_catalog),illumination_catalog['records']):
        require(p is not None and old is not None,'illumination replay count')
        q=illuminate(p,source,moments=m);rec=record(q)
        equal=rec==old;hash_equal=rec['field_sha256']==old['field_sha256']
        row=dict(start=rec['start'],stop=rec['stop'],original_field_sha256=old['field_sha256'],
                 regenerated_field_sha256=rec['field_sha256'],record_equal=equal,field_hash_equal=hash_equal)
        audit['records'].append(row)
        audit['all_original_hashes_equal'] &= hash_equal
        require(rec['start']==old['start'] and rec['stop']==old['stop'],'portable row alignment')
        require(equal or allow_portable,
                f'illumination replay identity at rows {rec["start"]}:{rec["stop"]}; use explicit portable audit')
        error=compare_bins(rec['bins'],old['bins'],'chunk partition')
        audit['max_partition_relative_error']=max(audit['max_partition_relative_error'],error)
        errs=independent_analytic(q,source,m,reject_ambiguous=not equal)
        for k,v in errs.items():audit['max_analytic_relative_error'][k]=max(audit['max_analytic_relative_error'][k],v)
        row.update(partition_error=error,analytic_max=max(errs.values()))
        for key,mask in (('source_defined',q.source_defined),('provisional_candidate',q.provisional_candidate)):
            if not mask.any():continue
            for k in FIELDS:
                a=getattr(q,k)[mask];lo,hi=float(a.min()),float(a.max())
                prior=ranges[key].get(k,[lo,hi])
                ranges[key][k]=[min(lo,prior[0]),max(hi,prior[1])]
        yield q
    require(len(audit['records'])==len(illumination_catalog['records']),'portable full stream count')
    for kind in ranges:
        old=illumination_catalog['ranges'][kind]
        require(set(ranges[kind])==set(old),'portable range inventory')
        for k,v in ranges[kind].items():
            audit['max_range_relative_error']=max(audit['max_range_relative_error'],compare_numeric(v,old[k],kind+' '+k+' extrema'))
    audit.update(complete=True,exact_record_count=sum(r['record_equal'] for r in audit['records']),
                 field_hash_mismatch_count=sum(not r['field_hash_equal'] for r in audit['records']),
                 record_mismatch_count=sum(not r['record_equal'] for r in audit['records']),
                 interpretation='original derived field bytes not independently available; no claim of bitwise equivalence')

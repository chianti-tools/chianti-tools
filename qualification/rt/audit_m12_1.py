#!/usr/bin/env python3
"""Reproducible M12.1 inventory, frozen-source check and legacy binned comparison.

Does not download atomic data, execute external generators, or solve RT.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import chianti_tools as ct
from chianti_tools import rt

ROOT=Path(__file__).resolve().parents[2]
PRIORITY=(1,2,6,7,8,10,12,14,16,26)


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for buf in iter(lambda:f.read(1024*1024),b''):
            h.update(buf)
    return h.hexdigest()


def verify_frozen_source(root=ROOT):
    manifest=json.loads((root/'qualification/rt/M11_BASELINE_SHA256.json').read_text())
    maintenance=root/'qualification/rt/M11_APPROVED_MAINTENANCE.json'
    approved=json.loads(maintenance.read_text())['files'] if maintenance.is_file() else {}
    failed=[]; changes=[]; identical=0
    for name,h in manifest['files'].items():
        actual=digest(root/name) if (root/name).is_file() else None
        if actual==h: identical+=1
        elif name in approved and approved[name]['original_sha256']==h and approved[name]['approved_sha256']==actual:
            changes.append({'path':name,**approved[name]})
        else: failed.append(name)
    return {'checked':len(manifest['files']),'identical':identical,'approved_maintenance':changes,'mismatches':failed,'pass':not failed}


def relative_max(a,b):
    """Absolute error divided by magnitude of reference; exact zero pairs 0."""
    a,b=np.broadcast_arrays(a,b)
    nonzero=b!=0
    if np.any((~nonzero)&(a!=0)):
        raise ValueError('nonzero value for zero legacy reference')
    return float(np.max(np.abs(a[nonzero]-b[nonzero])/np.abs(b[nonzero]))) if np.any(nonzero) else 0.0


def audit_legacy_binned(root):
    """Read supplied NPZ and ASCII tables without executing legacy generators."""
    root=Path(root)
    results=[]
    for Z in PRIORITY:
        p=root/'pie_rates_binned'/f'pie_Z{Z:02d}_binned.npz'
        ascii_path=root/'pie_rates'/f'pie_Z{Z:02d}.dat'
        tab=np.loadtxt(ascii_path)
        n=Z+1
        if tab.ndim!=2 or tab.shape[1]!=1+4*n or not np.isfinite(tab).all() or np.any(tab[:,1:]<0) or np.any(np.diff(tab[:,0])<=0):
            raise ValueError(f'invalid legacy table {ascii_path}')
        with np.load(p,allow_pickle=False) as f:
            edges=f['energy_edges_eV']; centers=f['energy_centers_eV']
            if edges.ndim!=1 or edges.size<2 or not np.isfinite(edges).all() or edges[0]<=0 or np.any(np.diff(edges)<=0):
                raise ValueError(f'invalid edges {p}')
            if centers.shape!=(edges.size-1,) or not np.allclose(centers,np.sqrt(edges[:-1]*edges[1:]),rtol=1e-14,atol=0):
                raise ValueError(f'invalid centers {p}')
            if int(f['Z'])!=Z or not np.array_equal(f['N_bound'],np.arange(n)) or not np.array_equal(f['charge'],Z-np.arange(n)):
                raise ValueError(f'invalid charge indexing {p}')
            if str(f['units_zeta'])!='s^-1 at 1 pc' or str(f['units_gamma'])!='erg s^-1 ion^-1 at 1 pc':
                raise ValueError(f'unexpected units {p}')
            row={'Z':Z,'temperature_nodes':len(tab),'logT_bounds':[float(tab[0,0]),float(tab[-1,0])],
                 'energy_groups':len(centers),'energy_bounds_eV':[float(edges[0]),float(edges[-1])],
                 'npz_sha256':digest(p),'ascii_sha256':digest(ascii_path)}
            for label,col in [('zeta',2),('gamma',3)]:
                x=f[label+'_bin']; stored=f[label+'_total']
                if x.shape!=(n,len(centers)) or not np.isfinite(x).all() or np.any(x<0) or np.any(x[0]!=0):
                    raise ValueError(f'invalid binned rates {p}')
                summed=x.sum(axis=1)
                if stored.shape!=(n,) or not np.allclose(stored,summed,rtol=1e-14,atol=0):
                    raise ValueError(f'inconsistent stored total {p}')
                y=tab[:,1+col*n:1+(col+1)*n]
                # Legacy photo rates at 1 pc are independent of gas T.
                err=relative_max(summed,y)
                row[label+'_max_relative_difference']=err
                if err>1e-8:
                    raise ValueError(f'legacy binned/integrated discrepancy: {p} {label} {err}')
            results.append(row)
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--legacy-atomic',type=Path,help='extracted private atomic.tar.gz (optional)')
    p.add_argument('--chianti-root',type=Path,help='full, uncleaned CHIANTI tree (optional)')
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    r={'schema':1,'version':ct.__version__,'scope':'M12.1 audit, not a PIE/RT science qualification',
       'frozen_source':verify_frozen_source(),
       'native_rt':rt.native_rt_status(),
       'bundled':rt.audit_atomic_coverage(args.atomic_root,elements=range(1,31),chianti_root=args.chianti_root),
       'legacy_atomic':None,'legacy_binned':None}
    if args.legacy_atomic:
        r['legacy_atomic']=rt.audit_atomic_coverage(args.legacy_atomic,elements=range(1,31))
        r['legacy_binned']=audit_legacy_binned(args.legacy_atomic)
        common=set(r['bundled']['source_files']) & set(r['legacy_atomic']['source_files'])
        r['common_atomic_bytes_equal']={k:r['bundled']['source_files'][k]['sha256']==r['legacy_atomic']['source_files'][k]['sha256'] for k in sorted(common)}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    for e in r['bundled']['elements']:
        if e['Z'] in PRIORITY:
            print(f"{e['element']:2s} missing collisional={e['missing_collisional_q']} RR(initial q)={e['missing_rr_initial_q']} photo={e['missing_photo_q']}")
    print('Frozen science files:',r['frozen_source'])
    print('Legacy binned comparisons:',len(r['legacy_binned'] or []))
    print('Wrote',args.out)
    if not r['frozen_source']['pass']:
        raise SystemExit('Frozen science source mismatch')

if __name__=='__main__':
    main()

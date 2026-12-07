"""Single-geometry HDF5 storage of multiple selected CIE lines (schema v3)."""
import json
import os
from pathlib import Path
import tempfile
import numpy as np
from .emission_store import _metadata, _pack, _restore, _check, _evaluated_pairs
from .readers.blackholeweather import _h5py
from .stream import _size
from .phases import SelectedEmission, STATUS

_SCHEMA='chianti-tools-multiline-emission-store-v3'


def _encode(obj):
    return json.dumps(obj,sort_keys=True,allow_nan=False)


def _results(values):
    values=tuple(values)
    if not values or any(not isinstance(x,SelectedEmission) for x in values):
        raise ValueError('Expected nonempty sequence of SelectedEmission objects')
    if any(x.cells is not values[0].cells for x in values):
        raise ValueError('All lines must share the original leaf geometry')
    return values


def _add_summary(total,value):
    for k,v in value.items():
        if isinstance(v,dict):
            d=total.setdefault(k,{q:0 for q in v})
            for q,x in v.items(): d[q]+=x
        else: total[k]=total.get(k,0)+v


def write_multiline_store(filename,cells,evaluator,*,chunk_size=65536,compression='gzip'):
    """Evaluate ordered lines in one source pass and publish a shared HDF5 store.

    The evaluator returns a sequence of SelectedEmission objects aligned to
    one HydroCells chunk. Geometry and native IDs are stored once; per-line
    raw emissivity (including NaN unknowns), status, model temperature and
    provenance are retained. A failed or incomplete write never replaces a file.
    """
    size=_size(chunk_size); path=Path(filename); h5py=_h5py()
    if path.exists(): raise FileExistsError(path)
    if compression not in (None,'gzip','lzf'): raise ValueError('Unsupported compression')
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent); os.close(fd)
    count=0; mass=volume=0.; summaries=[]
    try:
        with h5py.File(tmp,'w') as f:
            f.attrs.update(schema=_SCHEMA,complete=False,unit='erg cm^-3 s^-1',
                power_semantics='selected calculated contribution only; excluded/unsupported power unknown',
                selection_status_codes=_encode(STATUS))
            for c,values in _evaluated_pairs(cells,evaluator,size):
                rs=_results(values)
                if rs[0].cells is not c: raise ValueError('Emission chunk parent mismatch')
                n=len(c.cell_volume); nl=len(rs)
                if not 0<n<=size: raise ValueError('Invalid chunk length')
                _check(c,rs[0].contribution)
                meta=_metadata(c); metadata=_encode(meta)
                provenance=_encode([r.provenance for r in rs]); a=_pack(c,meta)
                if not count:
                    f.attrs.update(cell_metadata=metadata,nlines=nl)
                    f.create_dataset('line_provenance',data=provenance,dtype=h5py.string_dtype())
                    opt=dict(maxshape=(None,),chunks=(min(size,n),),compression=compression,fletcher32=True)
                    cell_ds=f.create_dataset('cells',shape=(0,),dtype=a.dtype,**opt)
                    scal=f.create_group('scalars')
                    for i,k in enumerate(meta['scalars']): scal.create_dataset(str(i),shape=(0,),dtype='f8',**opt)
                    line_opt=dict(maxshape=(None,nl),chunks=(min(size,n),1),compression=compression,fletcher32=True)
                    for k,dt in [('emissivity','f8'),('selection_status','u1'),('model_temperature_K','f8')]:
                        f.create_dataset(k,shape=(0,nl),dtype=dt,**line_opt)
                    summaries=[{} for _ in rs]; encoded=provenance
                elif nl!=int(f.attrs['nlines']) or metadata!=f.attrs['cell_metadata'] or provenance!=encoded or a.dtype!=cell_ds.dtype:
                    raise ValueError('Inconsistent line provenance or geometry schema across chunks')
                end=count+n
                for ds,data in [(cell_ds,a)]+[(scal[str(i)],c.passive_scalars[k]) for i,k in enumerate(meta['scalars'])]:
                    ds.resize(end,axis=0); ds[count:end]=data
                for k,field in [('emissivity','emissivity'),('selection_status','status'),('model_temperature_K','model_temperature')]:
                    ds=f[k]; ds.resize(end,axis=0)
                    ds[count:end,:]=np.column_stack([getattr(r,field) for r in rs])
                for total,r in zip(summaries,rs): _add_summary(total,r.summary())
                count=end; mass+=float(np.sum(c.mass_density*c.cell_volume)); volume+=float(np.sum(c.cell_volume))
            if not count or not np.isfinite([mass,volume]).all(): raise ValueError('Empty store or invalid totals')
            f.create_dataset('line_summaries',data=_encode(summaries),dtype=h5py.string_dtype())
            f.attrs.update(complete=True,cells=count,mass_g=mass,volume_cm3=volume)
            f.flush()
        os.link(tmp,path)
    finally:
        os.unlink(tmp)
    return multiline_store_metadata(path)


def _header(f):
    if f.attrs.get('schema')!=_SCHEMA or not f.attrs.get('complete',False):
        raise ValueError('Expected complete multi-line emission store v3')
    n=int(f.attrs['cells']); nl=int(f.attrs['nlines'])
    if n<1 or nl<1 or f['cells'].shape!=(n,) or any(f[k].shape!=(n,nl) for k in ('emissivity','selection_status','model_temperature_K')):
        raise ValueError('Invalid multi-line store shape')
    if f['selection_status'].dtype!=np.dtype('uint8') or any(f[k].dtype!=np.dtype('float64') for k in ('emissivity','model_temperature_K')):
        raise ValueError('Invalid multi-line store dtype')
    meta=json.loads(f.attrs['cell_metadata']); prov=json.loads(f['line_provenance'].asstr()[()]); sums=json.loads(f['line_summaries'].asstr()[()])
    if len(prov)!=nl or len(sums)!=nl or any(f['scalars'][str(i)].shape!=(n,) for i in range(len(meta['scalars']))):
        raise ValueError('Invalid multi-line store metadata')
    return meta,prov,sums


def multiline_store_metadata(filename):
    """Read line provenance and budgets without materializing cell fields."""
    with _h5py().File(filename,'r') as f:
        meta,prov,sums=_header(f)
        return dict(schema=_SCHEMA,source=meta['source'],cells=int(f.attrs['cells']),
            mass_g=float(f.attrs['mass_g']),volume_cm3=float(f.attrs['volume_cm3']),
            unit=str(f.attrs['unit']),power_semantics=str(f.attrs['power_semantics']),
            line_provenance=prov,line_summaries=sums)


def iter_multiline_store(filename,*,chunk_size=65536,line_index=None):
    """Replay tuples of SelectedEmission, or a one-element tuple for one line.

    Reading one line does not materialize the other line arrays. No original
    snapshot or atomic database is needed. Unknown emissivity remains NaN.
    """
    size=_size(chunk_size)
    with _h5py().File(filename,'r') as f:
        meta,prov,_=_header(f)
        if line_index is None: indices=range(len(prov))
        else:
            if isinstance(line_index,(bool,np.bool_)) or not isinstance(line_index,(int,np.integer)) or not 0<=line_index<len(prov):
                raise ValueError('Invalid zero-based line_index')
            indices=(int(line_index),)
        for start in range(0,int(f.attrs['cells']),size):
            sl=slice(start,start+size)
            c=_restore(f['cells'][sl],meta,{k:f['scalars'][str(i)][sl] for i,k in enumerate(meta['scalars'])})
            rs=tuple(SelectedEmission(c,f['emissivity'][sl,i],f['selection_status'][sl,i],f['model_temperature_K'][sl,i],prov[i]) for i in indices)
            _check(c,rs[0].contribution)
            yield rs


def iter_multiline_contribution(filename,line_index,*,chunk_size=65536):
    """Explicit selected-power replay for existing AMR PPV/map interfaces."""
    if line_index is None: raise ValueError('Supply one line_index')
    for (r,) in iter_multiline_store(filename,chunk_size=chunk_size,line_index=line_index):
        yield r.cells,r.contribution

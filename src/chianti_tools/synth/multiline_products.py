"""Conservative multi-line maps and pickle-free scientific NPZ products."""
from dataclasses import dataclass
import json
import os
from pathlib import Path
import tempfile
import numpy as np
from .multiresolution import _edges,_footprints,MultiresolutionMap
from .multiline_store import _results,_encode,_add_summary
from .phases import DEFAULT_PHASE_EDGES,STATUS,phase_indices,_edges as _phase_edges
from .stream import _size
from .native import _Depositor


@dataclass
class MultiLineMaps:
    """Ordered per-line maps plus whole-domain phase and selected-power budgets."""
    maps: tuple
    provenance: tuple
    summaries: tuple
    phase_edges_K: np.ndarray
    phase_cell_counts: np.ndarray
    phase_mass_g: np.ndarray
    phase_volume_cm3: np.ndarray
    phase_status_cell_counts: np.ndarray
    phase_status_mass_g: np.ndarray
    phase_status_volume_cm3: np.ndarray
    phase_calculated_luminosity_erg_s: np.ndarray
    source: str
    time_myr: float | None


def project_multiline(results,*,axis='z',horizontal_edges_cm,vertical_edges_cm,
                      depth_cm=None,phase_edges=DEFAULT_PHASE_EDGES,chunk_size=65536,pair_budget=262144,backend="python",threads=1):
    """Project ordered SelectedEmission tuples in one geometry pass.

    Reuse the accepted rectangular leaf footprint for all transitions. Run
    validate_leaf_geometry on the original source first. Unknown power is
    omitted from deposition but its mass/volume/count remains in the budgets.
    The phase partitions refer to the original domain, not the image aperture.
    backend="cpp" and threads select optional native footprint and accumulation
    kernels; the default Python reference and per-line science budgets are
    unchanged. The library must be built explicitly before requesting C++.
    """
    dep=_Depositor(backend,threads)
    if axis not in ('x','y','z'): raise ValueError('Invalid LOS axis')
    size=_size(chunk_size); budget=_size(pair_budget)
    he,ve=_edges(horizontal_edges_cm),_edges(vertical_edges_cm)
    h,v=[i for i in range(3) if 'xyz'[i]!=axis]; d='xyz'.index(axis)
    if depth_cm is not None:
        depth_cm=tuple(_edges(depth_cm))
        if len(depth_cm)!=2: raise ValueError('depth_cm requires two edges')
    edges=_phase_edges(phase_edges); nphase=len(edges)+1; nh=len(he)-1; nv=len(ve)-1
    volume=np.zeros(nh*nv); vin=vwin=0.; count=0
    pn=np.zeros(nphase,np.int64); pm=np.zeros(nphase); pv=np.zeros(nphase)
    for values in results:
        rs=_results(values); c=rs[0].cells; n=len(c.cell_volume); nl=len(rs)
        if not n: raise ValueError('Empty emission chunk')
        prov=tuple(r.provenance for r in rs); encoded=_encode(prov)
        if count==0:
            first=prov; signature=encoded; source=str(c.source); time_myr=c.time_myr
            power=np.zeros((nl,nh*nv))
            lin=np.zeros(nl); lwin=np.zeros(nl); lost=np.zeros(nl); sums=[{} for _ in rs]
            sn=np.zeros((nl,nphase,len(STATUS)),np.int64); sm=np.zeros_like(sn,dtype=float); sv=np.zeros_like(sm); pl=np.zeros((nl,nphase))
        elif signature!=encoded or str(c.source)!=source or c.time_myr!=time_myr: raise ValueError('Inconsistent ordered line provenance or snapshot identity')
        count+=n
        phase=phase_indices(c.temperature,edges); mass=c.mass_density*c.cell_volume
        if not np.isfinite(mass).all() or np.any(mass<=0): raise ValueError('Invalid mass')
        pn+=np.bincount(phase,minlength=nphase)
        pm+=np.bincount(phase,weights=mass,minlength=nphase)
        pv+=np.bincount(phase,weights=c.cell_volume,minlength=nphase)
        es=np.stack([r.contribution for r in rs])
        for j,r in enumerate(rs):
            _add_summary(sums[j],r.summary())
            idx=phase*len(STATUS)+r.status
            sn[j]+=np.bincount(idx,minlength=nphase*len(STATUS)).reshape(nphase,len(STATUS))
            sm[j]+=np.bincount(idx,weights=mass,minlength=nphase*len(STATUS)).reshape(nphase,len(STATUS))
            sv[j]+=np.bincount(idx,weights=c.cell_volume,minlength=nphase*len(STATUS)).reshape(nphase,len(STATUS))
            pl[j]+=np.bincount(phase,weights=es[j]*c.cell_volume,minlength=nphase)
        for start in range(0,n,size):
            sl=slice(start,start+size); vol,frac,miss,pairs=_footprints(c,sl,he,ve,h,v,d,depth_cm,budget,dep)
            L=es[:,sl]*vol
            lin+=L.sum(axis=1); lwin+=(L*frac).sum(axis=1); lost+=(L*miss).sum(axis=1)
            vin+=float(vol.sum()); vwin+=float((vol*frac).sum())
            chunk_e=es[:,sl] if dep.lib is None else np.ascontiguousarray(es[:,sl])
            for ids,pixel,dv in pairs:
                dep.maps(power,volume,chunk_e,ids,pixel,dv)
    if not count: raise ValueError('No input cells')
    if any(not np.isfinite(a).all() for a in (power,lin,lwin,lost,volume,pm,pv,sm,sv,pl)) or not np.isfinite([vin,vwin]).all():
        raise ValueError('Nonfinite multi-line projection totals')
    deposition=dep.provenance()
    maps=tuple(MultiresolutionMap(axis,'xyz'[h],'xyz'[v],he,ve,power[j].reshape(nv,nh),volume.reshape(nv,nh),
                float(lin[j]),float(lwin[j]),vin,vwin,depth_cm,count,float(lost[j]),deposition) for j in range(nl))
    return MultiLineMaps(maps,first,tuple(sums),edges,pn,pm,pv,sn,sm,sv,pl,source,time_myr)


def _save_npz(filename,**arrays):
    """Atomic no-overwrite NPZ; never emit pickled arrays."""
    path=Path(filename)
    if path.suffix.lower()!='.npz': raise ValueError('Expected .npz output path')
    if path.exists(): raise FileExistsError(path)
    if any(np.asarray(a).dtype.hasobject for a in arrays.values()): raise ValueError('Object dtype not permitted in scientific NPZ')
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as f: np.savez_compressed(f,**arrays)
        os.link(tmp,path)
    finally: os.unlink(tmp)
    return path


def write_phase_audit_npz(filename,report):
    """Save numerical M11.7 phase audit arrays and JSON provenance as Unicode.

    Supports np.load(...,allow_pickle=False); the complete input report can
    be recovered via json.loads(str(data['metadata_json'])).
    """
    audit=report['audit']; groups=audit['groups']; names=list(groups)
    edges=np.asarray(audit['phase_edges_K'],float); phases=[groups[f'phase_{i}'] for i in range(len(edges)+1)]
    def vec(items,k): return np.asarray([r[k] for r in items],np.int64 if k=='cells' else float)
    selected=[groups[f'selected_phase_{i}'] for i in range(len(edges)+1)]
    return _save_npz(filename,phase_edges_K=edges,
        phase_cell_counts=vec(phases,'cells'),phase_mass_g=vec(phases,'mass_g'),phase_volume_cm3=vec(phases,'volume_cm3'),
        selected_phase_cell_counts=vec(selected,'cells'),selected_phase_mass_g=vec(selected,'mass_g'),selected_phase_volume_cm3=vec(selected,'volume_cm3'),
        group_names=np.asarray(names,dtype=str),group_cell_counts=vec(groups.values(),'cells'),group_mass_g=vec(groups.values(),'mass_g'),group_volume_cm3=vec(groups.values(),'volume_cm3'),
        temperature_bounds_K=np.asarray(audit['temperature_bounds_K'] or [],float),metadata_json=_encode(report))


def write_multiline_maps_npz(filename,product):
    """Save line-major (line,vertical,horizontal) map arrays, units and provenance."""
    m=product.maps; p=product.provenance; s=product.summaries; first=m[0]
    return _save_npz(filename,ions=np.asarray([r['ion'] for r in p],dtype=str),
        wavelengths_A=np.asarray([r['matched_wavelength_A'] for r in p]),requested_wavelengths_A=np.asarray([r['requested_wavelength_A'] for r in p]),
        nlevels=np.asarray([r['nlevels_used'] for r in p]),
        luminosity_map=np.stack([r.luminosity_map for r in m]),surface_brightness=np.stack([r.surface_brightness for r in m]),
        surface_brightness_arcsec2=np.stack([r.surface_brightness_arcsec2 for r in m]),
        total_luminosity=np.asarray([r.total_luminosity for r in m]),input_luminosity=np.asarray([r.input_luminosity for r in m]),
        expected_window_luminosity=np.asarray([r.expected_window_luminosity for r in m]),lost_luminosity=np.asarray([r.lost_luminosity for r in m]),
        volume_map_cm3=first.volume_map_cm3,source=product.source,time_myr=np.nan if product.time_myr is None else product.time_myr,
        input_cells=first.cells,input_volume_cm3=first.input_volume_cm3,window_volume_cm3=first.expected_window_volume_cm3,horizontal_edges_cm=first.horizontal_edges_cm,vertical_edges_cm=first.vertical_edges_cm,
        los_axis=first.los_axis,horizontal_axis=first.horizontal_axis,vertical_axis=first.vertical_axis,
        depth_cm=np.asarray(first.depth_cm or [],float),phase_edges_K=product.phase_edges_K,
        phase_cell_counts=product.phase_cell_counts,phase_mass_g=product.phase_mass_g,phase_volume_cm3=product.phase_volume_cm3,
        phase_status_cell_counts=product.phase_status_cell_counts,phase_status_mass_g=product.phase_status_mass_g,
        phase_status_volume_cm3=product.phase_status_volume_cm3,phase_calculated_luminosity_erg_s=product.phase_calculated_luminosity_erg_s,
        status_codes=np.asarray(list(STATUS),np.uint8),status_names=np.asarray(list(STATUS.values()),dtype=str),
        supported_cell_counts=np.asarray([r['supported']['cells'] for r in s],np.int64),
        unsupported_cell_counts=np.asarray([sum(r[k]['cells'] for k in ('below_support','above_support','clipped_below','clipped_above')) for r in s],np.int64),
        luminosity_unit='erg s^-1',surface_brightness_unit='erg cm^-2 s^-1 sr^-1',surface_brightness_arcsec2_unit='erg cm^-2 s^-1 arcsec^-2',
        metadata_json=_encode(dict(schema='chianti-tools-multiline-maps-v1',source=product.source,time_myr=product.time_myr,line_provenance=p,line_summaries=s,deposition=first.deposition,
            power_semantics='selected calculated contribution only; excluded/unsupported power unknown',phase_budget_scope='whole source, before image clipping')))

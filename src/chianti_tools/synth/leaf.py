"""Sparse global geometry audit for full Cartesian dyadic AMR/SMR snapshots."""
from __future__ import annotations

import math
import numpy as np
from .readers import HydroCells


def _spread21(v):
    """Interleave 21 coordinate bits into a 63-bit Morton key."""
    v = np.asarray(v, dtype=np.uint64)
    v = (v | (v << 32)) & np.uint64(0x1f00000000ffff)
    v = (v | (v << 16)) & np.uint64(0x1f0000ff0000ff)
    v = (v | (v << 8)) & np.uint64(0x100f00f00f00f00f)
    v = (v | (v << 4)) & np.uint64(0x10c30c30c30c30c3)
    v = (v | (v << 2)) & np.uint64(0x1249249249249249)
    return v


def _morton(x, y, z):
    return _spread21(x) | (_spread21(y) << 1) | (_spread21(z) << 2)


def _duplicate_ids(parts):
    # Typical native identifiers fit 32 bits per component. Full uint64
    # components also work using a structured sort, without hash collisions.
    if all(a.dtype.fields is None for a in parts):
        ids = np.concatenate(parts)
    else:
        dtype = np.dtype([("grid", "u8"), ("local", "u8")])
        converted = []
        for a in parts:
            if a.dtype.fields is None:
                b = np.empty(a.size, dtype=dtype)
                b["grid"] = a >> 32
                b["local"] = a & np.uint64(0xffffffff)
                converted.append(b)
            else:
                converted.append(a)
        ids = np.concatenate(converted)
        del converted
    parts.clear()
    ids.sort()
    return int(np.count_nonzero(ids[1:] == ids[:-1]))


def validate_leaf_geometry(cells, *, expected_mass_g=None, expected_cell_count=None,
                           lattice_atol=1e-5, width_rtol=1e-6,
                           volume_rtol=1e-6, mass_rtol=1e-10):
    """Audit a full 3-D dyadic Cartesian leaf mesh (HydroCells or iterable).

    Check physical widths, centers, volumes, nonnegative IDs, global ID
    uniqueness, lattice coverage, duplicate and parent/child overlap, and
    mass/volume conservation. Missing root dimensions are inferred from
    domain length and native width times 2**level, never reference voxels.

    Counts of finest-cell equivalents use exact Python integers. No dense
    finest grid is allocated; O(N) sparse keys/IDs are retained, with field
    arrays streamed one chunk at a time. Up to 21 coordinate bits per axis
    at the finest level. Invalid lattice/metadata raises ValueError;
    topological/conservation failures return a dictionary with status FAIL.
    Does not repair cells or certify stretched/non-dyadic coordinate maps.
    """
    for name, value in (("lattice_atol",lattice_atol),("width_rtol",width_rtol),
                        ("volume_rtol",volume_rtol),("mass_rtol",mass_rtol)):
        if not np.isfinite(value) or not 0 < value < 0.01:
            raise ValueError(f"Invalid {name}")
    if expected_mass_g is not None and (not np.isfinite(expected_mass_g) or expected_mass_g <= 0):
        raise ValueError("expected_mass_g must be positive and finite")
    if expected_cell_count is not None and (not isinstance(expected_cell_count,(int,np.integer)) or expected_cell_count <= 0):
        raise ValueError("expected_cell_count must be positive integer")
    if isinstance(cells, HydroCells):
        cells = (cells,)
    root = None
    level_parts = {}
    id_parts = []
    volumes, masses = [], []
    count = 0
    max_center_error = max_width_error = max_cell_volume_error = 0.
    for c in cells:
        mesh = c.mesh
        if mesh is None or any(a is None for a in (mesh.level,mesh.grid_id,mesh.local_cell_id,mesh.domain_left_cm,mesh.domain_right_cm)):
            raise ValueError("Leaf audit requires mesh levels, IDs and domain edges")
        n = len(c.cell_volume)
        if n == 0:
            continue
        lv = np.asarray(mesh.level)
        if lv.shape != (n,) or lv.dtype.kind not in "iu" or np.any(lv<0) or np.any(lv > 21):
            raise ValueError("Unsupported refinement level for 63-bit Morton audit")
        if root is None:
            lo = np.asarray(mesh.domain_left_cm)
            hi = np.asarray(mesh.domain_right_cm)
            extent = hi - lo
            snapshot = (c.source,c.time_myr,mesh.provenance,mesh.local_id_order,mesh.root_dimensions)
            inferred = mesh.root_dimensions is None
            if inferred:
                w = np.array([np.asarray(a)[0] for a in c.width_cm],dtype=float)
                if np.any(~np.isfinite(w)) or np.any(w<=0):
                    raise ValueError("Invalid native cell widths")
                d = extent / (w * 2.**int(lv[0]))
                if np.any(~np.isfinite(d)) or np.any(d<0.5) or np.any(d>2**21+0.5):
                    raise ValueError("Inferred root dimensions outside supported range")
                root = tuple(map(int,np.rint(d)))
            else:
                root = tuple(mesh.root_dimensions)
            if min(root)<1 or max(root)>2**21:
                raise ValueError("Root dimensions outside supported range")
            root_width = extent / np.asarray(root)
            domain_volume = float(np.prod(extent))
            if not np.isfinite(domain_volume) or domain_volume <= 0:
                raise ValueError("Invalid domain volume")
        elif ((c.source,c.time_myr,mesh.provenance,mesh.local_id_order,mesh.root_dimensions)!=snapshot
              or tuple(lo)!=mesh.domain_left_cm or tuple(hi)!=mesh.domain_right_cm):
            raise ValueError("Chunks must belong to one snapshot and domain")
        p = [np.asarray(a,dtype=float) for a in c.position_cm]
        w = [np.asarray(a,dtype=float) for a in c.width_cm]
        v = np.asarray(c.cell_volume,dtype=float)
        rho = np.asarray(c.mass_density,dtype=float)
        if len(p)!=3 or len(w)!=3 or any(a.shape!=(n,) or np.any(~np.isfinite(a)) for a in (*p,*w,v,rho)):
            raise ValueError("Invalid aligned Cartesian cell geometry or mass density")
        if any(np.any(a<=0) for a in w) or np.any(v<=0) or np.any(rho<=0):
            raise ValueError("Cell widths, volumes and densities must be positive")
        geom_v = w[0]*w[1]*w[2]
        local_error = float(np.max(np.abs(geom_v/v-1)))
        if not np.isfinite(local_error) or local_error>1e-10:
            raise ValueError("Cell volume disagrees with native widths")
        max_cell_volume_error = max(max_cell_volume_error,local_error)
        for level in np.unique(lv):
            level = int(level)
            dims = tuple(d*2**level for d in root)
            if max(dims)>2**21:
                raise ValueError("Finest lattice exceeds 21 coordinate bits per axis")
            select = lv==level
            indices = []
            for axis in range(3):
                step = root_width[axis]/2**level
                error = float(np.max(np.abs(w[axis][select]/step-1)))
                max_width_error = max(max_width_error,error)
                if not np.isfinite(error) or error>width_rtol:
                    raise ValueError(f"Non-dyadic/inconsistent cell width at level {level}, axis {axis}")
                coord = (p[axis][select]-lo[axis])/step - 0.5
                rounded = np.rint(coord)
                error = float(np.max(np.abs(coord-rounded)))
                max_center_error = max(max_center_error,error)
                if not np.isfinite(error) or error>lattice_atol or np.any(rounded<0) or np.any(rounded>=dims[axis]):
                    raise ValueError(f"Off-lattice or out-of-domain cell center at level {level}, axis {axis}")
                indices.append(rounded.astype(np.uint64))
            level_parts.setdefault(level,[]).append(_morton(*indices))
        if np.any(mesh.grid_id<0) or np.any(mesh.local_cell_id<0):
            raise ValueError("Cell identifiers must be nonnegative")
        g = np.asarray(mesh.grid_id,dtype=np.uint64)
        i = np.asarray(mesh.local_cell_id,dtype=np.uint64)
        if g.shape!=(n,) or i.shape!=(n,):
            raise ValueError("Cell identifiers must align")
        if max(int(g.max()),int(i.max()))<=0xffffffff:
            id_parts.append((g<<32)|i)
        else:
            ids = np.empty(n,dtype=[("grid","u8"),("local","u8")])
            ids["grid"],ids["local"]=g,i
            id_parts.append(ids)
        volumes.append(float(np.sum(v,dtype=np.float64)))
        masses.append(float(np.sum(rho*v,dtype=np.float64)))
        count += n
    if root is None:
        raise ValueError("No cells supplied")
    duplicate_ids = _duplicate_ids(id_parts)
    # At a given level keys are unique physical cells. A finer cell overlaps
    # a coarser cell iff its Morton key shifted by 3 bits per intervening
    # refinement level equals the coarser key.
    levels = {}
    counts = {}
    duplicate_geometry = 0
    for level in sorted(level_parts):
        keys = np.concatenate(level_parts[level])
        level_parts[level].clear()
        counts[level] = int(keys.size)
        keys.sort()
        keep = np.r_[True,keys[1:]!=keys[:-1]]
        duplicate_geometry += int(keys.size-np.count_nonzero(keep))
        levels[level] = keys[keep] if not np.all(keep) else keys
    finest = max(levels)
    total_equiv = math.prod(root)*8**finest
    summed_equiv = sum(n*8**(finest-level) for level,n in counts.items())
    covered_equiv = 0
    descendant_overlaps = 0
    for level, keys in levels.items():
        covered = np.zeros(keys.size,dtype=bool)
        for coarse, parents in levels.items():
            if coarse>=level or np.all(covered):
                break
            # Chunk temporary projections to avoid a second full key array.
            for start in range(0,keys.size,262144):
                end = min(start+262144,keys.size)
                q = keys[start:end] >> (3*(level-coarse))
                k = np.searchsorted(parents,q)
                covered[start:end] |= (k<parents.size) & (parents[np.minimum(k,parents.size-1)]==q)
        ncovered = int(np.count_nonzero(covered))
        descendant_overlaps += ncovered
        covered_equiv += (keys.size-ncovered)*8**(finest-level)
    gap_equiv = total_equiv-covered_equiv
    excess_equiv = summed_equiv-covered_equiv
    volume = math.fsum(volumes)
    mass = math.fsum(masses)
    volume_ratio = volume/domain_volume
    mass_ratio = None if expected_mass_g is None else mass/expected_mass_g
    gates = dict(unique_ids=duplicate_ids==0, unique_geometry=duplicate_geometry==0,
                 no_parent_child_overlap=descendant_overlaps==0, full_coverage=gap_equiv==0,
                 physical_volume=np.isfinite(volume_ratio) and abs(volume_ratio-1)<=volume_rtol,
                 finite_positive_mass=np.isfinite(mass) and mass>0)
    if mass_ratio is not None:
        gates["reference_mass"]=np.isfinite(mass_ratio) and abs(mass_ratio-1)<=mass_rtol
    if expected_cell_count is not None:
        gates["reference_cell_count"]=count==expected_cell_count
    return dict(status="PASS" if all(gates.values()) else "FAIL",
        cells=count, root_dimensions=list(root), root_dimensions_inferred=inferred,
        level_counts=counts, max_level=finest, domain_left_cm=lo.tolist(),domain_right_cm=hi.tolist(),
        duplicate_id_rows=duplicate_ids, duplicate_geometry_rows=duplicate_geometry,
        descendant_overlap_cells=descendant_overlaps,
        finest_domain_cells=total_equiv, summed_finest_cells=int(summed_equiv),
        covered_finest_cells=int(covered_equiv), uncovered_finest_cells=int(gap_equiv),
        excess_finest_cells=int(excess_equiv), uncovered_volume_fraction=gap_equiv/total_equiv,
        overlapping_volume_fraction=excess_equiv/total_equiv,
        domain_volume_cm3=domain_volume, volume_cm3=volume, volume_ratio=volume_ratio,
        mass_g=mass, mass_ratio=mass_ratio, max_center_error_cell=max_center_error,
        max_width_relative_error=max_width_error,max_cell_volume_relative_error=max_cell_volume_error,
        gates={k:bool(v) for k,v in gates.items()})

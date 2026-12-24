"""M12.9.1: Cartesian dyadic leaf geometry in cm; no atomic or population solve.

The integer root/level lattice is authoritative. Physical faces are
reconstructed once from the signed domain and the lattice; native input
coordinates are checked against it before conversion. Leaf arrays preserve
input row order. A bounding-volume hierarchy indexes sparse leaves, not a
dense finest-level grid. Holes require explicit opt-in.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import math
import numpy as np

from ..synth.leaf import _morton

MAX_BITS = 21  # existing 63-bit Morton geometry contract


def _readonly(a):
    a = np.array(a, copy=True, order="C")
    a.setflags(write=False)
    return a


def _integer(a, shape, name):
    a = np.asarray(a)
    if (a.shape != shape or a.dtype.kind not in "iu" or np.any(a < 0)
            or (a.size and int(a.max()) > np.iinfo(np.int64).max)):
        raise ValueError(f"invalid {name}: expected nonnegative int64 values")
    return np.array(a, dtype=np.int64, copy=True)


def _vector(a, name):
    a = np.asarray(a, dtype=float)
    if a.shape != (3,) or not np.isfinite(a).all():
        raise ValueError(f"invalid {name}: expected finite xyz vector")
    return a


def _box(lo, hi):
    lo, hi = _vector(lo, "left edge"), _vector(hi, "right edge")
    with np.errstate(over="ignore", invalid="ignore"):
        w = hi - lo
        v = np.prod(w)
    if np.any(w <= 0) or not np.isfinite(w).all() or not np.isfinite(v) or v <= 0:
        raise ValueError("invalid or nonrepresentable Cartesian box")
    return lo, hi


@dataclass(frozen=True, eq=False)
class LeafMesh:
    """Nonoverlapping dyadic Cartesian leaves, with stable snapshot-local IDs.

    indices are xyz indices at *each row's* level, relative to domain_left.
    root_shape is the level-zero cell count along each axis. Native block/local
    IDs may be provided; arrays and IDs are copied, not views of hydro state.
    """
    domain_left_cm: np.ndarray
    domain_right_cm: np.ndarray
    root_shape: np.ndarray
    levels: np.ndarray
    indices: np.ndarray
    ids: np.ndarray | None = None
    block_ids: np.ndarray | None = None
    local_ids: np.ndarray | None = None
    allow_holes: bool = False
    provenance: str = ""
    left_cm: np.ndarray = field(init=False, repr=False)
    right_cm: np.ndarray = field(init=False, repr=False)
    centers_cm: np.ndarray = field(init=False, repr=False)
    widths_cm: np.ndarray = field(init=False, repr=False)
    volume_cm3: np.ndarray = field(init=False, repr=False)
    finest_cells: int = field(init=False)
    covered_finest_cells: int = field(init=False)
    geometry_sha256: str = field(init=False)

    def __post_init__(self):
        lo, hi = _box(self.domain_left_cm, self.domain_right_cm)
        root = _integer(self.root_shape, (3,), "root_shape")
        if np.any(root == 0):
            raise ValueError("root_shape must be positive")
        lv = np.asarray(self.levels)
        if lv.ndim != 1:
            raise ValueError("levels must be one-dimensional")
        n = lv.size
        lv = _integer(lv, (n,), "levels")
        finest = int(lv.max()) if n else 0
        if finest > MAX_BITS or max(int(d) << finest for d in root) > 1 << MAX_BITS:
            raise ValueError("finest lattice exceeds accepted 21 bits per axis")
        ix = _integer(self.indices, (n, 3), "indices")
        dims = root[None, :] * (1 << lv[:, None])
        if np.any(ix >= dims):
            raise ValueError("leaf index outside domain")
        ids = _integer(np.arange(n) if self.ids is None else self.ids, (n,), "IDs")
        if len(np.unique(ids)) != n:
            raise ValueError("duplicate leaf IDs")
        if (self.block_ids is None) != (self.local_ids is None):
            raise ValueError("supply both block and local IDs or neither")
        block = local = None
        if self.block_ids is not None:
            block = _integer(self.block_ids, (n,), "block IDs")
            local = _integer(self.local_ids, (n,), "local IDs")
            if len(np.unique(np.column_stack((block, local)), axis=0)) != n:
                raise ValueError("duplicate native block/local IDs")
        if not isinstance(self.allow_holes, (bool, np.bool_)):
            raise ValueError("allow_holes must be boolean")
        keys = {}
        covered = 0
        for level in np.unique(lv):
            level = int(level)
            a = ix[lv == level]
            k = np.sort(_morton(a[:, 0], a[:, 1], a[:, 2]))
            if np.any(k[1:] == k[:-1]):
                raise ValueError("duplicate leaf geometry")
            for parent, pk in keys.items():
                ancestors = k >> (3 * (level-parent))
                pos = np.searchsorted(pk, ancestors)
                valid = pos < len(pk)
                if np.any(pk[pos[valid]] == ancestors[valid]):
                    raise ValueError("overlapping parent/descendant leaves")
            keys[level] = k
            covered += int(len(k)) * 8**(finest-level)
        total = math.prod(int(d) << finest for d in root)
        if covered > total or (covered != total and not self.allow_holes):
            raise ValueError("incomplete leaf partition; explicitly allow vacuum holes")
        # All faces with the same lattice coordinate use the same expression.
        # Exact domain endpoints override rounding in addition.
        left = np.where(ix == 0, lo, lo+(hi-lo)*(ix/dims))
        right = np.where(ix+1 == dims, hi, lo+(hi-lo)*((ix+1)/dims))
        widths = right-left
        volumes = np.prod(widths, axis=1)
        nominal=(hi-lo)/dims
        if np.any(np.abs(widths/nominal-1)>1e-9):
            raise ValueError("physical face precision insufficient for lattice width")
        if (not np.isfinite(widths).all() or np.any(widths <= 0)
                or not np.isfinite(volumes).all() or np.any(volumes <= 0)):
            raise ValueError("nonrepresentable physical leaf geometry")
        fields = dict(domain_left_cm=lo, domain_right_cm=hi, root_shape=root,
                      levels=lv, indices=ix, ids=ids, left_cm=left, right_cm=right,
                      widths_cm=widths, centers_cm=left+widths/2, volume_cm3=volumes)
        if block is not None:
            fields.update(block_ids=block, local_ids=local)
        h = hashlib.sha256()
        for name, array in fields.items():
            a = _readonly(array)
            object.__setattr__(self, name, a)
            # Canonical little-endian, names and shapes separate streams.
            h.update(f"{name}:{a.shape}:{a.dtype.kind}\n".encode())
            h.update(a.astype(a.dtype.newbyteorder("<"), copy=False).tobytes())
        object.__setattr__(self, "finest_cells", total)
        object.__setattr__(self, "covered_finest_cells", covered)
        object.__setattr__(self, "geometry_sha256", h.hexdigest())

    @property
    def nleaf(self):
        return len(self.ids)

    @property
    def coverage_fraction(self):
        return self.covered_finest_cells / self.finest_cells

    @classmethod
    def uniform(cls, left_cm, right_cm, shape, *, max_cells=10_000_000):
        shape = _integer(shape, (3,), "uniform shape")
        if np.any(shape == 0) or np.any(shape > 1 << MAX_BITS):
            raise ValueError("invalid uniform shape")
        if (isinstance(max_cells,bool) or not isinstance(max_cells,(int,np.integer))
                or max_cells<1 or math.prod(map(int,shape))>max_cells):
            raise ValueError("uniform allocation exceeds max_cells")
        rows = np.indices(tuple(shape), dtype=np.int64).reshape(3, -1).T
        return cls(left_cm, right_cm, shape, np.zeros(len(rows), np.int64),
                   rows, provenance="uniform Cartesian, C-order xyz")

    @classmethod
    def from_hydro_cells(cls, cells, *, root_shape=None, ids=None, allow_holes=False,
                         lattice_atol=1e-5, width_rtol=1e-6):
        """Adapter for existing active-cell Cartesian HydroCells readers.

        Accept declared root dimensions, an explicit root_shape, or infer
        from native widths*2**level as in the accepted leaf audit; validate
        ALL rows. BHW export voxel dimensions are not the AMR root dimensions.
        Reject non-dyadic/stretching, invalid metadata and partial selections
        unless holes are explicitly accepted. A single snapshot is required.
        """
        m = cells.mesh
        if m is None or any(getattr(m, k) is None for k in (
                "level", "grid_id", "local_cell_id", "domain_left_cm", "domain_right_cm")):
            raise ValueError("native Cartesian domain, levels and IDs required")
        for tol in (lattice_atol, width_rtol):
            if not np.isfinite(tol) or not 0 < tol < .01:
                raise ValueError("invalid native lattice tolerance")
        lo, hi = _box(m.domain_left_cm, m.domain_right_cm)
        p = np.column_stack(cells.position_cm)
        w = np.column_stack(cells.width_cm)
        n = len(p)
        lv = _integer(m.level, (n,), "native levels")
        if (not n or p.shape != (n,3) or w.shape != (n,3) or
                not np.isfinite(p).all() or not np.isfinite(w).all() or np.any(w <= 0)
                or int(lv.max()) > MAX_BITS):
            raise ValueError("invalid native Cartesian positions/widths")
        declared = m.root_dimensions
        if root_shape is not None and declared is not None and not np.array_equal(root_shape, declared):
            raise ValueError("root_shape mismatches native metadata")
        inferred = root_shape is None and declared is None
        if inferred:
            candidate = (hi-lo)/(w[0]*2.**int(lv[0]))
            if not np.isfinite(candidate).all() or np.any(candidate < .5) or np.any(candidate > 2**MAX_BITS+.5):
                raise ValueError("invalid inferred root dimensions")
            root_shape = np.rint(candidate).astype(np.int64)
        else:
            root_shape = declared if root_shape is None else root_shape
        root = _integer(root_shape, (3,), "native root_shape")
        if np.any(root == 0) or max(int(d) << int(lv.max()) for d in root) > 1 << MAX_BITS:
            raise ValueError("invalid native root lattice")
        step = (hi-lo)/root/(2.**lv[:,None])
        q = (p-lo)/step-.5
        rounded = np.rint(q)
        if (not np.isfinite(q).all() or np.any(np.abs(q-rounded) > lattice_atol)
                or np.any(rounded < 0) or np.any(rounded >= root*(1<<lv[:,None]))
                or np.any(np.abs(w/step-1) > width_rtol)):
            raise ValueError("native centers/widths violate dyadic lattice")
        native_v = np.asarray(cells.cell_volume, float)
        if (native_v.shape != (n,) or not np.isfinite(native_v).all()
                or np.any(native_v <= 0) or not np.allclose(np.prod(w, axis=1),native_v,rtol=1e-10,atol=0)):
            raise ValueError("native volume inconsistent with width")
        mesh = cls(lo, hi, root, lv, rounded.astype(np.int64), ids,
                   m.grid_id, m.local_cell_id, allow_holes,
                   f"{m.provenance}; {m.leaf_policy}; root={'inferred from verified widths' if inferred else 'declared'}")
        if not np.allclose(mesh.volume_cm3,native_v,rtol=4*width_rtol,atol=0):
            raise ValueError("canonical and native volume disagree")
        return mesh

    @classmethod
    def from_hydro_chunks(cls, chunks, *, root_shape=None, allow_holes=False,
                         max_cells=10_000_000):
        """Collect only geometry/identity columns from one snapshot iterator.

        Row IDs are concatenated stream order; original block/local pairs
        remain available. The global mesh and BVH are still resident in memory,
        so this is a bounded geometry reference, not distributed production.
        """
        from types import SimpleNamespace
        pos=[]; widths=[]; volumes=[]; levels=[]; blocks=[]; locals_=[]
        identity=None; n=0
        if (isinstance(max_cells,bool) or not isinstance(max_cells,(int,np.integer)) or max_cells<1):
            raise ValueError("max_cells must be positive integer")
        for c in chunks:
            m=c.mesh
            if m is None or any(getattr(m,k) is None for k in
                   ("level","grid_id","local_cell_id","domain_left_cm","domain_right_cm")):
                raise ValueError("chunk native domain and IDs required")
            tag=(c.source,c.time_myr,m.provenance,m.leaf_policy,m.local_id_order,
                 m.domain_left_cm,m.domain_right_cm,m.root_dimensions)
            if identity is None:
                identity=tag
            elif tag!=identity:
                raise ValueError("chunks must share one snapshot, geometry and identity convention")
            count=len(c.cell_volume)
            n+=count
            if n>max_cells:
                raise ValueError("native geometry exceeds explicit max_cells budget")
            p=np.column_stack(c.position_cm);w=np.column_stack(c.width_cm)
            if p.shape!=(count,3) or w.shape!=(count,3):
                raise ValueError("chunk position/width shape")
            pos.append(p.copy());widths.append(w.copy())
            volumes.append(np.array(c.cell_volume,copy=True))
            levels.append(_integer(m.level,(count,),"chunk levels"))
            blocks.append(_integer(m.grid_id,(count,),"chunk block IDs"))
            locals_.append(_integer(m.local_cell_id,(count,),"chunk local IDs"))
        if not n:
            raise ValueError("no native cells supplied")
        _,_,prov,policy,_,lo,hi,root=identity
        meta=SimpleNamespace(level=np.concatenate(levels),grid_id=np.concatenate(blocks),
            local_cell_id=np.concatenate(locals_),domain_left_cm=lo,domain_right_cm=hi,
            root_dimensions=root,provenance=prov,leaf_policy=policy)
        source=SimpleNamespace(mesh=meta,position_cm=tuple(np.concatenate(pos).T),
            width_cm=tuple(np.concatenate(widths).T),cell_volume=np.concatenate(volumes))
        return cls.from_hydro_cells(source,root_shape=root_shape,allow_holes=allow_holes)


def select_volume(mesh, left_cm, right_cm):
    """Intersection volumes of physical box with each leaf; off-grid clips allowed."""
    lo, hi = _box(left_cm, right_cm)
    return _readonly(np.prod(np.maximum(0, np.minimum(mesh.right_cm,hi)-np.maximum(mesh.left_cm,lo)),axis=1))


def projected_volume(mesh, axis, sky_left_cm, sky_right_cm, *, depth_cm=None):
    """Rectangular sky aperture; optional finite physical depth on LOS.

    Full-depth windows are volume selection only, not a new PPV product.
    """
    if axis not in (0,1,2):
        raise ValueError("LOS axis must be 0, 1 or 2")
    a = np.asarray(sky_left_cm,float); b = np.asarray(sky_right_cm,float)
    if a.shape != (2,) or b.shape != (2,):
        raise ValueError("sky limits need two coordinates")
    lo,hi = mesh.domain_left_cm.copy(),mesh.domain_right_cm.copy()
    other = [i for i in range(3) if i != axis]
    lo[other],hi[other] = a,b
    if depth_cm is not None:
        d = np.asarray(depth_cm,float)
        if d.shape != (2,):
            raise ValueError("depth needs two limits")
        lo[axis],hi[axis] = d
    return select_volume(mesh,lo,hi)


@dataclass(frozen=True)
class _Node:
    lo: np.ndarray
    hi: np.ndarray
    rows: np.ndarray | None
    left: object = None
    right: object = None


@dataclass(frozen=True, eq=False)
class LeafIndex:
    """Median-split BVH; geometry only, balanced sparse index, no dense finest grid."""
    mesh: LeafMesh
    bucket_size: int = 16
    root: object = field(init=False, repr=False)

    def __post_init__(self):
        if (isinstance(self.bucket_size,bool) or not isinstance(self.bucket_size,(int,np.integer))
                or self.bucket_size < 1):
            raise ValueError("bucket_size must be positive integer")
        def build(rows):
            if not len(rows):
                return None
            lo = _readonly(self.mesh.left_cm[rows].min(axis=0))
            hi = _readonly(self.mesh.right_cm[rows].max(axis=0))
            if len(rows) <= self.bucket_size:
                return _Node(lo,hi,_readonly(rows))
            centers=self.mesh.centers_cm[rows]
            a = int(np.argmax(np.ptp(centers,axis=0)))
            order = np.argsort(centers[:,a],kind="stable")
            mid=len(rows)//2
            return _Node(lo,hi,None,build(rows[order[:mid]]),build(rows[order[mid:]]))
        object.__setattr__(self,"root",build(np.arange(self.mesh.nleaf,dtype=np.int64)))

    def box_rows(self, lo, hi):
        """Return candidate rows with strictly positive box overlap."""
        lo,hi=_box(lo,hi)
        stack=[self.root]; result=[]
        while stack:
            node=stack.pop()
            if node is None or np.any(node.hi<=lo) or np.any(node.lo>=hi):
                continue
            if node.rows is None:
                stack.extend((node.left,node.right))
            else:
                rows=node.rows
                inter=np.all((self.mesh.right_cm[rows]>lo)&(self.mesh.left_cm[rows]<hi),axis=1)
                result.extend(rows[inter].tolist())
        return np.asarray(sorted(result),dtype=np.int64)


@dataclass(frozen=True, eq=False)
class OverlapReceipt:
    """Sparse exact box intersections (source row, target row, cm^3)."""
    source: LeafMesh
    target: LeafMesh
    source_rows: np.ndarray
    target_rows: np.ndarray
    volume_cm3: np.ndarray
    source_covered_cm3: np.ndarray
    target_covered_cm3: np.ndarray

    def remap_density(self, values, *, supported=None):
        """Transport piecewise-constant nonnegative densities as extensive totals.

        Return known extensive contribution, known volume, unknown volume,
        and uncovered target volume separately. No implicit extrapolation or
        renormalization across missing support/vacuum.
        """
        from .amr_transfer import CellField
        f=CellField(self.source,values,supported)
        s,t,v=self.source_rows,self.target_rows,self.volume_cm3[:,None]
        known=np.zeros((self.target.nleaf,f.values.shape[1]))
        known_v=np.zeros_like(known)
        with np.errstate(over="ignore",invalid="ignore"):
            np.add.at(known,t,np.where(f.supported[s],f.values[s],0.)*v)
            np.add.at(known_v,t,f.supported[s]*v)
        if not np.isfinite(known).all() or not np.isfinite(known_v).all():
            raise ValueError("nonrepresentable remap")
        # Compute missing support directly (not by subtracting near-equal sums).
        unknown=np.zeros_like(known_v)
        np.add.at(unknown,t,(~f.supported[s])*v)
        uncovered=np.maximum(0,self.target.volume_cm3-self.target_covered_cm3)
        return dict(known_extensive=_readonly(known),known_volume_cm3=_readonly(known_v),
                    unknown_volume_cm3=_readonly(unknown),uncovered_volume_cm3=_readonly(uncovered))


def overlap_receipt(source, target, *, index=None):
    """Conservative sparse overlap, including different root lattices.

    Coverage is validated against both leaf volumes. Explicit holes are not
    normalized away. Uses BVH box queries, no all-pairs dense matrix.
    """
    if index is None:
        index=LeafIndex(source)
    if index.mesh is not source:
        raise ValueError("index/mesh identity mismatch")
    ss=[]; tt=[]; vv=[]
    for j,(lo,hi) in enumerate(zip(target.left_cm,target.right_cm)):
        rows=index.box_rows(lo,hi)
        if len(rows):
            v=np.prod(np.minimum(source.right_cm[rows],hi)-np.maximum(source.left_cm[rows],lo),axis=1)
            if np.any(v<=0) or not np.isfinite(v).all():
                raise ValueError("nonrepresentable overlap")
            ss.extend(rows.tolist());tt.extend([j]*len(rows));vv.extend(v.tolist())
    s=np.asarray(ss,np.int64);t=np.asarray(tt,np.int64);v=np.asarray(vv,float)
    sv=np.bincount(s,weights=v,minlength=source.nleaf)
    tv=np.bincount(t,weights=v,minlength=target.nleaf)
    for covered,full in ((sv,source.volume_cm3),(tv,target.volume_cm3)):
        if not np.isfinite(covered).all() or np.any(covered>full*(1+2e-12)):
            raise ValueError("overlap volume exceeds leaf volume")
    # A complete same-domain peer must cover every source/target leaf.
    if (np.array_equal(source.domain_left_cm,target.domain_left_cm) and
            np.array_equal(source.domain_right_cm,target.domain_right_cm)):
        if target.covered_finest_cells==target.finest_cells and not np.allclose(sv,source.volume_cm3,rtol=2e-12,atol=0):
            raise ValueError("complete target fails source volume closure")
        if source.covered_finest_cells==source.finest_cells and not np.allclose(tv,target.volume_cm3,rtol=2e-12,atol=0):
            raise ValueError("complete source fails target volume closure")
    return OverlapReceipt(source,target,*map(_readonly,(s,t,v,sv,tv)))

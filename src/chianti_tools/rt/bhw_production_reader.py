"""M12.8i.1: read only owned, accepted native BHW export chunks.

Stable global ID = zero-based member row within the SHA-256-bound immutable
snapshot; the original grid/local IDs travel with each row. Accepted F/G
catalog chunk boundaries are indivisible I/O ownership units. No global
hydro arrays, voxel averaging, rate solver, or population checkpoint writes.
"""
from dataclasses import dataclass
import operator
import math
import numpy as np

from . import bhw_prepare as f
from . import bhw_illumination as g
from .bhw_illumination_portable import independent_analytic, compare_bins, compare_numeric
from ..synth.readers import blackholeweather as reader
from ..synth.model import Composition


def _integer(x):
    f.require(not isinstance(x, (bool, np.bool_)), "integer expected")
    return operator.index(x)


@dataclass(frozen=True)
class Ownership:
    nrows: int
    chunk_size: int
    ranks: int

    def __post_init__(self):
        for v in (self.nrows, self.chunk_size, self.ranks):
            f.require(_integer(v) > 0, "positive ownership dimensions required")
        f.require(self.nrows <= np.iinfo(np.int64).max, "row ID overflow")

    @property
    def chunks(self):
        return (self.nrows + self.chunk_size - 1) // self.chunk_size

    def bounds(self, i):
        i = _integer(i)
        f.require(0 <= i < self.chunks, "invalid chunk ID")
        return i*self.chunk_size, min((i+1)*self.chunk_size, self.nrows)

    def owned(self, rank):
        rank = _integer(rank)
        f.require(0 <= rank < self.ranks, "invalid MPI rank")
        return range(rank, self.chunks, self.ranks)


def validate_catalogs(prepared, illuminated, ranks):
    f.require(prepared["schema"] == f.SCHEMA and illuminated["schema"] == g.SCHEMA,
              "F/G catalog schema")
    f.require(prepared["snapshot_sha256"] == illuminated["snapshot_sha256"] and
              g.catalog_digest(prepared) == illuminated["prepared_catalog_sha256"],
              "F/G snapshot or catalog identity")
    plan = Ownership(prepared["metadata"]["source_cell_count"], prepared["chunk_size"], ranks)
    f.require(prepared["geometry"]["cells"] == plan.nrows and
              len(prepared["records"]) == len(illuminated["records"]) == plan.chunks,
              "F/G catalog count")
    for i in range(plan.chunks):
        a, b = plan.bounds(i)
        for r in (prepared["records"][i], illuminated["records"][i]):
            f.require((r["start"], r["stop"]) == (a,b) and
                      sum(v["cells"] for v in r["bins"].values()) == b-a,
                      "F/G catalog gap, overlap or bin count")
    return plan


@dataclass
class NativeOwnedChunk:
    chunk_id: int
    rank: int
    global_ids: np.ndarray
    illuminated: object
    audit: dict

    def iter_candidates(self, batch_size):
        """Yield bounded batches of provisional G candidates, no rate-domain claim.

        Solver inputs are [hydro T, adopted nH, geometric dilution].
        Original native IDs, and global IDs, align with these rows.
        """
        batch_size = _integer(batch_size)
        f.require(batch_size > 0, "positive solver batch size required")
        q = self.illuminated
        p = q.prepared
        rows = p.cells.members
        for lo in range(0, len(self.global_ids), batch_size):
            hi = min(lo+batch_size, len(self.global_ids))
            ix = np.flatnonzero(q.flags[lo:hi] == 0)+lo
            if len(ix):
                yield dict(global_ids=self.global_ids[ix], grid_id=rows["grid_id"][ix],
                           local_cell_id=rows["local_cell_id"][ix], level=rows["level"][ix],
                           states=np.column_stack((p.cells.temperature[ix],
                                p.hydrogen_density_adopted[ix], q.geometric_dilution_cm2_inv[ix])))


def iter_owned_native(snapshot, prepared, illuminated, *, rank, ranks,
                      allow_portable=False):
    """Direct HDF5 hyperslabs for this rank only.

    Caller must authenticate catalogs and snapshot bytes once collectively
    before entry (and recheck snapshot at completion). Each owned chunk is
    validated with exact F row/flag digest and G strict or explicit portable
    policy. Exhaust all rank streams and call audit_coverage to close.
    """
    plan = validate_catalogs(prepared, illuminated, ranks)
    owned = plan.owned(rank)
    comp = Composition({int(z): a for z,a in prepared["composition"]["abundances"].items()})
    f.require(f.composition_info(comp) == prepared["composition"], "F composition identity")
    source = g.CentralAGN.from_descriptor(illuminated["source"])
    f.require(f.json_sha(source.descriptor()) == illuminated["source_sha256"], "G source identity")
    moments = source.moments()
    with reader._h5py().File(snapshot, "r") as handle:
        meta = reader._header(handle)
        f.require(f.json_sha(meta) == prepared["metadata_sha256"], "F metadata identity")
        table = handle["members"]
        for i in owned:
            a,b = plan.bounds(i)
            rows = table[a:b]
            reader._validate(rows, meta)
            p = f.prepare_chunk(reader._as_cells(rows, meta, snapshot), comp, a,
                        allow_composition_mismatch=prepared["allow_composition_mismatch"])
            f.require(f.chunk_record(p) == prepared["records"][i], "F exact chunk identity")
            q = g.illuminate(p, source, moments=moments)
            r = g.record(q)
            old = illuminated["records"][i]
            exact = r == old
            f.require(exact or allow_portable, "G chunk mismatch; explicit portable audit required")
            partition = compare_bins(r["bins"], old["bins"], "owned chunk")
            analytic = independent_analytic(q, source, moments, reject_ambiguous=not exact)
            ranges = {}
            for name,mask in (("source_defined", q.source_defined),
                              ("provisional_candidate", q.provisional_candidate)):
                if mask.any():
                    ranges[name] = {k:[float(getattr(q,k)[mask].min()),
                                       float(getattr(q,k)[mask].max())] for k in g.FIELDS}
            audit = dict(chunk=i,rank=rank,start=a,stop=b,rows_sha256=prepared["records"][i]["rows_sha256"],
                         original_field_sha256=old["field_sha256"],field_sha256=r["field_sha256"],
                         record_equal=exact,partition_error=partition,analytic_errors=analytic,
                         bins=r["bins"],ranges=ranges)
            yield NativeOwnedChunk(i, rank, np.arange(a,b,dtype=np.int64), q, audit)


def audit_coverage(plan, reports, prepared, illuminated, *, require_fields=True):
    """Audit exact ownership and interval coverage; O(number of chunks), not O(cells)."""
    f.require(len(reports)==plan.chunks, "missing or duplicate chunk reports")
    seen=set()
    totals={}
    ranges={}
    for r in reports:
        i=_integer(r["chunk"]); a,b=plan.bounds(i)
        f.require(i not in seen and r["rank"] == i % plan.ranks and
                  (r["start"],r["stop"]) == (a,b), "duplicate, foreign or malformed ownership")
        seen.add(i)
        f.require(r["rows_sha256"]==prepared["records"][i]["rows_sha256"], "row proof mismatch")
        expected=illuminated["records"][i]
        compare_bins(r["bins"],expected["bins"],"coverage chunk")
        if require_fields:
            f.require(r["original_field_sha256"]==expected["field_sha256"],"G original hash")
            for name,fields in r["ranges"].items():
                for k,(lo,hi) in fields.items():
                    prev=ranges.setdefault(name,{}).get(k,[lo,hi])
                    ranges[name][k]=[min(prev[0],lo),max(prev[1],hi)]
        for k,v in r["bins"].items():
            totals.setdefault(k,[]).append(v)
    f.require(len(seen)==plan.chunks,"incomplete ownership")
    bins={k:dict(cells=sum(x["cells"] for x in vals),
                 mass_g=math.fsum(x["mass_g"] for x in vals),
                 volume_cm3=math.fsum(x["volume_cm3"] for x in vals)) for k,vals in totals.items()}
    compare_bins(bins, illuminated["flag_bins"], "global partition")
    f.require(sum(v["cells"] for v in bins.values())==plan.nrows,"global count")
    if require_fields:
        expected=illuminated["ranges"]
        # An entirely empty category may be present as {} in the reference.
        f.require(set(ranges).issubset(expected),"unexpected range category")
        ranges={k:ranges.get(k,{}) for k in expected}
        f.require(set(ranges)==set(expected),"range categories")
        for name,fields in expected.items():
            f.require(set(ranges[name])==set(fields),"range fields")
            for k,v in fields.items():
                compare_numeric(ranges[name][k],v,"global "+name+" "+k)
    return dict(cells=plan.nrows,chunks=plan.chunks,coverage_complete=True,
                eligible_cells=bins.get("0",{}).get("cells",0),bins=bins,ranges=ranges,
                actual_rows_read=bool(require_fields),
                record_mismatch_count=sum(not r.get("record_equal",False) for r in reports) if require_fields else None)


def catalog_only_reports(plan, prepared, illuminated, rank):
    """Offline ownership plan, explicitly no HDF5 read or new physical evidence."""
    for i in plan.owned(rank):
        a,b=plan.bounds(i)
        yield dict(chunk=i,rank=rank,start=a,stop=b,rows_sha256=prepared["records"][i]["rows_sha256"],
                   bins=illuminated["records"][i]["bins"])

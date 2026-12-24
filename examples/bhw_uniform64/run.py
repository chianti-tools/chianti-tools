#!/usr/bin/env python3
"""Optically thin BHW Uniform64 PIE+CIE MPI example.

New output only; do not point --out-dir at historical frozen checkpoints.
The direct input builder needs no historical qualification archive.
"""
import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
from types import SimpleNamespace
import traceback

# Set thread limits before NumPy is imported; eight MPI ranks, one thread each.
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    if os.environ.get(var, "1") != "1":
        raise RuntimeError(f"{var} must be 1 for MPI example")
    os.environ[var] = "1"
os.environ["OMP_DYNAMIC"] = "FALSE"
os.environ.setdefault("CHIANTI_TOOLS_NO_PROMPT", "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
from mpi4py import MPI
from scipy.sparse import csr_matrix
from prepare_inputs import manifest, verify_inputs, sha, ADVANCED_FILES
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.rt.bhw_coarsen import Domain, dense, PC, V, M, PX, PZ, V2
from chianti_tools.rt.bhw_illumination_portable import iter_portable_illumination
from chianti_tools.rt.bhw_production_reader import iter_owned_native, validate_catalogs, audit_coverage
from chianti_tools.rt import bhw_uniform_population as up
from chianti_tools.rt import bhw_velocity_profiles as velocity, bhw_ppv as ppv
from chianti_tools.rt.bhw_pie import FactorizedRadiation, empty_population
from chianti_tools.rt.bhw_pie_h4 import solve_batch_h4
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.charge_exchange import ChargeExchangeFits
from chianti_tools.rt.fs10 import FS10Deposition
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.coupled import reaction_residual
from chianti_tools.rt.bhw_hot_cie import HotCIE
from chianti_tools.rt.bhw_pie_emission import CollisionalGroup, DEFAULT_LINES
from chianti_tools.rt.bhw_hybrid_emission import D2Lines, maps
from chianti_tools.rt.bhw_hybrid_refresh import RefreshModel
from chianti_tools.rt import bhw_hydrogenic_emission as h, hydrogenic_coefficients as hc
from chianti_tools.rt.bhw_plotting import plot_hybrid_maps, plot_ppv_moments, plot_velocity_profiles
from chianti_tools.synth.model import _WEIGHTS

N = 64
BATCH = 128
PHASES = ("warm_PIE", "hot_CIE")
# cold, hot outside table, and nuclear exclusions remain in denominator.
PARTITION = ("warm_candidate", "cold_unmodeled", "hot_1e8_1e10",
             "above_hot_limit", "nuclear_excluded")
SCOPE = ("Optically thin, fixed hydro temperature, disjoint coarse warm PIE and native "
         "tabulated low-density hot CIE; selected known contributions only; not spatially "
         "converged, not complete spectra, no attenuation, opacity, NEI or thermal balance. "
         "RR/impact and sampled-interpolation support retained; approximate hot-capped "
         "and residual additions excluded; Newtonian |v| and sigma < 0.05c; no subgrid broadening.")


def read_json(path):
    return json.loads(Path(path).read_text())


def arrays(path):
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def close(a, b, label, rtol=2e-8):
    require(np.allclose(a, b, rtol=rtol, atol=0), label)


def save_checkpoint(path, data, identity, source):
    """Immutable payload + receipt, fail closed on orphan or corruption."""
    rec = path.with_suffix(".json")
    require(not path.exists() and not rec.exists(), f"existing checkpoint: {path}")
    up.atomic(path, lambda f: np.savez_compressed(f, **data))
    up.write_json(rec, dict(run=identity, source=source, sha256=sha(path)))


def has_checkpoint(path):
    a, b = path.exists(), path.with_suffix(".json").exists()
    require(a == b and not path.with_name(path.name+".tmp").exists(),
            f"orphan checkpoint: {path}; inspect before recovery")
    return a


def load_checkpoint(path, identity, source):
    require(has_checkpoint(path), f"missing checkpoint: {path}")
    require(read_json(path.with_suffix(".json")) ==
            dict(run=identity, source=source, sha256=sha(path)), f"receipt mismatch: {path}")
    return arrays(path)


def rates(inputs, atomic):
    report = read_json(inputs/"rate_report.json")
    lay = IonLayout(tuple(report["layout"]["atomic_numbers"]))
    ab = np.array(report["layout"]["abundance_per_H"])
    z = arrays(inputs/"electron_rates.npz")
    require(len(z["temperature_K"]) == 801, "expected accepted 801-node rate table")
    rt = ElectronRateTable(lay, z["temperature_K"], z["collisional"], z["rr"], z["dr"],
                           "reference 801-node table", z["total"])
    prov = report["radiation"]["4096"]
    policy = prov["secondary_policy"]
    dep = FS10Deposition(atomic/"sec", high_energy=policy["high_energy"],
                         ionized_outside=policy["ionized_outside"],
                         reference_helium_per_H=policy["target_reference_helium_per_H"])
    require(np.array_equal(dep.ionized_fraction, policy["x_nodes"]), "FS10 nodes")
    z = arrays(inputs/"radiation.npz")
    rad = FactorizedRadiation(lay, z["adjacent"], tuple(map(tuple,z["jumps"].tolist())),
                             z["jump"], z["secondary_channels"], dep,
                             z["missing_absorption"], z["total_absorption"], prov)
    cx = ChargeExchangeFits(atomic/"cx/CHXDAT.txt")
    require(cx.sha256 == report["cx_sha256"], "CX identity")
    return SimpleNamespace(lay=lay, ab=ab, rt=rt, rad=rad, cx=cx)


def independent(b, states, x):
    up.validate(x, states, b.lay, b.ab)
    if not len(states):
        return
    t, nh, d = states.T
    c, r = b.rt.evaluate_balance(t)
    g, j = b.rad.rates(d)
    keys, k, _, _ = b.cx.evaluate(b.lay, t, outside="zero", invalid="zero", return_diagnostics=True)
    state = PlasmaState(b.lay, t, nh, b.ab, x.fractions)
    residual = reaction_residual(state, x.electron_density, c, r,
                                 g+b.rad.secondary(state,d), b.rad.jumps, j, keys, k)
    require(np.max(residual) <= 1e-9, "independent stationary residual")


class Lines:
    """Exactly the nine legacy lines, benchmarked/finite-model hydrogenic
    RR/impact and refreshed X-ray contributions, no ceiling sensitivity."""
    def __init__(self, inputs, chianti, b):
        ref = manifest()
        self.b = b
        require((chianti/"VERSION").read_text().strip()=="11.0.2", "CHIANTI 11.0.2 required")
        self.cie = HotCIE(chianti/"ioneq/chianti.ioneq", b.lay, b.ab)
        require(self.cie.sha256 == ref["cie_sha256"], "original CIE table")
        grouped = {}
        for i, spec in enumerate(DEFAULT_LINES):
            grouped.setdefault((spec[1],spec[3]), []).append((i,spec))
        self.groups = []
        expected = ref["legacy_line_provenance"]
        for group in grouped.values():
            inds, specs = zip(*group)
            op = CollisionalGroup(chianti, specs)
            require(all(expected[i] == p for i,p in zip(inds,op.provenance)), "legacy line atomic identity")
            self.groups.append((inds,op))
        self.names = [s[0] for s in DEFAULT_LINES]
        self.z = [op.z for i in range(9) for inds,op in self.groups if i in inds]
        self.advanced = all((inputs/name).is_file() for name in ADVANCED_FILES)
        require(self.advanced,"all 33 regenerated selected-line inputs are required")
        d2 = D2Lines(read_json(inputs/"xray_inventory.json"),ref["xray_inventory_validation"])
        self.refresh = RefreshModel(d2,read_json(inputs/"xray_coefficients.json"),read_json(inputs/"high_rr.json"))
        self.table = hc.load(inputs/"hydrogenic",sha(inputs/"hydrogenic/manifest.json"))
        self.ext = read_json(inputs/"hydrogenic_extension.json")["series"]
        self.names = [s[0] for s in DEFAULT_LINES]+[s[0] for s in h.LINES]+self.refresh.xnames
        self.z = [op.z for i in range(9) for inds,op in self.groups if i in inds]+[s[1] for s in h.LINES]+[z for _,m,z,_,_ in d2.ions for _ in range(m)]
        require(len(self.names)==len(self.z)==33, "selected line identity")

    def evaluate(self, t, nh, ne, f, vol, hot):
        b = self.b
        p = np.zeros((len(t),9)); s = np.zeros(p.shape,np.uint8)
        if len(t):
            for inds,op in self.groups:
                ni = nh*b.ab[b.lay.atomic_numbers.index(op.z)]*f[:,b.lay.stage_index(op.z,op.q)]
                w, st, diag = op.evaluate(t,ne,ni)
                require(diag["max_scalar_population_abs"]<=1e-9 and diag["max_level_residual"]<=1e-9,
                        "level solution diagnostics")
                if hot:
                    outside=(t<op.bounds[0])|(t>op.bounds[1])
                    st[outside]=2
                p[:,inds] = np.where(st==1,w,0)*vol[:,None]
                s[:,inds] = st
        args = (t,nh,ne,f,vol,b.lay,b.ab)
        rr,rs = h.synthesize(*args,self.table,self.ext,allow_finite_model=True)
        rr = np.where(rs>0,rr,0)*vol[:,None,None]
        xp,xs = self.refresh.power(*args)
        require(not np.any((rs[:,:,0]>0)&(xs[:,18:]>0)), "RR supports overlap")
        # Keep the RR extension separately so C7/C8 and high-T provenance never collapse.
        powers = np.concatenate([p,rr.sum(-1)+xp[:,18:],xp[:,:18]],axis=1)
        supported = np.concatenate([s==1,(rs>0).any(-1)|(xs[:,18:]>0),xs[:,:18]>0],axis=1)
        require(np.isfinite(powers).all() and (powers>=0).all() and not np.any(powers[~supported]),
                "known contribution validity")
        return dict(power=powers,known=supported,legacy_status=s,hydrogenic_power=rr,
                    hydrogenic_status=rs,high_rr_power=xp[:,18:],high_rr_status=xs[:,18:],
                    xray_status=xs[:,:18])


def domain_from(f,g):
    d=f["geometry"]; s=g["source"]
    return Domain(d["domain_left_cm"],d["domain_right_cm"],np.array(s["position_pc"])*PC,
                  s["inner_radius_pc"]*PC,f["composition"]["mass_per_hydrogen_g"],
                  f["metadata"]["assumptions"]["gamma"])


def prepare_grid(a, out, f, g, dom, identity, b):
    path=out/"uniform-64.npz"
    receipt=out/"grid.json"
    if path.exists() or receipt.exists():
        r=read_json(receipt)
        require(r["run"]==identity and r["sha256"]==sha(path),"grid receipt")
    else:
        # Accepted H2 summation order: native -> Uniform128 -> Uniform64.
        # Not a new adaptive refinement or independent native PIE solve.
        u=dense(128); audit={}
        for q in iter_portable_illumination(a.snapshot,f,g,audit,allow_portable=a.allow_portable):
            u.add_chunk(q,dom)
        u.validate(dom); grid=u.merge_into(dense(N)); grid.validate(dom)
        summary=grid.summary(dom)
        require(summary["native_cells"]==20447232 and summary["coarse_trial_bins"]==259244,
                "reference Uniform64 count")
        for k in ("all_moments","eligible_moments"):
            x,y=np.array(summary[k]),np.array(u.summary(dom)[k])
            scale=np.maximum(np.abs(x),np.abs(y))
            scale[PX:PZ+1]=np.sqrt(x[M]*x[V2])
            require(np.all(np.abs(x-y)<=2e-10*scale),"128-to-64 moment closure")
        grid.save(path,dom)
        r=dict(run=identity,file=path.name,sha256=sha(path),bytes=path.stat().st_size,summary=summary,
               portable_authorized=a.allow_portable,illumination_audit=audit)
        up.write_json(receipt,r)
    # Staged mmap arrays: prevent each rank retaining full zipped grid.
    stage=out/"grid_arrays"
    if not stage.exists():
        stage.mkdir();up.stage(path,r,stage)
    else:
        # Re-verify staging against the immutable source, not just path existence.
        import zipfile,hashlib
        with zipfile.ZipFile(path) as z:
            for k in ("n",)+up.KEYS:
                with z.open(k+".npy") as s:
                    d=hashlib.sha256()
                    for block in iter(lambda: s.read(1024*1024), b""):
                        d.update(block)
                    require(d.hexdigest()==sha(stage/(k+".npy")),"staged grid changed")
    grid=up.UniformGrid(stage,r,dom,b.rt.temperature_K[0],b.rt.temperature_K[-1],BATCH)
    report=grid.audit(r)
    require(report["rate_supported_bins"]==259244 and grid.chunks==2048,"reference warm solve coverage")
    return r


def warm_population(a, out, grid, b, run, comm):
    root=out/"warm_population"; ident=dict(run=run,kind="warm_PIE")
    for i in range(comm.rank,grid.chunks,comm.size):
        inputs,_,_=grid.read(i); states=inputs["states"]
        path,rec=up.paths(root,i)
        if not path.exists() and not rec.exists():
            t,nh,d=states.T
            x=(solve_batch_h4(b.rt,t,nh,b.ab,d,b.rad,b.cx,threads=1,library=a.library,
                              schedule="dynamic") if len(t) else empty_population(b.lay))
            independent(b,states,x);up.commit(root,i,inputs,ident,x)
        x=up.read(root,i,inputs,ident);independent(b,states,x)
    comm.Barrier()
    if comm.rank==0:
        require(up.inventory(root,grid.chunks)==list(range(grid.chunks)),"warm checkpoint inventory")


def native_population(a,out,f,g,dom,b,model,run,comm,central):
    reports=[]
    for owned in iter_owned_native(a.snapshot,f,g,rank=comm.rank,ranks=comm.size,allow_portable=a.allow_portable):
        q=owned.illuminated; p=q.prepared; c=p.cells; t=c.temperature
        ids=dom.row_ids(c.members["source_center_cm"],c.members["source_width_cm"],N)
        codes=np.where(t<1e4,1,np.where(t<=1e8,0,np.where(t<=1e10,2,3))).astype(np.uint8)
        codes[central[ids]]=4
        require(np.array_equal(codes==0,(q.flags==0)&~central[ids]),"warm/native disjoint partition")
        v=c.cell_volume; mass=c.mass_density*v
        good=(codes==2)&model.cie.support(t)
        path=out/"hot_population"/f"chunk-{owned.chunk_id:06d}.npz"
        source=owned.audit["rows_sha256"]
        if not has_checkpoint(path):
            frac,ne=model.cie.evaluate(t[good],p.hydrogen_density_adopted[good])
            # Compact phase totals by coarse bin, for full-volume partition closure.
            ii=ids*len(PARTITION)+codes
            # Sparse unique occupied bin/phase, no multi-GB zero arrays on disk.
            occupied,inv=np.unique(ii,return_inverse=True)
            data=dict(native_row=owned.global_ids[good],ids=ids[good],t=t[good],
                      nh=p.hydrogen_density_adopted[good],ne=ne,fractions=frac,vol=v[good],
                      vel=c.members["velocity_km_s"][good],partition_id=occupied,
                      partition_count=np.bincount(inv),partition_vol=np.bincount(inv,weights=v),
                      partition_mass=np.bincount(inv,weights=mass))
            save_checkpoint(path,data,run,source)
        z=load_checkpoint(path,run,source)
        require(np.array_equal(z["native_row"],owned.global_ids[good]) and
                np.array_equal(z["ids"],ids[good]),"native checkpoint row identity")
        for key,value in (("t",t[good]),("nh",p.hydrogen_density_adopted[good]),("vol",v[good]),
                          ("vel",c.members["velocity_km_s"][good])):
            require(np.array_equal(z[key],value),"native checkpoint hydro identity")
        frac=z["fractions"];ne=z["ne"]
        require(np.isfinite(frac).all() and (frac>=0).all(),"hot checkpoint fractions")
        for l,u in zip(b.lay.offsets[:-1],b.lay.offsets[1:]):
            require(np.allclose(frac[:,l:u].sum(1),1,rtol=0,atol=2e-14),"hot checkpoint normalization")
        close(ne,z["nh"]*(frac@model.cie.weights),"native CIE electron closure",rtol=2e-14)
        reports.append(owned.audit)
    rr=comm.gather(reports,root=0)
    if comm.rank==0:
        record=audit_coverage(validate_catalogs(f,g,comm.size),[x for r in rr for x in r],f,g)
        audit_path=out/"native_audit.json"
        if not audit_path.exists():up.write_json(audit_path,record)
        else:require(read_json(audit_path)==record,"native coverage audit changed")
        require(up.inventory(out/"hot_population",len(g["records"]))==list(range(len(g["records"]))),"hot checkpoint inventory")


def emission(out,grid,model,f,g,run,comm):
    ident=dict(run=run,kind="warm_PIE")
    with np.load(out/"uniform-64.npz",allow_pickle=False) as d:
        vgrid=d["velocity_cm_s"]
    warm=out/"warm_emitters"; hot=out/"hot_emitters"
    for i in range(comm.rank,grid.chunks,comm.size):
        inp,_,_=grid.read(i); path,_=up.paths(out/"warm_population",i)
        x=up.read(path.parent,i,inp,ident)
        ix=inp["solve_flags"]==0; ids=inp["solved_ids"]; t,nh,_=inp["states"].T
        vol=inp["eligible_volume_cm3"][ix]
        dest=warm/path.name; source=sha(path)
        if not has_checkpoint(dest):
            z=model.evaluate(t,nh,x.electron_density,x.fractions,vol,False)
            save_checkpoint(dest,dict(ids=ids,t=t,vol=vol,vel=vgrid[ids]/1e5,**z),run,source)
        load_checkpoint(dest,run,source)
    for i in range(comm.rank,len(g["records"]),comm.size):
        path=out/"hot_population"/f"chunk-{i:06d}.npz"
        z=load_checkpoint(path,run,f["records"][i]["rows_sha256"])
        dest=hot/path.name
        if not has_checkpoint(dest):
            res=model.evaluate(z["t"],z["nh"],z["ne"],z["fractions"],z["vol"],True)
            save_checkpoint(dest,dict(**{k:z[k] for k in ("ids","t","vol","vel")},**res),run,sha(path))
        load_checkpoint(dest,run,sha(path))
    comm.Barrier()
    if comm.rank==0:
        for folder,count in (("warm_emitters",grid.chunks),("hot_emitters",len(g["records"]))):
            require(up.inventory(out/folder,count)==list(range(count)),"emission checkpoint inventory")


def collect_emitters(out, f, g, run, grid, model, inputs):
    """Read-only populations and component-resolved emitter checkpoint receipts."""
    fields=("ids","t","vol","vel","power","known")
    parts=[[],[]]; partition_count=np.zeros((N**3,5),np.int64)
    partition_vol=np.zeros((N**3,5));partition_mass=np.zeros_like(partition_vol)
    ledger={}
    def add(phase,name,component,policy,p,v):
        key=(phase,name,component,policy)
        ledger[key]=ledger.get(key,np.zeros(2))+[p.sum(),v.sum()]
    for phase,limit in enumerate((grid.chunks,len(g["records"]))):
        for i in range(limit):
            label=("warm","hot")[phase]
            path=out/(label+"_population")/f"chunk-{i:06d}.npz"
            dest=out/(label+"_emitters")/path.name
            z=load_checkpoint(dest,run,sha(path))
            parts[phase].append({k:z[k] for k in fields})
            ph=PHASES[phase];vol=z["vol"]
            for j,name in enumerate(model.names[:9]):
                add(ph,name,"legacy_excitation","baseline_scoped",z["power"][:,j],vol*(z["legacy_status"][:,j]==1))
            for j,name in enumerate(model.names[9:15]):
                add(ph,name,"RR","baseline_scoped",z["hydrogenic_power"][:,j,0]+z["high_rr_power"][:,j],
                    vol*((z["hydrogenic_status"][:,j,0]>0)|(z["high_rr_status"][:,j]>0)))
                add(ph,name,"impact","baseline_scoped",z["hydrogenic_power"][:,j,1],vol*(z["hydrogenic_status"][:,j,1]>0))
            for j,name in enumerate(model.names[15:]):
                for code,policy in ((1,"direct_node"),(2,"sampled_interpolation")):
                    mask=z["xray_status"][:,j]==code
                    add(ph,name,"finite_ion_excitation",policy,z["power"][:,15+j]*mask,vol*mask)
            if phase==1:
                pop=load_checkpoint(path,run,f["records"][i]["rows_sha256"])
                ii=pop["partition_id"]
                for dst,key in ((partition_count,"partition_count"),(partition_vol,"partition_vol"),
                                (partition_mass,"partition_mass")):
                    np.add.at(dst.ravel(),ii,pop[key])
    if (inputs/"line_reference.csv").is_file():
        refs={}
        with (inputs/"line_reference.csv").open(newline="") as stream:
            for row in csv.DictReader(stream):
                if row["policy"] in ("hot_capped","residual_approx") or row["line"] not in model.names:
                    continue
                key=tuple(row[x] for x in ("phase","line","component","policy"))
                require(key not in refs,"duplicate reference component")
                refs[key]=[float(row["power_erg_s"]),float(row["supported_volume_cm3"])]
        require(set(refs)==set(ledger),"component ledger inventory")
        for key in refs:
            close(ledger[key],refs[key],"accepted component power/volume "+str(key))
    ledger_path=out/"component_ledger.json"
    record=[dict(phase=k[0],line=k[1],component=k[2],policy=k[3],power_erg_s=v[0],
                 supported_volume_cm3=v[1]) for k,v in sorted(ledger.items())]
    if not ledger_path.exists():
        up.write_json(ledger_path,record)
    else:
        require(read_json(ledger_path)==record,"component ledger changed")
    data=[{k:np.concatenate([p[k] for p in part],axis=0) for k in fields} for part in parts]
    require([len(p["ids"]) for p in data]==[259244,304575],"reference phase counts")
    u=arrays(out/"uniform-64.npz")
    require(np.array_equal(partition_count.sum(1),u["native_count"]),"phase partition counts")
    close(partition_vol.sum(1),u["total_moments"][:,V],"phase volume closure")
    close(partition_mass.sum(1),u["total_moments"][:,M],"phase mass closure")
    close(np.bincount(data[0]["ids"],weights=data[0]["vol"],minlength=N**3),partition_vol[:,0],"warm phase volume")
    cv=np.bincount(data[1]["ids"],weights=data[1]["vol"],minlength=N**3)
    require(np.all(cv<=partition_vol[:,2]*(1+2e-8)),"hot CIE volume support")
    dest=out/"emitter_index.npz"
    if not has_checkpoint(dest):
        save_checkpoint(dest,dict(partition_count=partition_count,partition_volume_cm3=partition_vol,
                                  partition_mass_g=partition_mass,phase_names=PARTITION,hot_CIE_volume_cm3=cv,
                                  **{f"{p}_{k}":z[k] for p,z in zip(PHASES,data) for k in fields}),
                        run,"all committed emitter checkpoints")
    index=load_checkpoint(dest,run,"all committed emitter checkpoints")
    for phase,z in zip(PHASES,data):
        for k,v in z.items():
            require(np.array_equal(index[f"{phase}_{k}"],v),"emitter index mismatch")
    return index


def line_products(out, emit, name, j, mass, spatial, edges, run, n=N, ref=None, emitter_sha="emitter_index"):
    """One MPI task per selected line, all three Cartesian axes."""
    parts=[]
    for phase in PHASES:
        p={k:emit[f"{phase}_{k}"] for k in ("ids","t","vol","vel","power","known")}
        p["power"]=p["power"][:,j];p["known"]=p["known"][:,j]
        p["sigma"]=velocity.thermal_sigma(p["t"],mass)
        p["ok"]=(np.linalg.norm(p["vel"],axis=1)<.05*velocity.C_KM_S)&(p["sigma"]<.05*velocity.C_KM_S)
        parts.append(p)
    bc=lambda p,w:np.bincount(p["ids"],weights=w,minlength=n**3)
    power=np.stack([bc(p,p["power"]) for p in parts])
    known=np.stack([bc(p,p["vol"]*p["known"]) for p in parts])
    fullpower=power.sum(1)
    excluded=np.array([p["power"][~p["ok"]].sum() for p in parts])
    map_path=out/"maps"/(name+".npz")
    map_data=dict(power_erg_s=power,known_volume_cm3=known,phase_names=PHASES,
                  line=name,edges_cm=spatial)
    m=maps(power.sum(0),known.sum(0),spatial,n//2)
    map_data.update({f"{ax}_{k}":v for ax,mp in m.items() for k,v in mp.items()})
    if not has_checkpoint(map_path):
        save_checkpoint(map_path,map_data,run,emitter_sha)
    else:
        load_checkpoint(map_path,run,emitter_sha)
    bulk=np.zeros((2,3,len(edges)-1));thermal=np.zeros_like(bulk)
    tails=np.zeros((2,3,2,2))
    for ax,los in enumerate("xyz"):
        ij=[k for k in range(3) if k!=ax]
        area=(np.diff(spatial[ij[0]])[:,None]*np.diff(spatial[ij[1]])[None,:]).ravel()
        geom=area*(spatial[ax,-1]-spatial[ax,0])
        results=[];phasevol=[];knownvol=[];kinvol=[];excludedmap=[];projected=[]
        for ip,p in enumerate(parts):
            pixel=ppv.pixel_ids(p["ids"],n,ax);ok=p["ok"]
            z=ppv.deposit(pixel[ok],p["vel"][ok,ax],p["sigma"][ok],p["power"][ok],edges,n*n)
            bcp=lambda w:np.bincount(pixel,weights=w,minlength=n*n)
            phasevol.append(bcp(p["vol"]));knownvol.append(bcp(p["vol"]*p["known"]))
            kinvol.append(bcp(p["vol"]*p["known"]*ok));excludedmap.append(bcp(p["power"]*~ok))
            projected.append(bcp(p["power"]))
            close(z["raw_moments"][0]+excludedmap[-1],projected[-1],"pixel profile closure")
            direct=velocity.profile(p["vel"][ok,ax],p["sigma"][ok],p["power"][ok],edges)
            for k,kind in enumerate(("bulk","thermal")):
                v=z[kind].sum(0); tail=z[kind+"_tails"].sum(0)
                require(np.abs(v-direct[kind]).sum()<=2e-8*max(direct["total_erg_s"],1e-300),"direct profile PPV marginal")
                close(tail,direct[kind+"_tails"],"direct profile tails")
                (bulk if k==0 else thermal)[ip,ax]=v
                tails[ip,ax,k]=tail
                if ref is not None:
                    old=ref[kind+"_bin_power_erg_s"][ip,ax,j]
                    require(np.abs(v-old).sum()<=2e-8*max(old.sum(),1e-300),
                            f"accepted velocity marginal: {name}/{los}/{ip}/{kind}")
                    close(tail,ref["window_tails_erg_s"][ip,ax,j,k],"accepted window tail")
            results.append(z)
        phasevol,knownvol,kinvol,excludedmap,projected=map(np.array,(phasevol,knownvol,kinvol,excludedmap,projected))
        require(np.all(kinvol<=knownvol*(1+2e-8)) and np.all(knownvol<=phasevol*(1+2e-8))
                and np.all(phasevol.sum(0)<=geom*(1+2e-8)),"coverage partition")
        raw=np.stack([z["raw_moments"] for z in results])
        raw=np.concatenate([raw,raw.sum(0,keepdims=True)])
        analytic=np.stack([ppv.moments(r) for r in raw]).reshape(3,5,n,n)
        cube=dict(line=name,los_axis=los,sky_axes=np.array(list("xyz"))[ij],
                  spatial_edges_cm=spatial[ij],velocity_edges_km_s=edges,
                  phase_names=PHASES,shape=np.array([2,n,n,len(edges)-1]))
        channel=[];window=[];marginal=[];tailmap=[]
        for kind in ("bulk","thermal"):
            c=[z[kind] for z in results]
            channel.append(np.stack([ppv.channel_moments(x,edges) for x in (c[0],c[1],c[0]+c[1])]))
            window.append(np.stack([v.sum(-1) for v in c]))
            marginal.append(np.stack([v.sum(0) for v in c]))
            tailmap.append(np.stack([z[kind+"_tails"] for z in results]))
            for k,v in enumerate(c):
                csr=csr_matrix(v);prefix=kind+"_"+PHASES[k]
                cube.update({prefix+"_data":csr.data,prefix+"_indices":csr.indices,prefix+"_indptr":csr.indptr})
        cp=out/"cubes"/f"{name}_{los}.npz"
        mp=out/"moments"/f"{name}_{los}_moments.npz"
        if not has_checkpoint(cp):
            save_checkpoint(cp,cube,run,emitter_sha)
        else:
            load_checkpoint(cp,run,emitter_sha)
        for k,kind in enumerate(("bulk","thermal")):
            for ip,phase in enumerate(PHASES):
                require(np.array_equal(ppv.load_cube(cp,phase,kind).reshape(n*n,-1),results[ip][kind]),"CSR roundtrip")
        intensity=np.where(kinvol.sum(0)>0,analytic[2,0].ravel()/(4*np.pi*area),np.nan).reshape(n,n)
        moment=dict(analytic_moments=analytic,raw_moments=raw.reshape(3,4,n,n),
                    channel_moments=np.array(channel).reshape(2,3,3,n,n),
                    known_volume_cm3=knownvol.reshape(2,n,n),
                    kinematic_known_volume_cm3=kinvol.reshape(2,n,n),
                    phase_volume_cm3=phasevol.reshape(2,n,n),
                    known_geometric_fraction=(knownvol/geom).reshape(2,n,n),
                    kinematic_geometric_fraction=(kinvol/geom).reshape(2,n,n),
                    geometric_volume_cm3=geom.reshape(n,n),pixel_area_cm2=area.reshape(n,n),
                    frozen_line_power_erg_s=projected.reshape(2,n,n),
                    kinematic_unprofiled_power_erg_s=excludedmap.reshape(2,n,n),
                    window_power_erg_s=np.array(window).reshape(2,2,n,n),
                    window_tails_erg_s=np.array(tailmap).reshape(2,2,n,n,2),
                    spectral_marginals_erg_s=np.array(marginal),
                    analytic_surface_brightness_erg_s_cm2_sr=intensity,
                    thermal_surface_brightness_erg_s_cm2_sr=np.where(
                        kinvol.sum(0)>0,np.array(window)[1].sum(0)/(4*np.pi*area),np.nan).reshape(n,n))
        if not has_checkpoint(mp):
            save_checkpoint(mp,moment,run,emitter_sha)
        else:
            load_checkpoint(mp,run,emitter_sha)
    for k,c in enumerate((bulk,thermal)):
        close(c.sum(-1)+tails[:,:,k].sum(-1)+excluded[:,None],
              np.broadcast_to(fullpower[:,None],(2,3)),"full line luminosity closure")
    if ref is not None:
        close(fullpower,ref["baseline_power_erg_s"][:,j],"accepted line power")
        close(excluded,ref["kinematic_unprofiled_erg_s"][:,j],"accepted excluded power")
    dest=out/"profiles"/f"{name}.npz"
    data=dict(bulk=bulk,thermal=thermal,tails=tails,excluded=excluded,baseline=fullpower)
    if not has_checkpoint(dest):
        save_checkpoint(dest,data,run,emitter_sha)
    else:
        load_checkpoint(dest,run,emitter_sha)
    return m


def plot_missing(fn, stem, formats, *args, **kwargs):
    todo=tuple(f for f in formats if not Path(str(stem)+"."+f).exists())
    if todo:
        fn(*args,stem,formats=todo,**kwargs)


def finalize_profiles(out,names,z,ref,run,emitter_sha):
    from chianti_tools.synth.model import _WEIGHTS
    values=[load_checkpoint(out/"profiles"/(name+".npz"),run,emitter_sha) for name in names]
    bulk=np.stack([x["bulk"] for x in values],2);thermal=np.stack([x["thermal"] for x in values],2)
    tails=np.stack([x["tails"] for x in values],2)
    excluded=np.stack([x["excluded"] for x in values],1)
    baseline=np.stack([x["baseline"] for x in values],1)
    data=dict(line_names=names,phase_names=PHASES,axes=list("xyz"),
              velocity_edges_km_s=velocity.velocity_edges(),atomic_numbers=z,
              mass_amu=[_WEIGHTS[i] for i in z],wavelength_A=ref["wavelength_A"],
              baseline_power_erg_s=baseline,bulk_bin_power_erg_s=bulk,thermal_bin_power_erg_s=thermal,
              combined_bulk_bin_power_erg_s=bulk.sum(0),combined_thermal_bin_power_erg_s=thermal.sum(0),
              window_tails_erg_s=tails,kinematic_unprofiled_erg_s=excluded)
    if "approximate_unprofiled_erg_s" in ref:
        data["reference_approximate_unprofiled_erg_s"]=ref["approximate_unprofiled_erg_s"]
    path=out/"velocity_profiles.npz"
    if not has_checkpoint(path):
        save_checkpoint(path,data,run,"all selected-line profiles")
    else:
        load_checkpoint(path,run,"all selected-line profiles")
    return path


def integrated_spectrum(out,names,ref,run,emitter_sha,formats):
    """Selected-line luminosities, not a continuous or instrument spectrum."""
    from chianti_tools.synth import format_line_label
    profile=load_checkpoint(out/"velocity_profiles.npz",run,"all selected-line profiles")
    L=profile["baseline_power_erg_s"]
    covered=np.stack([load_checkpoint(out/"maps"/(name+".npz"),run,emitter_sha)
                      ["known_volume_cm3"].sum(1) for name in names],1)
    wave=ref["wavelength_A"]
    path=out/"selected_line_spectrum.npz"
    data=dict(line_names=names,display_labels=[format_line_label(n) for n in names],
              wavelength_A=wave,phase_names=PHASES,power_erg_s=L,
              known_volume_cm3=covered,combined_power_erg_s=L.sum(0))
    if "approximate_unprofiled_erg_s" in ref:
        data["reference_approximate_power_erg_s"]=ref["approximate_unprofiled_erg_s"]
    if not has_checkpoint(path):
        save_checkpoint(path,data,run,emitter_sha)
    else:
        load_checkpoint(path,run,emitter_sha)
    import io
    buf=io.StringIO(newline="")
    writer=csv.writer(buf)
    writer.writerow(["line","display_label","wavelength_A","phase","known_power_erg_s","known_volume_cm3","status"])
    for ip,ph in enumerate(PHASES):
        for j,name in enumerate(names):
            writer.writerow([name,format_line_label(name),wave[j],ph,L[ip,j],covered[ip,j],
                             "supported_contribution" if covered[ip,j]>0 else "unavailable"])
    report=out/"selected_line_spectrum.csv"
    raw=buf.getvalue().encode("utf-8")
    if report.exists():require(report.read_bytes()==raw,"selected line CSV changed")
    else:up.atomic(report,lambda f:f.write(raw))
    if not formats:return
    stem=out/"figures"/"selected_line_spectrum"
    todo=tuple(x for x in formats if not Path(str(stem)+"."+x).exists())
    if not todo:return
    import matplotlib.pyplot as plt
    from chianti_tools.synth.plotting import save_publication
    fig,axes=plt.subplots(1,3,figsize=(14,4),layout="constrained")
    try:
        for ax,band,mask in zip(axes,("X-ray","UV","Optical"),
                                (wave<100,(wave>=100)&(wave<3000),wave>=3000)):
            for ip,ph in enumerate(PHASES):
                good=mask&(L[ip]>0)&(covered[ip]>0)
                if good.any():
                    ax.scatter(wave[good],L[ip,good],label=ph.replace("_"," "),s=20)
            ax.set(xlabel="Selected-line wavelength (Å)",title=band,yscale="log")
            if ax.has_data():ax.legend(fontsize=8)
            else:ax.text(.5,.5,"No positive supported contribution",ha="center",transform=ax.transAxes)
        axes[0].set_ylabel("Integrated known line luminosity (erg/s)")
        fig.suptitle("Optically thin hybrid PIE+CIE — selected-line contributions only; approximate additions excluded")
        save_publication(fig,stem,formats=todo,dpi=160)
    finally:plt.close(fig)


def main(comm):
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("snapshot","inputs","chianti-root","atomic-root","library","out-dir"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--confirm-scoped-pilot",action="store_true",required=True)
    ap.add_argument("--allow-portable",action="store_true",
                    help="explicit H/G analytic tolerance path; no mask change")
    ap.add_argument("--resume",action="store_true")
    ap.add_argument("--formats",nargs="+",choices=("png","pdf","eps"),default=("png",))
    ap.add_argument("--no-plots",action="store_true")
    ap.add_argument("--coverage-mode",choices=("extended","strict"),default="extended",
                    help="default adds separate approximate maps, selected-line spectrum and PPV; strict retains original outputs only")
    ap.add_argument("--extended-maps-only",dest="maps_only",action="store_true",
                    help="skip extended PPV and velocity profiles, keep extended maps and selected-line spectrum")
    a=ap.parse_args()
    require(comm.size==8,"run with exactly eight MPI processes")
    for key in ("snapshot","inputs","chianti_root","atomic_root","library"):
        setattr(a,key,getattr(a,key).resolve(strict=True))
    out=a.out_dir.resolve()
    f=read_json(a.inputs/"prepared.json");g=read_json(a.inputs/"illumination.json")
    dom=domain_from(f,g)
    reference=manifest()
    if comm.rank==0:
        require(sha(a.snapshot)==reference["snapshot_sha256"]==f["snapshot_sha256"],"original BHW snapshot required")
        inputs=verify_inputs(a.inputs)
        receipt=a.inputs/"input_receipt.json"
        if receipt.is_file():
            direct=read_json(receipt)
            require(direct["library_sha256"]==sha(a.library),"direct input H4 library mismatch")
            require(np.isclose(g["source"]["moments"]["L_band_erg_s"],direct["ionizing_luminosity_erg_s"],rtol=2e-12,atol=0),"source luminosity receipt")
            from line_coefficients import verify_xray,recipe
            require(verify_xray(a.chianti_root,recipe())==direct["line_coefficients"]["xray_members"],"generated X-ray atomic inputs changed")
        # Restored FS10/CX original bytes, plus all CHIANTI transition files.
        atomic_manifest=read_json(a.atomic_root/"RESTORED-DATA-SHA256.json")
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==reference["restored_manifest_sha256"],"restored atomic manifest identity")
        for name,item in atomic_manifest["files"].items():
            require(sha(a.atomic_root/name)==item["sha256"],"restored atomic identity")
        from chianti_tools.rt.native import native_rt_status, _load
        import ctypes
        status=native_rt_status(a.library)
        require(status["available"] and status["openmp"],"build native H4 RT with OpenMP enabled")
        lib,_=_load(a.library)
        require(hasattr(lib,"ct_rt_bhw_h4_version") and hasattr(lib,"ct_rt_bhw_h4"),
                "build Makefile.bhw_h4 rt-bhw-h4 OPENMP=1, not the ordinary radial library")
        lib.ct_rt_bhw_h4_version.restype=ctypes.c_int
        require(lib.ct_rt_bhw_h4_version()==1,"H4 ABI")
        code_root=Path(__file__).resolve().parents[2]
        import chianti_tools
        require(Path(chianti_tools.__file__).resolve().is_relative_to(code_root/"src"),"use this source checkout via PYTHONPATH")
        source={str(p.relative_to(code_root)):sha(p) for p in sorted((code_root/"src/chianti_tools").rglob("*.py"))}
        source.update({str(p.relative_to(code_root)):sha(p) for p in Path(__file__).resolve().parent.glob("*.py")})
        identity=dict(snapshot=reference["snapshot_sha256"],inputs=inputs,source=source,
                      manifest=sha(Path(__file__).with_name("reference_inputs.json")),library=sha(a.library),
                      atomic=sha(a.atomic_root/"RESTORED-DATA-SHA256.json"),n=N,batch=BATCH,ranks=8,
                      portable=a.allow_portable,scope=SCOPE+" Advanced33.")
        import hashlib
        run=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
        require(not any(out==x or out.is_relative_to(x) for x in (a.inputs,a.atomic_root,a.chianti_root)),
                "output must be outside immutable data roots")
        require((out/"run.json").is_file() if a.resume else not out.exists(),
                "fresh output directory or matching example --resume")
        out.mkdir(parents=True,exist_ok=a.resume)
        lock=(out/".lock").open("a+");fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        path=out/"run.json"
        if path.exists():
            require(a.resume and read_json(path)==dict(identity=identity,run=run),"run identity mismatch")
        else:
            require(not a.resume,"missing run receipt")
            up.write_json(path,dict(identity=identity,run=run))
        for d in ("warm_population","hot_population","warm_emitters","hot_emitters","maps","cubes","moments","profiles","figures"):
            (out/d).mkdir(exist_ok=True)
    else:
        run=None
    run=comm.bcast(run,root=0)
    b=rates(a.inputs,a.atomic_root)
    model=Lines(a.inputs,a.chianti_root,b)
    ref=arrays(a.inputs/"profile_reference.npz") if (a.inputs/"profile_reference.npz").is_file() else None
    metadata=reference["physical_input_metadata"]
    nlines=len(model.names)
    require(model.names==metadata["line_names"][:nlines] and model.z==metadata["atomic_numbers"][:nlines],"line metadata identity")
    spectrum_meta=dict(wavelength_A=np.array(metadata["wavelength_A"][:nlines]))
    if ref is not None:
        require(model.names==list(ref["line_names"]) and model.z==list(ref["atomic_numbers"]),"line reference identity")
        close(np.array([_WEIGHTS[z] for z in model.z]),ref["mass_amu"],"reference ion masses")
        spectrum_meta["approximate_unprofiled_erg_s"]=ref["approximate_unprofiled_erg_s"]
    if comm.rank==0:
        print("Grid: native snapshot -> Uniform128 extensive moments -> Uniform64",flush=True)
        r=prepare_grid(a,out,f,g,dom,run,b)
    else:
        r=None
    r=comm.bcast(r,root=0)
    grid=up.UniformGrid(out/"grid_arrays",r,dom,b.rt.temperature_K[0],b.rt.temperature_K[-1],BATCH)
    with np.load(out/"uniform-64.npz",allow_pickle=False) as u:
        central=(u["coarse_flags"]&2)!=0
    if comm.rank==0: print("MPI warm PIE checkpoint stage",flush=True)
    warm_population(a,out,grid,b,run,comm)
    if comm.rank==0: print("MPI native hot CIE checkpoint stage",flush=True)
    native_population(a,out,f,g,dom,b,model,run,comm,central)
    comm.Barrier()
    if comm.rank==0: print("MPI read-only line emission stage",flush=True)
    emission(out,grid,model,f,g,run,comm)
    if comm.rank==0:
        print("Emitter coverage and phase partition audit",flush=True)
        collect_emitters(out,f,g,run,grid,model,a.inputs)
    comm.Barrier()
    emit=load_checkpoint(out/"emitter_index.npz",run,"all committed emitter checkpoints")
    emitter_sha=sha(out/"emitter_index.npz")
    spatial=np.stack([np.linspace(dom.left[i],dom.right[i],N+1) for i in range(3)])
    edges=velocity.velocity_edges()
    if ref is not None: require(np.array_equal(edges,ref["velocity_edges_km_s"]),"accepted velocity grid")
    for j in range(comm.rank,len(model.names),comm.size):
        name=model.names[j]
        print(f"Rank {comm.rank}: {name}",flush=True)
        m=line_products(out,emit,name,j,_WEIGHTS[model.z[j]],spatial,edges,run,ref=ref,emitter_sha=emitter_sha)
        if not a.no_plots:
            plot_missing(plot_hybrid_maps,out/"figures"/name,a.formats,m,
                         name+" — known scoped contributions; approximate additions excluded",r"erg cm$^{-3}$ s$^{-1}$")
            for los in "xyz":
                plot_missing(plot_ppv_moments,out/"figures"/f"{name}_{los}_moments",a.formats,
                             out/"moments"/f"{name}_{los}_moments.npz",out/"cubes"/f"{name}_{los}.npz")
    comm.Barrier()
    if comm.rank==0:
        p=finalize_profiles(out,model.names,model.z,spectrum_meta,run,emitter_sha)
        integrated_spectrum(out,model.names,spectrum_meta,run,emitter_sha,() if a.no_plots else a.formats)
        if not a.no_plots:
            target=out/"figures"/"velocity_profiles"
            for name in model.names:
                todo=tuple(x for x in a.formats if not (target/f"{name}.{x}").exists())
                if todo: plot_velocity_profiles(p,target,lines=[name],formats=todo)
        require(sha(a.snapshot)==reference["snapshot_sha256"] and verify_inputs(a.inputs)==inputs
                and sha(a.library)==identity["library"] and
                all(sha(code_root/k)==v for k,v in source.items()),"final inputs changed")
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==identity["atomic"] and
                all(sha(a.atomic_root/k)==v["sha256"] for k,v in atomic_manifest["files"].items()),
                "restored atomic inputs changed")
        if (a.inputs/"input_receipt.json").is_file():
            require(verify_xray(a.chianti_root,recipe())==direct["line_coefficients"]["xray_members"],"final X-ray input identity")
        require(sha(a.chianti_root/"ioneq/chianti.ioneq")==reference["cie_sha256"] and
                all(sha(a.chianti_root/k)==v for line in reference["legacy_line_provenance"] for k,v in line["atomic_sha256"].items()),
                "CHIANTI atomic inputs changed")
        status=dict(run=run,scope=identity["scope"],reference_snapshot=True,ranks=8,uniform_cells=N**3,
                    ionizing_luminosity_erg_s=g["source"]["moments"]["L_band_erg_s"],
                    reference_luminosity=bool(np.isclose(g["source"]["moments"]["L_band_erg_s"],reference["physical_input_metadata"]["reference_ionizing_luminosity_erg_s"],rtol=2e-12,atol=0)),
                    generated_line_coefficients=(a.inputs/"input_receipt.json").is_file(),
                    warm_bins=259244,hot_native_cells=304575,selected_lines=nlines,
                    ppv_products=3*nlines,reference_profile_comparison=ref is not None,
                    line_set="advanced33",
                    historical_archives_required=False if (a.inputs/"input_receipt.json").is_file() else True,
                    scientific_acceptance="new example run pending workstation review",
                    reference_component_comparison=(a.inputs/"line_reference.csv").is_file(),
                    emitter_index_sha256=emitter_sha, profiles_sha256=sha(p),
                    physical_equivalence=False,spatial_convergence=False,full_spectrum_complete=False,
                    populations_recomputed_in_new_directory=True,approximate_contributions_included=False)
        dest=out/"REPORT.json"
        if not dest.exists():up.write_json(dest,status)
        else:require(read_json(dest)==status,"report changed")
        print("PASS scoped PPV marginal checks; new run pending review",flush=True)
        lock.close()
    comm.Barrier()
    if a.coverage_mode=="extended":
        from extended_coverage import execute
        import sys
        execute(a,comm,sys.modules[__name__],out,out.with_name(out.name+"-extended"))


if __name__=="__main__":
    try:
        main(MPI.COMM_WORLD)
    except (Exception, KeyboardInterrupt):
        traceback.print_exc()
        MPI.COMM_WORLD.Abort(1)

#!/usr/bin/env python3
"""Opt-in scientific approximation, default presentation for the BHW example.

Read an authenticated strict run, never modify its populations or products.
Prefer source-domain classical cascade samples, then nearest positive nodes
at any finite positive temperature. Native residual hot cells use the restored
D5e.6e/f analytical sensitivity model; incomplete chains use frozen endpoints.
These are sensitivity estimates, not validated relativistic rates or complete
spectra. Extended PPV uses the existing strict kinematic window and masks.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np


def nearest_nodes(t, nodes, values):
    """Log-nearest finite positive samples, no T-domain rejection.

    No data means NaN, rather than inventing an atomic coefficient. The caller
    marks every returned value as approximate and retains strict contributions.
    """
    t, nodes, values = [np.asarray(a, float) for a in (t, nodes, values)]
    if (t.ndim != 1 or nodes.ndim != 1 or values.shape != nodes.shape
            or not np.all(np.isfinite(t) & (t > 0))
            or not np.all(np.isfinite(nodes) & (nodes > 0))):
        raise ValueError("invalid temperature or node arrays")
    ok = np.isfinite(values) & (values > 0)
    if not ok.any():
        return np.full(t.shape, np.nan)
    x, y = nodes[ok], values[ok]
    order = np.argsort(x,kind="stable")
    x, y = np.log(x[order]), y[order]
    # Preserve first supplied series priority at an overlapping node.
    x, first = np.unique(x,return_index=True); y=y[first]
    q = np.log(t)
    hi = np.clip(np.searchsorted(x, q), 0, len(x)-1)
    lo = np.maximum(hi-1, 0)
    ix = np.where(abs(q-x[lo]) <= abs(q-x[hi]), lo, hi)
    return y[ix]


def conditional_cie(cie, t, nh):
    """Preserve the real hydro T; endpoint charge fractions are approximate."""
    t, nh = np.asarray(t, float), np.asarray(nh, float)
    if (t.ndim != 1 or t.shape != nh.shape
            or not np.all(np.isfinite(t) & (t > 0) & np.isfinite(nh) & (nh > 0))):
        raise ValueError("invalid residual state")
    f = np.column_stack([np.interp(np.log10(t), cie.logt, x)
                         for x in cie.frac.T])
    for a, b in zip(cie.layout.offsets[:-1], cie.layout.offsets[1:]):
        if not np.allclose(f[:, a:b].sum(1), 1, rtol=0, atol=2e-14):
            raise ValueError("conditional CIE charge normalization")
    return f, nh*(f@cie.weights)


def missing_only(known, candidate, supported):
    """Whole-line recovery only; no addition to an already modeled line."""
    known, candidate, supported = np.asarray(known), np.asarray(candidate), np.asarray(supported)
    if known.shape != candidate.shape or known.shape != supported.shape:
        raise ValueError("line recovery shape mismatch")
    ok = ~known & supported & np.isfinite(candidate) & (candidate >= 0)
    return np.where(ok, candidate, 0.), ok


def bound_model(chianti,label):
    """Authenticate original-data finite bound network for one ion."""
    from dataclasses import asdict
    from line_coefficients import recipe, verify_xray
    from chianti_tools.rt import bhw_xray_lines as x
    from chianti_tools.rt.cooling_compat import _modern_levels, _modern_radiative, _auto_upper, _diagnostic_scups
    from chianti_tools.rt.electron_rates import ChiantiElectronRates, _CM_EV
    q = recipe()
    verify_xray(chianti, q)
    r = next(i for i in q["xray_ions"] if i["label"] == label)
    paths = {Path(f["path"]).suffix: chianti/f["path"] for f in r["files"] if f["status"] == "present"}
    lv, rad, col = _modern_levels(paths[".elvlc"]), _modern_radiative(paths[".wgfa"]), _diagnostic_scups(paths[".scups"])
    if dict(levels=len(lv), radiative=len(rad), collision=len(col)) != r["counts"]:
        raise ValueError(f"{label} atomic inventory mismatch")
    comps = x.identify(label, lv, rad)
    if [asdict(c) for c in comps] != r["components"]:
        raise ValueError(f"{label} component identity mismatch")
    provider = ChiantiElectronRates(chianti)
    model = x.BoundCascade(lv, rad, col, comps, provider._ip[r["Z"],r["charge"]]/_CM_EV,
                           _auto_upper(paths[".auto"]) if ".auto" in paths else set())
    if model.audit != r["network"]:
        raise ValueError(f"{label} bound network mismatch")
    return model


def sample_bound(model,t):
    """Finite classical samples with original density/stationarity gate."""
    from chianti_tools.rt import bhw_xray_lines as x
    v = np.full((len(t),len(model.components)), np.nan)
    for i, T in enumerate(t):
        try:
            C = model.collision_matrix(float(T))
            p = model.cascade(C)
            # Independent finite-density comparison, same low-density criterion.
            ok = np.isfinite(p) & (p > 0)
            if not ok.any():continue
            for ne in (0., 1., 10., x.NE_MAX):
                value, _ = model.stationary(C, ne)
                ok &= np.isfinite(value) & (np.abs(value-p) <= x.DENSITY_TOL*np.maximum(p, 1e-300))
            v[i,ok] = p[ok]
        except (ValueError, RuntimeError, np.linalg.LinAlgError):
            # An unavailable scaled-strength sample or failed numerical gate
            # is not a physical zero; retain its NaN and continue.
            continue
    return t, v


def sxvi_nodes(chianti):
    from chianti_tools.rt import bhw_xray_lines as x
    return sample_bound(bound_model(chianti,"SXVI"),np.geomspace(1e4,x.T_CLASSICAL_MAX,129))


class Recovery:
    def __init__(self, model, sxvi):
        from chianti_tools.rt.bhw_hydrogenic_emission import LINES
        self.model = model
        self.sxvi = sxvi
        self.source_nodes = {}
        self.rr_nodes = []
        for _,z,u,l in LINES:
            key = f"Z{z}/A/RR/{u}-{l}"
            series = model.table.series[key]
            good = np.isin(series.status,[1,2])
            ts, vs = [series.temperature[good]], [series.coefficient[good]]
            if key in model.ext:
                row = model.ext[key]
                ts.append(np.asarray(row["T_K"])); vs.append(np.asarray(row["coefficient"]))
            if key in model.refresh.rr:
                row = model.refresh.rr[key]
                good = np.asarray(row["node_enabled"],bool)
                ts.append(np.asarray(row["T_K"])[good]); vs.append(np.asarray(row["coefficient"])[good])
            self.rr_nodes.append((np.concatenate(ts), np.concatenate(vs)))

    def evaluate(self,t,nh,ne,f,vol,known):
        from chianti_tools.rt.bhw_hydrogenic_emission import LINES
        from chianti_tools.rt.bhw_xray_lines import NE_MAX
        model = self.model; b=model.b
        t,nh,ne,f,vol = map(np.asarray,(t,nh,ne,f,vol))
        from extended_integration import supported_interpolation
        p=np.zeros((len(t),len(model.names))); ok=np.zeros(p.shape,bool)
        source=np.zeros(p.shape,bool)
        for inds,op in model.groups:
            # Evaluate at the supported endpoint only for missing line entries.
            use=np.any(~known[:,inds],axis=1)
            if not use.any(): continue
            ni=nh[use]*b.ab[b.lay.atomic_numbers.index(op.z)]*f[use,b.lay.stage_index(op.z,op.q)]
            w,s,_=op.evaluate(np.clip(t[use],*op.bounds),ne[use],ni)
            for j,k in enumerate(inds):
                p[use,k]=np.where(s[:,j]==1,w[:,j]*vol[use],0)
                ok[use,k]=s[:,j]==1
        for k,(_,z,_,_) in enumerate(LINES):
            j=9+k
            c=nearest_nodes(t,*self.rr_nodes[k])
            parent=nh*b.ab[b.lay.atomic_numbers.index(z)]*f[:,b.lay.stage_index(z,z)]
            valid=np.isfinite(c)&(ne<=NE_MAX)
            p[valid,j]=ne[valid]*parent[valid]*c[valid]*vol[valid];ok[valid,j]=True
        for tab,(start,n,z,q,_) in zip(model.refresh.tables,model.refresh.ions):
            if tab.bounds is None:
                if tab.label != "SXVI" or self.sxvi is None: continue
                ts, v = self.sxvi
            else:
                ts=tab.t;v=np.where(tab.ok,tab.v,np.nan)
            parent=nh*b.ab[b.lay.atomic_numbers.index(z)]*f[:,b.lay.stage_index(z,q)]
            for i in range(n):
                j=15+start+i
                if tab.label in self.source_nodes:
                    grid,values=self.source_nodes[tab.label]
                    c=nearest_nodes(t,np.r_[ts,grid],np.r_[v[:,i],values[:,i]])
                    direct=supported_interpolation(t,grid,values[:,i])
                    valid_source=np.isfinite(direct)&(ne<=NE_MAX)
                    c=np.where(valid_source,direct,c)
                    source[:,j]=valid_source
                else:c=nearest_nodes(t,ts,v[:,i])
                valid=np.isfinite(c)&(ne<=NE_MAX)
                p[valid,j]=ne[valid]*parent[valid]*c[valid]*vol[valid];ok[valid,j]=True
        p,ok=missing_only(known,p,ok)
        self.last_source=source&ok
        return p,ok


def accumulate(power,volume,ids,vol,p,known):
    if p.shape != known.shape or p.shape != (len(ids),power.shape[1]):
        raise ValueError("recovery accumulator shape")
    if not np.all(np.isfinite(p)&(p>=0)) or np.any(p[~known]):
        raise ValueError("invalid recovered powers")
    for j in range(p.shape[1]):
        np.add.at(power[:,j],ids,p[:,j])
        np.add.at(volume[:,j],ids,vol*known[:,j])


def load_hot_population(driver, path, run, prepared, illuminated, i):
    """Use the same F-catalog row proof as run.native_population/emission.

    G records contain illumination field hashes, not native row hashes.
    Check interval alignment before opening the committed payload.
    """
    f, g = prepared["records"][i], illuminated["records"][i]
    if (f["start"], f["stop"]) != (g["start"], g["stop"]):
        raise ValueError("prepared/illumination chunk interval mismatch")
    return driver.load_checkpoint(path, run, f["rows_sha256"])


def execute(a,comm,driver,strict,out):
    from chianti_tools.rt.bhw_prepare import require
    from chianti_tools.rt.bhw_hybrid_emission import maps
    from chianti_tools.rt.bhw_plotting import plot_hybrid_maps
    from chianti_tools.rt.bhw_production_reader import iter_owned_native, validate_catalogs
    from line_coefficients import recipe, verify_xray
    from extended_integration import ResidualPopulation, source_extension_nodes
    from extended_ppv import RankEmitters, generate, spectrum
    strict=Path(strict).resolve();out=Path(out).resolve()
    sha=driver.sha; read=driver.read_json
    receipt=read(strict/"run.json"); ident=receipt["identity"]; run=receipt["run"]
    require(hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()==run,"strict run identity")
    report=read(strict/"REPORT.json")
    require(report["run"]==run and report["line_set"]=="advanced33" and
            report["approximate_contributions_included"] is False,"completed strict source required")
    if comm.rank==0:
        require(sha(strict/"emitter_index.npz")==report["emitter_index_sha256"],"strict emitter index identity")
        require(driver.verify_inputs(a.inputs)==ident["inputs"],"direct input identity")
        require(sha(a.snapshot)==ident["snapshot"],"snapshot identity")
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==ident["atomic"],"atomic manifest identity")
        atomic=read(a.atomic_root/"RESTORED-DATA-SHA256.json")
        require(all(sha(a.atomic_root/k)==v["sha256"] for k,v in atomic["files"].items()),"atomic members")
        verify_xray(a.chianti_root,recipe())
        root=Path(__file__).resolve().parents[2]
        require(all(sha(root/k)==v or (k=="examples/bhw_uniform64/run.py" and
                    v in ("7e84363beb72763fb8ab4519863d880e3c10c18e7302bd9a8998442145ddde9b",
                          "0037144f7642f65bbe5e8672c7b70f4774477f394463b385fd2098dbf23e9cd4"))
                    or (k=="examples/bhw_uniform64/extended_coverage.py" and
                    v in ("309d820ee57b0c23d4f43f34554cc064bdc2179d7377d6813e81034dca1759d6",
                          "76f14db13288a6ab5a5ad0dbd727d449e2630a08fc6d481b2ec1c1a8f087a3bd",
                          "243e981a146733a037479fdcfedddaffef9acc222ea1ad442e31349d057f009b"))
                    for k,v in ident["source"].items()),"strict source identity differs from supported predecessor")
    require(not any(out==p or out.is_relative_to(p) or p.is_relative_to(out)
                    for p in (strict,a.inputs,a.atomic_root,a.chianti_root,a.snapshot)),"independent output required")
    ppv_enabled=not getattr(a,"maps_only",False)
    staging=out/"_emitter_staging"
    if comm.rank==0:
        out.mkdir(parents=True,exist_ok=False)
        (out/"maps").mkdir();(out/"figures").mkdir()
        print("Extended coverage: restored D5e6e/f residual CIE, source-domain and fallback coefficients",flush=True)
        if ppv_enabled:staging.mkdir()
        sx=sxvi_nodes(a.chianti_root)
        source_tables=source_extension_nodes(a.chianti_root,bound_model,sample_bound)
    else: sx=None;source_tables=None
    sx=comm.bcast(sx,root=0)
    source_tables=comm.bcast(source_tables,root=0)
    b=driver.rates(a.inputs,a.atomic_root)
    model=driver.Lines(a.inputs,a.chianti_root,b)
    recovery=Recovery(model,sx)
    recovery.source_nodes=source_tables
    population=ResidualPopulation(a.atomic_root,model.cie,b.lay,b.ab)
    emitters=RankEmitters(ppv_enabled)
    f=read(a.inputs/"prepared.json"); g=read(a.inputs/"illumination.json")
    plan=validate_catalogs(f,g,comm.size)
    dom=driver.domain_from(f,g)
    n=ident["n"]; nlines=len(model.names); shape=(n**3,nlines)
    require(n==driver.N and ident["batch"]==driver.BATCH,"strict grid layout")
    power=np.zeros(shape); volume=np.zeros(shape)
    component=np.zeros((4,nlines)) # warm recovery, hot recovery, cold residual, hot residual
    source_power=np.zeros(nlines)
    residual_count=0; residual_volume=0.
    gridrec=read(strict/"grid.json")
    require(gridrec["run"]==run and sha(strict/"uniform-64.npz")==gridrec["sha256"],"uniform grid receipt and bytes")
    with np.load(strict/"uniform-64.npz",allow_pickle=False) as u:
        central=(u["coarse_flags"]&2)!=0
    # Recover only whole lines with no original supported contribution.
    for phase,count in (("warm",n**3//driver.BATCH),("hot",plan.chunks)):
        if comm.rank==0: print(f"Extended coverage: recover {phase} emitter checkpoints",flush=True)
        for i in range(comm.rank,count,comm.size):
            path=strict/(phase+"_population")/f"chunk-{i:06d}.npz"
            dest=strict/(phase+"_emitters")/path.name
            if phase=="warm":
                rec=read(path.with_suffix(".json"))
                require(rec["identity"]==dict(run=run,kind="warm_PIE") and rec["chunk"]==i and rec["sha256"]==sha(path),"warm population receipt")
                z=driver.arrays(path);t,nh,_=z["states"].T;ne=z["electron_density"];ids=z["solved_ids"]
                require(rec["solved"]==len(t),"warm solved count")
                vol=z["eligible_volume_cm3"][z["solve_flags"]==0]
            else:
                z=load_hot_population(driver,path,run,f,g,i)
                t,nh,ne,ids,vol=(z[k] for k in ("t","nh","ne","ids","vol"))
            e=driver.load_checkpoint(dest,run,sha(path))
            require(np.array_equal(ids,e["ids"]) and np.array_equal(t,e["t"])
                    and np.array_equal(vol,e["vol"]),"strict emitter/population identity")
            p,ok=recovery.evaluate(t,nh,ne,z["fractions"],vol,e["known"])
            accumulate(power,volume,ids,vol,p,ok)
            component[0 if phase=="warm" else 1]+=p.sum(0)
            source_power+=np.where(recovery.last_source,p,0).sum(0)
            if ppv_enabled:emitters.add(ids,t,e["vel"],vol,p,ok)
    comm.Barrier()
    if comm.rank==0: print("Extended coverage: stream residual native cells",flush=True)
    # All native non-source cells not represented by warm PIE or native hot CIE.
    # No rerun of the accepted warm or hot equilibrium solution.
    for owned in iter_owned_native(a.snapshot,f,g,rank=comm.rank,ranks=comm.size,allow_portable=ident["portable"]):
        q=owned.illuminated;p=q.prepared;c=p.cells;t=c.temperature
        ids=dom.row_ids(c.members["source_center_cm"],c.members["source_width_cm"],n)
        warm=(t>=1e4)&(t<=1e8)&~central[ids]
        hot=(t>1e8)&(t<=1e10)&model.cie.support(t)&~central[ids]
        keep=~central[ids]&~warm&~hot
        for ix in np.array_split(np.flatnonzero(keep),max(1,(int(keep.sum())+1023)//1024)):
            if not len(ix):continue
            T=t[ix];nh=p.hydrogen_density_adopted[ix];vol=c.cell_volume[ix]
            frac,ne=population.evaluate(T,nh)
            # The entire residual contribution is approximate, even where a
            # coefficient is supported, because the population is conditional.
            z=model.evaluate(T,nh,ne,frac,vol,True)
            extra,ok=recovery.evaluate(T,nh,ne,frac,vol,z["known"])
            added=z["power"]+extra; known=z["known"]|ok
            accumulate(power,volume,ids[ix],vol,added,known)
            cold=T<1e4
            component[2]+=added[cold].sum(0)
            component[3]+=added[~cold].sum(0)
            source_power+=np.where(recovery.last_source,extra,0).sum(0)
            if ppv_enabled:emitters.add(ids[ix],T,c.members["velocity_km_s"][ix],vol,added,known)
            residual_count+=len(ix);residual_volume+=float(vol.sum())
    emitters.write(staging,comm.rank,nlines)
    from mpi4py import MPI
    # In-place reduction on root avoids another full-size map allocation.
    for arr in (power,volume,component,source_power,population.counts):
        if comm.rank==0:comm.Reduce(MPI.IN_PLACE,arr,op=MPI.SUM,root=0)
        else:comm.Reduce(arr,None,op=MPI.SUM,root=0)
    count=comm.reduce(residual_count,op=MPI.SUM,root=0)
    rv=comm.reduce(residual_volume,op=MPI.SUM,root=0)
    if comm.rank==0:
        with np.load(strict/"emitter_index.npz",allow_pickle=False) as e:
            pv=e["partition_volume_cm3"];cv=e["hot_CIE_volume_cm3"]
            expected=int(e["partition_count"][:,1:4].sum())-len(e["hot_CIE_ids"])
        require(count==expected and np.isclose(rv,pv[:,1:4].sum()-cv.sum(),rtol=2e-8),"residual phase closure")
        total=pv.sum(1); geom=total.sum()
        print("Extended coverage: residual phase closure passed; render line maps",flush=True)
        rows=[]; map_hashes={}
        for j,name in enumerate(model.names):
            src=strict/"maps"/(name+".npz")
            z=driver.load_checkpoint(src,run,report["emitter_index_sha256"])
            sp=z["power_erg_s"].sum(0);sv=z["known_volume_cm3"].sum(0)
            ep,ev=power[:,j],volume[:,j]
            require(np.all(sv+ev<=total*(1+2e-8)),"strict+approximate volume overlap")
            spatial=z["edges_cm"]
            combined=maps(sp+ep,sv+ev,spatial,n//2)
            inc=maps(ep,ev,spatial,n//2)
            np.savez_compressed(out/"maps"/(name+".npz"),line=name,edges_cm=spatial,
                strict_power_erg_s=sp,strict_volume_cm3=sv,approximate_power_erg_s=ep,
                approximate_volume_cm3=ev,combined_power_erg_s=sp+ep,combined_volume_cm3=sv+ev,
                source_excluded_volume_cm3=pv[:,4],unavailable_volume_cm3=np.maximum(total-sv-ev,0),
                **{f"{ax}_{k}":v for ax,d in combined.items() for k,v in d.items()},
                **{f"approximate_{ax}_{k}":v for ax,d in inc.items() for k,v in d.items()})
            map_hashes[name]=sha(out/"maps"/(name+".npz"))
            rows.append(dict(line=name,strict_power_erg_s=float(sp.sum()),approximate_power_erg_s=float(ep.sum()),
                strict_geometric_fraction=float(sv.sum()/geom),combined_geometric_fraction=float((sv+ev).sum()/geom),
                fully_unavailable_bins=int(np.count_nonzero(sv+ev==0)),
                warm_recovery_power_erg_s=float(component[0,j]),
                hot_recovery_power_erg_s=float(component[1,j]),
                cold_residual_power_erg_s=float(component[2,j]),
                hot_residual_power_erg_s=float(component[3,j]),
                source_domain_classical_increment_erg_s=float(source_power[j])))
            require(np.isclose(component[:,j].sum(),ep.sum(),rtol=2e-8,atol=0),
                    "approximate component closure")
            if not a.no_plots:
                plot_hybrid_maps(combined,name+" — strict + approximate temperature continuation",
                    r"erg cm$^{-3}$ s$^{-1}$",out/"figures"/name,formats=a.formats)
                plot_hybrid_maps(inc,name+" — approximate increment only",
                    r"erg cm$^{-3}$ s$^{-1}$",out/"figures"/(name+"_approximate"),formats=a.formats)
        with (out/"coverage.csv").open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
        spectrum_hashes=spectrum(driver,strict,out,rows,run,report)
    comm.Barrier()
    if comm.rank==0 and ppv_enabled:print("Extended coverage: MPI extended PPV and velocity profiles",flush=True)
    ppv_hashes=generate(comm,driver,strict,out,staging,model,run,report,n) if ppv_enabled else {}
    if comm.rank==0:
        if ppv_enabled:
            import shutil
            shutil.rmtree(staging) # only newly created private intermediate rows
        require(sha(strict/"emitter_index.npz")==report["emitter_index_sha256"] and
                driver.verify_inputs(a.inputs)==ident["inputs"] and sha(a.snapshot)==ident["snapshot"],
                "strict inputs changed during recovery")
        driver.up.write_json(out/"REPORT.json",dict(strict_run=run,strict_report_sha256=sha(strict/"REPORT.json"),
            source_sha256=sha(Path(__file__)),integration_source_sha256={k:sha(Path(__file__).with_name(k)) for k in ("extended_integration.py","extended_ppv.py")},sxvi_sample_nodes=int(len(sx[0])),
            sxvi_usable_nodes_per_component=np.isfinite(sx[1]).sum(0).tolist(),
            policy="D5e6e/f approximate residual CIE; source-domain classical finite cascade where sampled; nearest-node fallback; S XVI unqualified proxy",
            population_policy=population.audit(),residual_population_status_counts=population.counts.tolist(),
            source_domain_nodes={k:dict(nodes=len(t),usable_per_component=np.isfinite(v).sum(0).tolist()) for k,(t,v) in source_tables.items()},
            relativistic_line_rates_promoted=False,
            cold_policy="conditional CIE and coefficient continuation; not qualified low-temperature PIE",
            spectrum_sha256=spectrum_hashes,extended_ppv_sha256=ppv_hashes,
            strict_preserved=True,hydro_temperature_cutoff=False,nuclear_source_excluded=True,density_limits_retained=True,
            physical_equivalence=False,ppv_regenerated=ppv_enabled,residual_cells=count,residual_volume_cm3=rv,
            map_sha256=map_hashes,coverage_csv_sha256=sha(out/"coverage.csv"),lines=rows))
        print("PASS extended approximate maps, selected-line spectrum and disjoint coverage audit; strict run unchanged",flush=True)
    comm.Barrier()
    # Plot from the committed numerical products; never recalculate emission.
    if ppv_enabled and not a.no_plots:
        from plot_extended_ppv import plot_run
        if comm.rank==0:print("Extended coverage: render PV diagrams and analytic moment/velocity figures",flush=True)
        plot_run(out,formats=a.formats,rank=comm.rank,ranks=comm.size)
        comm.Barrier()
        if comm.rank==0:print("PASS extended kinematic figures",flush=True)


def main():
    # Import driver first so thread settings are consistent. NumPy is already
    # imported above: the documented environment must be set before launch.
    import run as driver
    from mpi4py import MPI
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("snapshot","inputs","chianti-root","atomic-root","strict-run","out-dir"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--formats",nargs="+",choices=("png","pdf","eps"),default=("png",))
    ap.add_argument("--no-plots",action="store_true")
    ap.add_argument("--maps-only",action="store_true",help="skip extended PPV and velocity profiles; selected-line spectrum still written")
    a=ap.parse_args()
    for k in ("snapshot","inputs","chianti_root","atomic_root","strict_run"):
        setattr(a,k,getattr(a,k).resolve(strict=True))
    if MPI.COMM_WORLD.size!=8:raise ValueError("use eight MPI ranks")
    execute(a,MPI.COMM_WORLD,driver,a.strict_run,a.out_dir)


if __name__=="__main__":
    import traceback
    from mpi4py import MPI
    try:main()
    except Exception:
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)

#!/usr/bin/env python3
"""M12.10.3 fixed-spatial BHW frequency-group convergence; H/He/O direct PIE.
Use archived A128 emission and U8 shielding. No native mesh sweep, new atomic
rates, diffuse/thermal feedback, or all-element shielding."""
import argparse,json,time
from pathlib import Path
import numpy as np
from mpi4py import MPI
import run_m12_10_2 as prev
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import verify_xray,recipe
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.rt.bhw_emission_refinement import shielding_digest
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,row_locator,ray_columns,ion_density,angular_targets,probe_positions
from chianti_tools.rt.bhw_frequency_refinement import source_grid,source_check,adaptive_grid,local_rates
from chianti_tools.rt.amr_applications import LAYOUT
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.sed import SED

ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/"frozen-references/v0.6.10-M12.10.2"
def prepare(a,grid):
    energy=PreparedRadialEnergy(a.atomic_root,LAYOUT,grid,mode="fs10",library=a.library)
    return PreparedBranchRadial(a.atomic_root,energy,allow_missing_auger_single=True)

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot","inputs","chianti-root","atomic-root","library","emission-reference","shield-reference","out-dir"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--groups",type=int,default=64,help="requested logarithmic groups, 1..1024 before thresholds")
    p.add_argument("--adaptive",action="store_true",help="add SED knots and budgeted bisection to the requested grid")
    p.add_argument("--adaptive-extra",type=int,default=256)
    p.add_argument("--adaptive-tolerance",type=float,default=1e-5)
    p.add_argument("--render-from",type=Path,help="completed frequency run; render without re-solving")
    p.add_argument("--formats",nargs="+",choices=("png","pdf"),default=["png"])
    p.add_argument("--save-ppv",action="store_true")
    a=p.parse_args();require(comm.size<=512,"at most 512 shield MPI ranks");require(1<=a.groups<=1024,"requested groups 1..1024")
    for k in ("snapshot","inputs","chianti_root","atomic_root","library","emission_reference","shield_reference"):
        setattr(a,k,getattr(a,k).resolve(strict=True))
    out=a.out_dir.resolve()
    require(not any(out.is_relative_to(x) or x.is_relative_to(out) for x in (a.snapshot,a.inputs,a.chianti_root,a.atomic_root,a.emission_reference,a.shield_reference)),"independent output directory")
    if a.render_from:
        a.render_from=a.render_from.resolve(strict=True)
        require(not out.is_relative_to(a.render_from) and not a.render_from.is_relative_to(out),"independent render output")
    ref=manifest();meta=ref["physical_input_metadata"]
    dom=prev.refdriver.domain_from(prev.refdriver.read_json(a.inputs/"prepared.json"),prev.refdriver.read_json(a.inputs/"illumination.json"))
    sedpath=ROOT/"examples/sed/pg1211_spectrum.dat"
    if rank==0:
        require(sha(a.snapshot)==ref["snapshot_sha256"]==prev.refdriver.read_json(a.inputs/"prepared.json")["snapshot_sha256"],"snapshot identity")
        require(sha(sedpath)==meta["sed_sha256"],"SED identity")
        receipt=verify_inputs(a.inputs)
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==ref["restored_manifest_sha256"],"atomic manifest")
        atomic=prev.refdriver.read_json(a.atomic_root/"RESTORED-DATA-SHA256.json")
        require(all(sha(a.atomic_root/k)==v["sha256"] for k,v in atomic["files"].items()),"restored atomic members")
        verify_xray(a.chianti_root,recipe())
        require(sha(a.shield_reference/"REPORT.json")==sha(FROZEN/"m12_10_2-u8/REPORT.json"),"accepted U8 report")
        old=prev.refdriver.read_json(a.shield_reference/"REPORT.json")
        require(old["identity"]["input_manifest"]==receipt and old["identity"]["emission_geometry_sha256"]==sha(a.emission_reference/"geometry.npz") and old["identity"]["baseline_shield_sha256"]==sha(a.emission_reference/"shielding.npz"),"accepted spatial inputs")
        require(sha(a.shield_reference/"final/state.npz")==old["state_sha256"],"accepted shielding state checksum")
        identity=dict(snapshot_sha256=ref["snapshot_sha256"],sed_sha256=sha(sedpath),input_manifest=receipt,
            library_sha256=sha(a.library),emission_report_sha256=sha(a.emission_reference/"REPORT.json"),emission_geometry_sha256=sha(a.emission_reference/"geometry.npz"),
            shield_report_sha256=sha(a.shield_reference/"REPORT.json"),baseline_shield_sha256=old["state_sha256"],
            source_sha256={str(x.relative_to(ROOT)):sha(x) for x in (Path(__file__).resolve(),ROOT/"src/chianti_tools/rt/bhw_frequency_refinement.py",ROOT/"examples/bhw_uniform64/run_m12_10_2.py",ROOT/"src/chianti_tools/rt/amr_pie.py")})
        out.mkdir(parents=True,exist_ok=False);prev.dump(out/"RUN.json",identity)
    else:identity=old=None
    identity,old=comm.bcast((identity,old),root=0)
    b=prev.refdriver.rates(a.inputs,a.atomic_root)
    ab=np.array([b.ab[b.lay.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    wave=np.asarray(meta["wavelength_A"]);data=PhotoCrossSections(a.atomic_root)
    sed=SED.from_shape(sedpath,format="nu_nuFnu",ionizing_luminosity_erg_s=1.567e45)
    baseline_grid=EnergyGrid.logarithmic(13.6,13600,64).with_thresholds(data.thresholds(b.lay,model="subshell"))
    baseprep=prepare(a,baseline_grid);basesrc=baseprep.grid.bin(sed);source_check(basesrc,sed)
    lg=EnergyGrid(np.unique(np.r_[prev.HC/wave*(1-1e-6),prev.HC/wave*(1+1e-6)]))
    line_op=PreparedIonicOpacity(a.atomic_root,LAYOUT,lg,model="subshell",align_thresholds=True,library=a.library)
    if rank==0:
        es,ei,eq,nuclear,total,base,base_tau,em=prev.load_baseline(a,dom,identity["input_manifest"],basesrc,baseprep,ab,line_op,wave)
        ss,si,q,st0,tau0,_=prev.load_stage(a.shield_reference/"final",old["signature"],ab,dom)
        require(np.all(ss==8) and len(si)==512,"fixed U8 mesh")
        np.testing.assert_array_equal(si,np.arange(512))
        np.testing.assert_array_equal(st0.fractions,base.fractions);np.testing.assert_array_equal(tau0,base_tau)
        np.testing.assert_array_equal(st0.temperature_K,base.temperature_K);np.testing.assert_array_equal(st0.hydrogen_density_cm3,base.hydrogen_density_cm3)
        prev.check_moments(q.sum(0),total)
    else:es=ei=eq=nuclear=ss=si=q=st0=tau0=None
    ss,si,q,st0,tau0=comm.bcast((ss,si,q,st0,tau0),root=0)
    mesh=dyadic_mesh(dom,ss,si);loc=row_locator(ss,si,8)
    if a.render_from:
        if rank==0:
            rr=prev.refdriver.read_json(a.render_from/"REPORT.json")
            require(rr["status"]=="PASS_FREQUENCY" and rr["identity"]==identity,"frequency render identity")
            require(sha(a.render_from/"final/state.npz")==rr["state_sha256"] and sha(a.render_from/"diagnostics.npz")==rr["diagnostics_sha256"],"frequency render checksum")
            with np.load(a.render_from/"diagnostics.npz") as z:edges=z["energy_edges_eV"]
            fs,fi,fq,st,tau,_=prev.load_stage(a.render_from/"final",rr["signature"],ab,dom)
            for x,y in ((ss,fs),(si,fi),(q,fq)):np.testing.assert_array_equal(x,y)
        else:rr=edges=st=tau=None
        rr,edges,st,tau=comm.bcast((rr,edges,st,tau),root=0)
        prep=prepare(a,EnergyGrid(edges));src=prep.grid.bin(sed);np.testing.assert_array_equal(src.grid.edges_eV,edges)
        prev.render(a,out,comm,dom,es,ei,eq,nuclear,ss,si,st,prep,src,line_op,wave,b,data,meta,identity,rr,start)
        return
    if rank==0:
        grid=source_grid(data,b.lay,sed,a.groups,baseprep.grid.edges_eV)
        # Base prep includes all-element warm emission thresholds and H/He/O
        # FS10 primary-electron boundaries. Never drop an accepted boundary.
        history=[]
        if a.adaptive:
            probes=probe_positions(dom.left,dom.right,4)
            ends=angular_targets(dom.left,dom.right,dom.source,48)
            cols,_=ray_columns(loc,dom.left,dom.right,dom.source,np.r_[probes,ends],ion_density(st0))
            grid,history=adaptive_grid(data,LAYOUT,sed,grid,cols,extra=a.adaptive_extra,
                                        tolerance=a.adaptive_tolerance,library=a.library)
        edges=grid.edges_eV
    else:edges=history=None
    edges,history=comm.bcast((edges,history),root=0)
    if np.array_equal(edges,baseprep.grid.edges_eV):prep=baseprep;src=basesrc;st,tau=st0,tau0;solver=dict(reused=True,max_residual=old["history"][0]["solver"]["max_residual"])
    else:
        prep=prepare(a,EnergyGrid(edges));src=prep.grid.bin(sed)
        require(np.array_equal(src.grid.edges_eV,edges),"unexpected threshold insertion")
        if rank==0:print(f"Solve fixed U8 shielding: {a.groups} requested, {len(edges)-1} actual groups",flush=True)
        st,tau,solver=prev.run_solve(ss,si,q,dom,ab,a,prep,src,comm)
    source_check(src,sed)
    require(np.isin(baseprep.grid.edges_eV,src.grid.edges_eV).all(),"lost accepted energy boundary")
    signature=shielding_digest(np.frombuffer(json.dumps(identity,sort_keys=True).encode(),dtype=np.uint8),src.grid.edges_eV)
    diag=prev.compact_diagnostics(out,ss,si,q,st,tau,dom,prep,src,st0,comm)
    owned=np.arange(rank,len(si),comm.size)
    locstate=PlasmaState(LAYOUT,st.temperature_K[owned],st.hydrogen_density_cm3[owned],ab,st.fractions[owned])
    rates=local_rates(prep,src,locstate,tau[owned],mesh.centers_cm[owned],dom.source,library=a.library)
    gather=comm.gather((owned,rates),root=0)
    if rank==0:
        fields={k:np.empty((len(si),*v.shape[1:])) for k,v in rates.items()}
        for rows,d in gather:
            for k,v in d.items():fields[k][rows]=v
        np.savez_compressed(out/"rates.npz",**fields,jump_keys=np.asarray(prep.branches.upward_jumps,np.int32).reshape(-1,3),
                            volume_cm3=mesh.volume_cm3,hydrogen_density_cm3=st.hydrogen_density_cm3)
        prev.save_stage(out/"final",ss,si,q,st,tau,dict(solver=solver),signature)
        report=dict(status="PASS_FREQUENCY",identity=identity,signature=signature,requested_groups=a.groups,actual_groups=len(src.photon_rate_s),
            adaptive=a.adaptive,adaptive_extra=a.adaptive_extra,adaptive_tolerance=a.adaptive_tolerance,refinement_history=history,shield_leaves=len(si),emission_leaves=131069,
            rank_count=comm.size,wall_seconds=time.monotonic()-start,solver=solver,**diag,
            source_photon_s=float(src.photon_rate_s.sum()),source_energy_erg_s=float(src.luminosity_erg_s.sum()),
            heat_diagnostic_erg_s=float(fields["heat_erg_cm3_s"]@mesh.volume_cm3),primary_diagnostic_erg_s=float(fields["primary_erg_cm3_s"]@mesh.volume_cm3),
            state_sha256=sha(out/"final/state.npz"),diagnostics_sha256=sha(out/"diagnostics.npz"),rates_sha256=sha(out/"rates.npz"),
            scope="fixed A128/U8; H/He/O direct group midpoint opacity; local FS10 primary-electron heat diagnostic, not thermal coupling or global heating ledger; full-element warm rendering one-way")
        prev.dump(out/"REPORT.json",report);print("PASS M12.10.3 frequency run; convergence audit separate",flush=True)

if __name__=="__main__":
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)

#!/usr/bin/env python3
"""M12.10.2: independently adaptive H/He/O shielding; fixed accepted A128 emission.
Shield diagnostics first; optional read-only-to-shield rendering. Direct absorption only.
"""
import argparse,csv,json,time,tempfile,shutil
from pathlib import Path
import numpy as np
from mpi4py import MPI
from scipy.sparse import csr_matrix
import run as refdriver
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import verify_xray,recipe
from extended_coverage import Recovery,sxvi_nodes,bound_model,sample_bound
from extended_integration import ResidualPopulation,source_extension_nodes
from chianti_tools.rt.bhw_amr_workstation import restrict,leaf_attenuation
from chianti_tools.rt.bhw_emission_refinement import stream_moments,select_multilevel,validate_partition,observer_mapping,sky_mapping,source_mask,shielding_digest,emissivity_gradients,gather_line
from chianti_tools.rt.bhw_coarsen import coords,flatten,PC
from chianti_tools.rt.amr_applications import LAYOUT,rate_table,bhw_solve
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.auger import AugerProbabilities
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.state import RadiationField,PlasmaState
from chianti_tools.rt.bhw_adaptive_shielding import (dyadic_mesh,row_locator,moment_hierarchy,frontier_scores,refine_stage,child_density_factor,ray_tau,observer_attenuation,probe_positions,angular_targets)
from chianti_tools.rt.bhw_amr_workstation import check_moments
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.coupled import reaction_residual
from chianti_tools.rt.sed import SED
from chianti_tools.rt import bhw_ppv as ppv,bhw_velocity_profiles as vel
from chianti_tools.synth.readers.blackholeweather import iter_blackholeweather
from chianti_tools.synth.model import _WEIGHTS
from chianti_tools.synth.line_labels import format_line_label
from chianti_tools.rt.bhw_prepare import require

N=64; HC=12398.419843320026

def plot_maps(out,name,extent,slices,los,cov,formats):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm,ListedColormap
    norms=[]
    for row in (slices,los):
        v=np.concatenate([np.asarray(x).ravel() for x in row]);good=v[np.isfinite(v)&(v>0)]
        vmax=good.max() if len(good) else 1.;vmin=vmax*1e-7
        norms.append((vmin,vmax))
    fig,ax=plt.subplots(3,3,figsize=(13,11),layout="constrained")
    for j in range(3):
        for i,arr in enumerate((slices[j],los[j],cov[j])):
            q=np.asarray(arr).T; good=q[np.isfinite(q)&(q>0)]
            if i<2:
                vmin,vmax=norms[i]
                cmap=ListedColormap(plt.get_cmap("inferno")(np.linspace(.12,1,256)));cmap.set_bad("lightgray");cmap.set_under("black")
                q=np.where(q==0,vmin*.1,np.where(q>0,np.maximum(q,vmin),q)); im=ax[i,j].imshow(q,origin="lower",extent=extent[j],cmap=cmap,norm=LogNorm(vmin,vmax))
            else:im=ax[i,j].imshow(q,origin="lower",extent=extent[j],cmap="viridis" if i==2 else "gray",vmin=0,vmax=1 if i==2 else None)
            fig.colorbar(im,ax=ax[i,j],shrink=.8,label=("erg cm$^{-3}$ s$^{-1}$","erg cm$^{-2}$ s$^{-1}$ sr$^{-1}$","Known volume / geometric volume")[i])
            ax[i,j].set_title(("Intrinsic slice","Emergent LOS","Known geometric coverage")[i]+" ("+"xyz"[j]+")")
            h,k=[x for x in range(3) if x!=j];ax[i,j].set(xlabel="xyz"[h]+" (kpc)",ylabel="xyz"[k]+" (kpc)")
    fig.suptitle(format_line_label(name)+" — fixed-T bounded RT; approximate recovery included")
    fig.supxlabel("Gray: unavailable; black: zero; partial coverage shown below.")
    for f in formats:fig.savefig(out/"figures"/(name+"."+f),dpi=130)
    plt.close(fig)

def products(out,name,j,z,wave,side,ids,cent,width,dom,t,v,volume,power,known,opacity,formats,save_ppv):
    voxel,owner,w=observer_mapping(side,ids,N)
    # power, known and volume here are [leaf, phase].
    p=power.sum(1);kv=(volume*known).sum(1)
    vv=np.zeros(N**3);pv=vv.copy();np.add.at(vv,voxel,kv[owner]*w);np.add.at(pv,voxel,p[owner]*w)
    vv=vv.reshape(N,N,N);pv=pv.reshape(N,N,N);cellvol=np.prod(dom.width(N))
    e=vel.velocity_edges(); profiles=[]; intrinsic=[]; tails=[]; unprofiled=[]; emergent=[]; slices=[]; coverage=[]; projected=[]; ext=[]; payload={}
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    fig,axes=plt.subplots(3,4,figsize=(18,11),layout="constrained")
    for axis in range(3):
        pix,own,frac=sky_mapping(side,ids,axis,N)
        att=observer_attenuation(opacity,cent,width,dom.left,dom.right,axis,pix,own,N)
        vlos=-v[own,:,axis].ravel(); sigma=vel.thermal_sigma(t[own].ravel(),_WEIGHTS[z])
        strength=(power[own]*frac[:,None]).ravel()
        weighted=(power[own]*frac[:,None]*att[:,None]).ravel()
        pixels=np.repeat(pix,3)
        eligible=(np.linalg.norm(v[own],axis=2).ravel()<.05*vel.C_KM_S)&(sigma<.05*vel.C_KM_S)
        unp=np.bincount(pixels[~eligible],weights=weighted[~eligible],minlength=N*N).reshape(N,N)
        dep=ppv.deposit(pixels[eligible],vlos[eligible],sigma[eligible],weighted[eligible],e,N*N)
        cube=dep["thermal"].reshape(N,N,-1);mom=ppv.moments(dep["raw_moments"]).reshape(5,N,N)
        pr=cube.sum((0,1));tail=dep["thermal_tails"].sum(0)
        require(np.isclose(pr.sum()+tail.sum()+unp.sum(),np.sum(p[own]*frac*att),rtol=2e-10,atol=0),"emergent PPV closure")
        require(np.isclose(strength.sum(),p.sum(),rtol=2e-12,atol=0),"intrinsic sky closure")
        intrinsic.append(p.sum());profiles.append(pr);tails.append(tail);unprofiled.append(unp.sum());emergent.append(float(np.sum(p[own]*frac*att)))
        h,k=[i for i in range(3) if i!=axis]
        ext.append([dom.left[h]/PC/1000,dom.right[h]/PC/1000,dom.left[k]/PC/1000,dom.right[k]/PC/1000])
        sl=np.take(pv,N//2,axis=axis)/cellvol;sv=np.take(vv,N//2,axis=axis)
        slices.append(np.where(sv>0,sl,np.nan)); cv=vv.sum(axis)/ (N*cellvol);coverage.append(cv)
        area=dom.width(N)[h]*dom.width(N)[k]
        projected.append(np.where(cv>0,(mom[0]+unp)/(4*np.pi*area),np.nan))
        s="xyz"[axis];payload.update({s+"_pv_horizontal":cube.sum(1),s+"_pv_vertical":cube.sum(0),s+"_moments":mom,s+"_tails":dep["thermal_tails"].reshape(N,N,2),s+"_unprofiled_power":unp})
        if save_ppv:
            sparse=csr_matrix(cube.reshape(N*N,-1));payload.update({s+"_data":sparse.data,s+"_indices":sparse.indices,s+"_indptr":sparse.indptr})
        # Full analytic moments; two position-velocity orientations retained in NPZ.
        cumulative=np.cumsum(pr);vlim=1000.
        if cumulative[-1]>0:
            ii=np.searchsorted(cumulative,cumulative[-1]*np.array([.0005,.9995]))
            vlim=max(vlim,abs(e[ii[0]]),abs(e[min(ii[1]+1,len(e)-1)]))
        for col,position,bins,direction in ((0,cube.sum(1),ext[-1][:2],h),(1,cube.sum(0),ext[-1][2:],k)):
            field=position/np.diff(e)[None,:];good=field[field>0]
            norm=LogNorm(max(good.max()*1e-7,1e-300),good.max()) if len(good) and good.max()>1e-300 else None
            m=axes[axis,col].pcolormesh(e,np.linspace(*bins,N+1),field,shading="auto",norm=norm)
            axes[axis,col].set(xlim=(-vlim,vlim),xlabel="LOS velocity (km/s)",ylabel="xyz"[direction]+" (kpc)",title=s+" PV");fig.colorbar(m,ax=axes[axis,col],label="erg s$^{-1}$ / (km/s) / pixel")
        for c,idx,label in ((2,1,"Centroid"),(3,4,"Total dispersion")):
            m=axes[axis,c].imshow(mom[idx].T,origin="lower",extent=ext[-1],cmap="coolwarm" if idx==1 else "viridis")
            axes[axis,c].set_title(s+" "+label+" (km/s)");fig.colorbar(m,ax=axes[axis,c])
    fig.suptitle(format_line_label(name)+" — emergent PV and analytic velocity moments")
    for f in formats:fig.savefig(out/"figures"/(name+"_kinematics."+f),dpi=130)
    plt.close(fig)
    plot_maps(out,name,ext,slices,projected,coverage,formats)
    np.savez_compressed(out/"maps"/(name+".npz"),slice_emissivity=slices,emergent_intensity=projected,known_geometric_fraction=coverage,intrinsic_voxel_power=pv,known_voxel_volume=vv)
    np.savez_compressed(out/"ppv"/(name+".npz"),velocity_edges_km_s=e,shape=np.array([N,N,len(e)-1]),profile=profiles,tails=tails,unprofiled_power=unprofiled,**payload)
    return [name,wave,p.sum(),*emergent,kv.sum()/np.prod(dom.right-dom.left)],np.asarray(profiles),np.asarray(tails),np.asarray(unprofiled)

ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/"frozen-references/v0.6.10-M12.10.1"
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

def state_from(T,nh,ab,f):return PlasmaState(LAYOUT,T,nh,ab,f)

def load_baseline(a,dom,receipt,src,prep,ab,line_op,wave):
    ref=a.emission_reference
    r=refdriver.read_json(ref/"REPORT.json")
    require(sha(ref/"REPORT.json")==sha(FROZEN/"m12_10_1-a128/REPORT.json"),"accepted A128 report identity")
    require(r["input_manifest"]==receipt and r["geometry"]=="adaptive" and r["finest"]==128,"accepted reference identity")
    with np.load(ref/"geometry.npz",allow_pickle=False) as z:
        side,ids,q,nuclear,total=(z[k] for k in ("side","ids","phase_moments","nuclear_excluded","native_totals"))
        validate_partition(side,ids);check_moments(q.sum(0),total)
        require(len(ids)==r["emission_leaves"] and {str(int(s)):int(np.count_nonzero(side==s)) for s in np.unique(side)}==r["leaf_histogram"],"accepted geometry inventory")
        np.testing.assert_array_equal(nuclear,source_mask(side,ids,dom,32))
        np.testing.assert_allclose(q[nuclear,:,0].sum(),r["nuclear_excluded_volume_cm3"],rtol=2e-8)
        for s in np.unique(side):
            use=side==s
            np.testing.assert_allclose(q[use,:,0].sum(1),np.prod(dom.width(int(s))),rtol=2e-8)
    with np.load(ref/"shielding.npz",allow_pickle=False) as z:
        T,nh,f,k=(z[k] for k in ("temperature_K","hydrogen_density_cm3","fractions","line_center_opacity_cm1"))
        require(shielding_digest(T,nh)==r["shield_seed_sha256"],"accepted shielding seed")
        require(shielding_digest(T,nh,z["energy_edges_eV"],z["optical_depth"],f[2],k)==r["shield_state_sha256"],"accepted shielding state")
        np.testing.assert_array_equal(z["energy_edges_eV"],src.grid.edges_eV)
        tau=z["optical_depth"]
    st=state_from(T,nh,ab,f[2])
    energies=HC/wave
    actual=line_op.opacity(st,backend="numpy")[:,np.searchsorted(line_op.grid.edges_eV,energies,side="right")-1]
    np.testing.assert_allclose(actual,k,rtol=2e-12,atol=0)
    return side,ids,q,nuclear,total,st,tau,r

def hydro(q,dom):
    m=q.sum(1)
    require(np.all(m[:,:3]>0),"positive shield hydro moments")
    return m[:,2]/m[:,1],m[:,1]/m[:,0]/dom.mass_per_H

def save_stage(path,side,ids,q,st,tau,report,signature):
    require(not path.exists(),"fresh stage")
    tmp=Path(tempfile.mkdtemp(prefix=".stage-",dir=path.parent))
    try:
        np.savez_compressed(tmp/"state.npz",side=side,ids=ids,phase_moments=q,temperature_K=st.temperature_K,
            hydrogen_density_cm3=st.hydrogen_density_cm3,fractions=st.fractions,optical_depth=tau)
        dump(tmp/"REPORT.json",dict(report,signature=signature,state_sha256=sha(tmp/"state.npz")))
        tmp.rename(path)
    finally:
        if tmp.exists():shutil.rmtree(tmp)

def load_stage(path,signature,ab,dom):
    r=refdriver.read_json(path/"REPORT.json")
    require(r["signature"]==signature and sha(path/"state.npz")==r["state_sha256"],"stage receipt identity")
    with np.load(path/"state.npz",allow_pickle=False) as z:
        side,ids,q=z["side"],z["ids"],z["phase_moments"]
        validate_partition(side,ids);T,nh=hydro(q,dom)
        np.testing.assert_array_equal(T,z["temperature_K"]);np.testing.assert_array_equal(nh,z["hydrogen_density_cm3"])
        st=state_from(T,nh,ab,z["fractions"]);tau=z["optical_depth"]
    return side,ids,q,st,tau,r

def run_solve(side,ids,q,dom,ab,a,prep,src,comm):
    mesh=dyadic_mesh(dom,side,ids);T,nh=hydro(q,dom)
    rates=rate_table(a.atomic_root,T,extended=True)
    states,rt,r=bhw_solve(mesh,T,nh,ab,rates,prep,src,dom.source,a.library,comm)
    require(r["max_residual"]<=1e-7 and r["angular_energy_closure"]<=1e-10,"shielding solver gate")
    return states[2],rt["optical_depth"],r

def compact_diagnostics(out,side,ids,q,st,tau,dom,prep,src,base,comm):
    mesh=dyadic_mesh(dom,side,ids);n=int(side.max());loc=row_locator(side,ids,n)
    # Same physical locations and sky directions for all configurations.
    pts=probe_positions(dom.left,dom.right,16);ends=angular_targets(dom.left,dom.right,dom.source,48)
    targets=np.r_[pts,ends,mesh.centers_cm];owned=np.arange(comm.rank,len(targets),comm.size)
    tt,err=ray_tau(loc,mesh,dom.source,targets[owned],st,prep.energy.opacity)
    gathered=comm.gather((owned,tt,err),root=0)
    if comm.rank!=0:return None
    all_tau=np.empty((len(targets),len(src.photon_rate_s)))
    for ix,v,e in gathered:all_tau[ix]=v
    center=all_tau[len(pts)+len(ends):];err=max(x[2] for x in gathered)
    center_error=float(np.max(np.abs(center-tau)/np.maximum(1,np.abs(tau)),initial=0))
    require(center_error<=2e-10,"independent segment traversal versus accepted center solver")
    probe=all_tau[:len(pts)];angular=all_tau[len(pts):len(pts)+len(ends)]
    trans=np.exp(-angular);absorbed=-np.expm1(-angular)
    closure=float(np.max(np.abs(trans+absorbed-1)))
    require(closure<=2e-12,"per-direction photon/energy closure")
    # Compact voxel owner + leaf fractions allows independent volume/pointwise comparisons.
    np.savez_compressed(out/"diagnostics.npz",probe_tau=probe,angular_tau=angular,
        photon_rate_s=src.photon_rate_s,luminosity_erg_s=src.luminosity_erg_s,energy_edges_eV=src.grid.edges_eV,
        side=side,ids=ids,fractions=st.fractions,phase_moments=q)
    return dict(ray_length_error=err,center_tau_error=center_error,angular_fraction_closure=closure,
        escaped_energy_erg_s=float(np.mean(trans,axis=0)@src.luminosity_erg_s),
        absorbed_energy_erg_s=float(np.mean(absorbed,axis=0)@src.luminosity_erg_s),
        escaped_photon_s=float(np.mean(trans,axis=0)@src.photon_rate_s),
        absorbed_photon_s=float(np.mean(absorbed,axis=0)@src.photon_rate_s))

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("snapshot","inputs","chianti-root","atomic-root","library","emission-reference","out-dir"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--shield-geometry",choices=("uniform","adaptive"),default="adaptive")
    p.add_argument("--shield-finest",type=int,choices=(8,16,32,64),default=32)
    p.add_argument("--shield-max-leaves",type=int,default=8192)
    p.add_argument("--tau-threshold",type=float,default=.02)
    p.add_argument("--front-threshold",type=float,default=.05)
    p.add_argument("--groups",type=int,choices=(64,),default=64)
    p.add_argument("--resume",action="store_true",help="resume complete shield stages in this output directory")
    p.add_argument("--render-from",type=Path,help="render full-33 using a completed shield run; no new shield solve")
    p.add_argument("--formats",nargs="+",choices=("png","pdf"),default=["png"])
    p.add_argument("--save-ppv",action="store_true")
    a=p.parse_args()
    require(not a.render_from or not a.resume,"render output must be new")
    require(0<a.tau_threshold<=1 and 0<a.front_threshold<=1,"refinement thresholds")
    require(a.shield_geometry!="adaptive" or 512<=a.shield_max_leaves<=a.shield_finest**3,"adaptive budget")
    for key in ("snapshot","inputs","chianti_root","atomic_root","library","emission_reference"):
        setattr(a,key,getattr(a,key).resolve(strict=True))
    out=a.out_dir.resolve()
    require(not any(out.is_relative_to(x) or x.is_relative_to(out) for x in (a.snapshot,a.inputs,a.atomic_root,a.chianti_root,a.emission_reference)),"independent output directory")
    if a.render_from:
        a.render_from=a.render_from.resolve(strict=True)
        require(not out.is_relative_to(a.render_from) and not a.render_from.is_relative_to(out),"render independent of shielding run")
    ref=manifest();meta=ref["physical_input_metadata"]
    f=refdriver.read_json(a.inputs/"prepared.json");g=refdriver.read_json(a.inputs/"illumination.json")
    dom=refdriver.domain_from(f,g);sedpath=ROOT/"examples/sed/pg1211_spectrum.dat"
    if rank==0:
        require(sha(a.snapshot)==ref["snapshot_sha256"]==f["snapshot_sha256"],"snapshot identity")
        require(sha(sedpath)==meta["sed_sha256"],"SED identity")
        receipt=verify_inputs(a.inputs)
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==ref["restored_manifest_sha256"],"atomic manifest")
        atomic=refdriver.read_json(a.atomic_root/"RESTORED-DATA-SHA256.json")
        require(all(sha(a.atomic_root/k)==v["sha256"] for k,v in atomic["files"].items()),"restored atomic members")
        verify_xray(a.chianti_root,recipe())
        identity=dict(snapshot_sha256=ref["snapshot_sha256"],sed_sha256=sha(sedpath),input_manifest=receipt,
            library_sha256=sha(a.library),emission_report_sha256=sha(a.emission_reference/"REPORT.json"),
            emission_geometry_sha256=sha(a.emission_reference/"geometry.npz"),baseline_shield_sha256=sha(a.emission_reference/"shielding.npz"),
            source_sha256={str(x.relative_to(ROOT)):sha(x) for x in (Path(__file__).resolve(),ROOT/"src/chianti_tools/rt/bhw_adaptive_shielding.py",ROOT/"src/chianti_tools/rt/amr_pie.py",ROOT/"src/chianti_tools/rt/amr_applications.py")})
        signature=shielding_digest(np.frombuffer(json.dumps(dict(identity,geometry=a.shield_geometry,finest=a.shield_finest,cap=a.shield_max_leaves,tau=a.tau_threshold,front=a.front_threshold,ranks=comm.size),sort_keys=True).encode(),dtype=np.uint8))
        if a.resume:
            require(out.is_dir() and not (out/"REPORT.json").exists(),"resume unfinished run only")
            require(refdriver.read_json(out/"RUN.json")["signature"]==signature,"resume signature")
        else:
            out.mkdir(parents=True,exist_ok=False);dump(out/"RUN.json",dict(signature=signature,**identity))
    else:identity=signature=None
    identity,signature=comm.bcast((identity,signature),root=0)
    b=refdriver.rates(a.inputs,a.atomic_root)
    ab=np.array([b.ab[b.lay.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    wave=np.asarray(meta["wavelength_A"])
    data=PhotoCrossSections(a.atomic_root)
    grid=EnergyGrid.logarithmic(13.6,13600,a.groups).with_thresholds(data.thresholds(b.lay,model="subshell"))
    en=PreparedRadialEnergy(a.atomic_root,LAYOUT,grid,mode="fs10",library=a.library)
    prep=PreparedBranchRadial(a.atomic_root,en,allow_missing_auger_single=True)
    src=prep.grid.bin(SED.from_shape(sedpath,format="nu_nuFnu",ionizing_luminosity_erg_s=1.567e45))
    energies=HC/wave;lg=EnergyGrid(np.unique(np.r_[energies*(1-1e-6),energies*(1+1e-6)]))
    line_op=PreparedIonicOpacity(a.atomic_root,LAYOUT,lg,model="subshell",align_thresholds=True,library=a.library)
    if rank==0:
        emit_side,emit_ids,emit_q,nuclear,total,baseline,baseline_tau,old=load_baseline(a,dom,identity["input_manifest"],src,prep,ab,line_op,wave)
    else:emit_side=emit_ids=emit_q=nuclear=total=baseline=baseline_tau=old=None
    total,baseline,baseline_tau,old=comm.bcast((total,baseline,baseline_tau,old),root=0)
    if a.render_from:
        if rank==0:
            rr=refdriver.read_json(a.render_from/"REPORT.json")
            require(rr["status"]=="PASS_SHIELDING" and all(rr["identity"][k]==v for k,v in identity.items()),"shield render identity")
            side,ids,q,st,tau,_=load_stage(a.render_from/"final",rr["signature"],ab,dom)
            require(sha(a.render_from/"final/state.npz")==rr["state_sha256"],"final state identity")
        else:side=ids=q=st=tau=rr=None
        side,ids,q,st,tau,rr=comm.bcast((side,ids,q,st,tau,rr),root=0)
        render(a,out,comm,dom,emit_side,emit_ids,emit_q,nuclear,side,ids,st,prep,src,line_op,wave,b,data,meta,identity,rr,start)
        return
    # Reuse baseline without a population solve. New shield hydro is obtained
    # from independent native moments, not phase averages of emission leaves.
    if rank==0:
        print("Prepare independent native shielding moments",flush=True)
        nmax=a.shield_finest
        _,sm,native,native_count=stream_moments(iter_blackholeweather(a.snapshot,chunk_size=65536),dom,64)
        check_moments(native,total)
        require(native_count==old["native_cells"],"native count")
        n=64
        while n>nmax:sm=restrict(sm,n);n//=2
        grids=moment_hierarchy(sm,nmax)
        t0,h0=hydro(grids[8],dom)
        require(shielding_digest(t0,h0)==old["shield_seed_sha256"],"exact accepted seed")
    else:grids=None
    history=[]
    if a.shield_geometry=="uniform":
        n=a.shield_finest;side=np.full(n**3,n,np.int32);ids=np.arange(n**3)
        q=comm.bcast(grids[n] if rank==0 else None,root=0)
        if n==8:st,tau,r=baseline,baseline_tau,dict(reused=True,max_residual=old["max_residual"],angular_energy_closure=old["angular_energy_closure"])
        else:
            if rank==0:print(f"Solve Uniform{n}, {len(ids)} shielding cells",flush=True)
            st,tau,r=run_solve(side,ids,q,dom,ab,a,prep,src,comm)
        history.append(dict(level=n,leaves=len(ids),solver=r))
    else:
        side=np.full(512,8,np.int32);ids=np.arange(512);q=comm.bcast(grids[8] if rank==0 else None,root=0)
        st,tau=baseline,baseline_tau
        history.append(dict(level=8,leaves=512,solver=dict(reused=True)))
        level=8
        while level<a.shield_finest:
            if rank==0:
                mesh=dyadic_mesh(dom,side,ids);loc=row_locator(side,ids,level)
                scores,opaque,front=frontier_scores(side,ids,mesh,loc,st.fractions,prep.energy.opacity.opacity(st,backend="numpy"),
                    src.photon_rate_s,a.tau_threshold,a.front_threshold,child_density_factor(side,ids,grids,level))
                ns,ni,nq,h=refine_stage(side,ids,grids,scores,level,a.shield_max_leaves,(a.shield_finest//level).bit_length()-1)
                h.update(max_optical_indicator=float(opaque.max()),max_front_indicator=float(front.max()))
            else:ns=ni=nq=h=None
            ns,ni,nq,h=comm.bcast((ns,ni,nq,h),root=0)
            if not h["split"]:
                history.append(dict(level=2*level,leaves=len(ids),**h));break
            side,ids,q=ns,ni,nq;level*=2
            stage=out/f"stage-{level}"
            restored=comm.bcast((stage/"REPORT.json").is_file() if rank==0 else None,root=0)
            if restored:
                require(a.resume,"unexpected stage")
                if rank==0:
                    ss,ii,qq,st,tau,r=load_stage(stage,signature,ab,dom)
                    np.testing.assert_array_equal(side,ss);np.testing.assert_array_equal(ids,ii);np.testing.assert_array_equal(q,qq)
                else:st=tau=r=None
                st,tau,r=comm.bcast((st,tau,r),root=0)
            else:
                if rank==0:print(f"Adaptive shielding level {level}: {len(ids)} leaves ({h['split']} splits)",flush=True)
                st,tau,r=run_solve(side,ids,q,dom,ab,a,prep,src,comm)
                if rank==0:save_stage(stage,side,ids,q,st,tau,r,signature)
            history.append(dict(level=level,leaves=len(ids),solver=r,**h))
    diag=compact_diagnostics(out,side,ids,q,st,tau,dom,prep,src,baseline,comm)
    if rank==0:
        if (out/"final").exists():
            require(a.resume,"unexpected final stage")
            ss,ii,qq,ss0,tt,_=load_stage(out/"final",signature,ab,dom)
            for x,y in ((ss,side),(ii,ids),(qq,q),(ss0.fractions,st.fractions),(tt,tau)):np.testing.assert_array_equal(x,y)
        else:save_stage(out/"final",side,ids,q,st,tau,dict(status="PASS"),signature)
        report=dict(status="PASS_SHIELDING",identity=identity,signature=signature,geometry=a.shield_geometry,requested_finest=a.shield_finest,
            leaf_histogram={str(int(s)):int(np.count_nonzero(side==s)) for s in np.unique(side)},leaves=len(ids),
            rank_count=comm.size,actual_groups=len(src.photon_rate_s),wall_seconds=time.monotonic()-start,
            state_sha256=sha(out/"final/state.npz"),diagnostics_sha256=sha(out/"diagnostics.npz"),history=history,**diag,
            scope="H/He/O direct center-ray fixed-temperature shielding; independent ray and angular moment closure, not global volume-deposition conservation; no diffuse/thermal feedback")
        dump(out/"REPORT.json",report);print("PASS M12.10.2 shielding; resolution audit separate",flush=True)

def render(a,out,comm,dom,side,ids,q,nuclear,ss,si,st,prep,src,line_op,wave,b,data,meta,identity,rr,start):
    rank=comm.rank
    side,ids,q,nuclear=comm.bcast((side,ids,q,nuclear),root=0)
    mesh=dyadic_mesh(dom,ss,si);loc=row_locator(ss,si,int(ss.max()))
    if rank==0:
        for x in ("maps","ppv","figures"):(out/x).mkdir()
        sx=sxvi_nodes(a.chianti_root);sources=source_extension_nodes(a.chianti_root,bound_model,sample_bound)
    else:sx=sources=None
    sx,sources=comm.bcast((sx,sources),root=0)
    model=refdriver.Lines(a.inputs,a.chianti_root,b)
    require(model.names==meta["line_names"] and model.z==meta["atomic_numbers"],"full-33 identities")
    recover=Recovery(model,sx);recover.source_nodes=sources
    residual=ResidualPopulation(a.atomic_root,model.cie,b.lay,b.ab)
    branch=AugerProbabilities(a.atomic_root/"auger/table2").kernels(data,b.lay,prep.grid,missing="single",library=a.library)
    k=line_op.opacity(st,backend="numpy")[:,np.searchsorted(line_op.grid.edges_eV,HC/wave,side="right")-1]
    cent=np.empty((len(ids),3));width=np.empty_like(cent)
    for n in np.unique(side):
        mask=side==n;cent[mask]=dom.center(ids[mask],int(n));width[mask]=dom.width(int(n))
    vol=q[:,:,0];mass=q[:,:,1];t=np.divide(q[:,:,2],mass,out=np.ones_like(mass),where=mass>0)
    dens=np.divide(mass,vol,out=np.zeros_like(mass),where=vol>0)/dom.mass_per_H
    v=np.divide(q[:,:,3:],mass[:,:,None],out=np.zeros_like(q[:,:,3:]),where=mass[:,:,None]>0)/1e5
    idx=np.arange(rank,len(ids),comm.size);pp=np.zeros((len(idx),3,33));kk=np.zeros(pp.shape,bool);approx=np.zeros(33)
    warmerr=0.;warmstation=0.;rayerr=0.
    for phase in range(3):
        use=np.flatnonzero((vol[idx,phase]>0)&~nuclear[idx])
        for i in range(0,len(use),128):
            u=use[i:i+128];l=idx[u];tt=t[l,phase];nn=dens[l,phase];vv=vol[l,phase]
            if phase==1:
                c,r=b.rt.evaluate_balance(tt)
                tau,e=ray_tau(loc,mesh,dom.source,cent[l],st,prep.energy.opacity)
                rayerr=max(rayerr,e);atten=np.exp(-tau)
                area=4*np.pi*np.sum((cent[l]-dom.source)**2,axis=1)
                rf=RadiationField(src.grid.edges_eV,atten*src.photon_rate_s/area[:,None],atten*src.luminosity_erg_s/area[:,None])
                adj,jump=branch.rates(rf,library=a.library)
                eq=solve_equilibrium(b.lay,tt,nn,b.ab,c,r,photoionization_s=adj,upward_jumps=branch.upward_jumps,jump_rates_s=jump,library=a.library)
                ff,ne=eq.state.fractions,eq.electron_density_cm3;warmerr=max(warmerr,float(np.max(eq.relative_charge_error)))
                warmstation=max(warmstation,float(np.max(reaction_residual(eq.state,ne,c,r,adj,branch.upward_jumps,jump,(),np.empty((len(tt),0))))))
            else:ff,ne=residual.evaluate(tt,nn)
            d=model.evaluate(tt,nn,ne,ff,vv,hot=phase!=1)
            extra,ok=recover.evaluate(tt,nn,ne,ff,vv,d["known"])
            pp[u,phase]=d["power"]+extra;kk[u,phase]=d["known"]|ok;approx+=extra.sum(0)
    gather=comm.gather((approx,warmerr,warmstation,rayerr),root=0)
    if rank==0:
        ap=np.sum([x[0] for x in gather],axis=0);err=max(x[1] for x in gather);station=max(x[2] for x in gather);re=max(x[3] for x in gather)
        require(err<=1e-7 and station<=1e-7 and re<=2e-12,"warm/ray closure")
    rows=[]
    for base in range(0,33,comm.size):
        pair=None
        for owner in range(min(comm.size,33-base)):
            j=base+owner;result=gather_line(comm,pp[:,:,j],kk[:,:,j],len(ids),owner)
            if rank==owner:pair=result
        j=base+rank
        if pair is not None:
            print(f"Rank {rank}: {model.names[j]}",flush=True)
            rows.append((j,*products(out,model.names[j],j,model.z[j],wave[j],side,ids,cent,width,dom,t,v,vol,*pair,k[:,j][loc],a.formats,a.save_ppv)))
        comm.Barrier()
    rows=comm.gather(rows,root=0)
    if rank==0:
        rows=sorted([y for x in rows for y in x]);require(len(rows)==33,"line inventory")
        with (out/"selected_line_spectrum.csv").open("w") as stream:
            writer=csv.writer(stream);writer.writerow(("line","wavelength_A","intrinsic_erg_s","emergent_x_isotropic_equiv_erg_s","emergent_y_isotropic_equiv_erg_s","emergent_z_isotropic_equiv_erg_s","known_geometric_fraction","approximate_recovery_erg_s"))
            writer.writerows([r+[ap[j]] for j,r,_,_,_ in rows])
        np.savez_compressed(out/"velocity_profiles.npz",line_names=model.names,wavelength_A=wave,velocity_edges_km_s=vel.velocity_edges(),profiles=[r[2] for r in rows],tails=[r[3] for r in rows],unprofiled_power=[r[4] for r in rows])
        dump(out/"REPORT.json",dict(status="PASS_RENDER",identity=identity,shield_state_sha256=rr["state_sha256"],shield_report_sha256=sha(a.render_from/"REPORT.json"),
            emission_leaves=len(ids),rank_count=comm.size,warm_charge_error=err,warm_stationarity_residual=station,ray_length_error=re,wall_seconds=time.monotonic()-start,
            scope="fixed accepted A128 phase moments; segment-resolved source rays at emission centers and axial sky-tile absorption; H/He/O shielding only; one-way full-element warm PIE and residual CIE"))
        print("PASS M12.10.2 full-33 render",flush=True)

if __name__=="__main__":
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)

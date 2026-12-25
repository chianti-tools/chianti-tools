#!/usr/bin/env python3
"""M12.9.7 bounded full-33 BHW: Uniform64 or adaptive 32/64 emission;
coupled H/He/O shielding on a smaller mesh. Fixed hydro T, direct absorption.
No native-scale solve, diffuse feedback or new atomic qualification.
"""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
from mpi4py import MPI
from scipy.sparse import csr_matrix
import run as refdriver
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import verify_xray,recipe
from extended_coverage import Recovery,sxvi_nodes,bound_model,sample_bound
from extended_integration import ResidualPopulation,source_extension_nodes
from chianti_tools.rt.bhw_amr_workstation import phase_moments,restrict,select_leaves,observer_mapping,sky_mapping,leaf_attenuation
from chianti_tools.rt.bhw_coarsen import coords,flatten,PC
from chianti_tools.rt.amr_applications import LAYOUT,rate_table,bhw_solve
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.auger import AugerProbabilities
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.state import RadiationField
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
    vv=np.zeros(N**3);pv=vv.copy();vv[voxel]=kv[owner]*w;pv[voxel]=p[owner]*w
    vv=vv.reshape(N,N,N);pv=pv.reshape(N,N,N);cellvol=np.prod(dom.width(N))
    e=vel.velocity_edges(); profiles=[]; intrinsic=[]; tails=[]; unprofiled=[]; emergent=[]; slices=[]; coverage=[]; projected=[]; ext=[]; payload={}
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    fig,axes=plt.subplots(3,4,figsize=(18,11),layout="constrained")
    for axis in range(3):
        pix,own,frac=sky_mapping(side,ids,axis,N)
        att=leaf_attenuation(opacity,cent,width,dom.left,dom.right,axis)
        vlos=-v[own,:,axis].ravel(); sigma=vel.thermal_sigma(t[own].ravel(),_WEIGHTS[z])
        strength=(power[own]*frac[:,None]).ravel()
        weighted=(power[own]*frac[:,None]*att[own,None]).ravel()
        pixels=np.repeat(pix,3)
        eligible=(np.linalg.norm(v[own],axis=2).ravel()<.05*vel.C_KM_S)&(sigma<.05*vel.C_KM_S)
        unp=np.bincount(pixels[~eligible],weights=weighted[~eligible],minlength=N*N).reshape(N,N)
        dep=ppv.deposit(pixels[eligible],vlos[eligible],sigma[eligible],weighted[eligible],e,N*N)
        cube=dep["thermal"].reshape(N,N,-1);mom=ppv.moments(dep["raw_moments"]).reshape(5,N,N)
        pr=cube.sum((0,1));tail=dep["thermal_tails"].sum(0)
        require(np.isclose(pr.sum()+tail.sum()+unp.sum(),np.sum(p*att),rtol=2e-10,atol=0),"emergent PPV closure")
        require(np.isclose(strength.sum(),p.sum(),rtol=2e-12,atol=0),"intrinsic sky closure")
        intrinsic.append(p.sum());profiles.append(pr);tails.append(tail);unprofiled.append(unp.sum());emergent.append(float(np.sum(p*att)))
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

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("snapshot","inputs","chianti-root","atomic-root","library","out-dir","sed"):
        p.add_argument("--"+key,type=Path,required=key!="sed")
    p.add_argument("--geometry",choices=("uniform","adaptive"),default="uniform")
    p.add_argument("--max-leaves",type=int,default=131072)
    p.add_argument("--shield-side",type=int,choices=(4,8,16),default=8)
    p.add_argument("--groups",type=int,default=64);p.add_argument("--formats",nargs="+",choices=("png","pdf"),default=["png"])
    p.add_argument("--reference-spectrum",type=Path,help="accepted v0.6.8 extended CSV or Uniform64 M12.9.7 CSV for descriptive comparison")
    p.add_argument("--compact-ppv",action="store_true",help="retain PV, moments and profiles; omit sparse cubes")
    a=p.parse_args()
    require(8<=a.groups<=256,"requested groups 8..256")
    if a.reference_spectrum is not None:require(a.reference_spectrum.is_file(),"reference spectrum file required")
    for key in ("snapshot","inputs","chianti_root","atomic_root","library"):
        setattr(a,key,getattr(a,key).resolve(strict=True))
    out=a.out_dir.resolve();ref=manifest();meta=ref["physical_input_metadata"]
    f=refdriver.read_json(a.inputs/"prepared.json");g=refdriver.read_json(a.inputs/"illumination.json")
    dom=refdriver.domain_from(f,g)
    sedpath=a.sed or Path(__file__).resolve().parents[1]/"sed/pg1211_spectrum.dat"
    if rank==0:
        require(not out.exists() and not any(out.is_relative_to(q) or q.is_relative_to(out) for q in (a.inputs,a.chianti_root,a.atomic_root,a.snapshot)),"fresh independent output directory")
        require(sha(a.snapshot)==ref["snapshot_sha256"]==f["snapshot_sha256"],"reference snapshot identity")
        require(sha(sedpath)==meta["sed_sha256"],"reference SED identity")
        receipt=verify_inputs(a.inputs)
        require(sha(a.atomic_root/"RESTORED-DATA-SHA256.json")==ref["restored_manifest_sha256"],"restored atomic manifest")
        atomic=refdriver.read_json(a.atomic_root/"RESTORED-DATA-SHA256.json")
        require(all(sha(a.atomic_root/k)==v["sha256"] for k,v in atomic["files"].items()),"restored atomic members")
        verify_xray(a.chianti_root,recipe())
        for x in ("maps","ppv","figures"):(out/x).mkdir(parents=True,exist_ok=False)
        print("Stream native snapshot into phase-separated Uniform64 moments",flush=True)
        sums,total,count=phase_moments(iter_blackholeweather(a.snapshot,chunk_size=65536),dom)
        side,ids,q=select_leaves(sums,dom,a.geometry,a.max_leaves)
        sm=sums;n=N
        while n>a.shield_side:sm=restrict(sm,n);n//=2
        sm=sm.sum(1);del sums
        print(f"{a.geometry}: {len(ids)} emission leaves, {n**3} shielding cells",flush=True)
    else:side=ids=q=sm=total=count=receipt=None
    side,ids,q,sm,total,count,receipt=comm.bcast((side,ids,q,sm,total,count,receipt),root=0)
    b=refdriver.rates(a.inputs,a.atomic_root)
    model=refdriver.Lines(a.inputs,a.chianti_root,b)
    require(model.names==meta["line_names"] and model.z==meta["atomic_numbers"],"full-33 identities")
    wave=np.asarray(meta["wavelength_A"])
    if rank==0:
        sx=sxvi_nodes(a.chianti_root);sources=source_extension_nodes(a.chianti_root,bound_model,sample_bound)
    else:sx=sources=None
    sx,sources=comm.bcast((sx,sources),root=0)
    recover=Recovery(model,sx);recover.source_nodes=sources
    residual=ResidualPopulation(a.atomic_root,model.cie,b.lay,b.ab)
    mesh=LeafMesh.uniform(dom.left,dom.right,[a.shield_side]*3)
    T=sm[:,2]/sm[:,1];nh=sm[:,1]/sm[:,0]/dom.mass_per_H
    ab=np.array([b.ab[b.lay.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    data=PhotoCrossSections(a.atomic_root)
    grid=EnergyGrid.logarithmic(13.6,13600,a.groups).with_thresholds(data.thresholds(b.lay,model="subshell"))
    en=PreparedRadialEnergy(a.atomic_root,LAYOUT,grid,mode="fs10",library=a.library)
    prep=PreparedBranchRadial(a.atomic_root,en,allow_missing_auger_single=True)
    src=prep.grid.bin(SED.from_shape(sedpath,format="nu_nuFnu",ionizing_luminosity_erg_s=1.567e45))
    branch=AugerProbabilities(a.atomic_root/"auger/table2").kernels(data,b.lay,prep.grid,missing="single",library=a.library)
    rates=rate_table(a.atomic_root,T,extended=True)
    if rank==0:print("Coupled coarse H/He/O direct PIE shielding",flush=True)
    states,rt,report=bhw_solve(mesh,T,nh,ab,rates,prep,src,dom.source,a.library,comm)
    require(report["max_residual"]<=1e-7 and report["angular_energy_closure"]<=1e-10,"shielding qualification")
    # Observer line-center bound-free opacity on the same coarse H/He/O state;
    # threshold aligned narrow bins, not a line resonance or scattering model.
    energies=HC/wave
    lg=EnergyGrid(np.unique(np.r_[energies*(1-1e-6),energies*(1+1e-6)]))
    op=PreparedIonicOpacity(a.atomic_root,LAYOUT,lg,model="subshell",align_thresholds=True,library=a.library)
    k=op.opacity(states[2],backend="numpy")[:,np.searchsorted(op.grid.edges_eV,energies,side="right")-1]
    cent=np.empty((len(ids),3));width=np.empty_like(cent);nuclear=np.zeros(len(ids),bool)
    for n in np.unique(side):
        mask=side==n;cent[mask]=dom.center(ids[mask],int(n));width[mask]=dom.width(int(n));nuclear[mask]=dom.intersection(ids[mask],int(n))
    parent=flatten(np.floor((cent-dom.left)/dom.width(a.shield_side)).astype(int),a.shield_side)
    vol=q[:,:,0];mass=q[:,:,1];t=np.divide(q[:,:,2],mass,out=np.ones_like(mass),where=mass>0)
    dens=np.divide(mass,vol,out=np.zeros_like(mass),where=vol>0)/dom.mass_per_H
    v=np.divide(q[:,:,3:],mass[:,:,None],out=np.zeros_like(q[:,:,3:]),where=mass[:,:,None]>0)/1e5
    # Project coarse radiation attenuation onto leaf centers; warm full-element
    # branch-only equilibrium; residual CIE for cold/hot, no hidden T clipping.
    idx=np.arange(rank,len(ids),comm.size); pp=np.zeros((len(idx),3,33));kk=np.zeros(pp.shape,bool);approx=np.zeros(33)
    warmerr=0.;warmstation=0.
    for phase in range(3):
        use=np.flatnonzero((vol[idx,phase]>0)&~nuclear[idx])
        for i in range(0,len(use),128):
            u=use[i:i+128];l=idx[u];tt=t[l,phase];nn=dens[l,phase];vv=vol[l,phase]
            if phase==1:
                c,r=b.rt.evaluate_balance(tt);atten=np.exp(-rt["optical_depth"][parent[l]])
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
        print(f"Rank {rank}: phase {phase} {len(use)} emitting leaves",flush=True)
    gather=comm.gather((idx,pp,kk,approx,warmerr,warmstation),root=0)
    if rank==0:
        power=np.zeros((len(ids),3,33));known=np.zeros(power.shape,bool);ap=np.zeros(33);err=0.;station=0.
        for ind,x,y,aa,ee,ss in gather:power[ind]=x;known[ind]=y;ap+=aa;err=max(err,ee);station=max(station,ss)
        del gather
        require(err<=1e-7 and station<=1e-7,"warm charge/stationarity closure")
        np.savez_compressed(out/"geometry.npz",side=side,ids=ids,center_cm=cent,width_cm=width,phase_moments=q,native_totals=total,nuclear_excluded=nuclear)
        np.savez_compressed(out/"shielding.npz",temperature_K=T,hydrogen_density_cm3=nh,energy_edges_eV=src.grid.edges_eV,**rt)
    else:power=known=ap=err=None
    # Broadcast one line per owner rather than replicate the entire power tensor
    # on every rank. Each batch renders at most one line per MPI rank.
    rows=[]
    for base in range(0,33,comm.size):
        if rank==0:send=[(power[:,:,j],known[:,:,j]) if j<33 else None for j in range(base,base+comm.size)]
        else:send=None
        pair=comm.scatter(send,root=0);j=base+rank
        if pair is not None:
            print(f"Rank {rank}: {model.names[j]}",flush=True)
            rows.append((j,*products(out,model.names[j],j,model.z[j],wave[j],side,ids,cent,width,dom,t,v,vol,*pair,k[:,j].reshape((a.shield_side,)*3),a.formats,not a.compact_ppv)))
        comm.Barrier()
    rows=comm.gather(rows,root=0)
    if rank==0:
        rows=sorted([y for x in rows for y in x]);require(len(rows)==33,"line product inventory")
        with (out/"selected_line_spectrum.csv").open("w") as stream:
            writer=csv.writer(stream);writer.writerow(("line","wavelength_A","intrinsic_erg_s","emergent_x_isotropic_equiv_erg_s","emergent_y_isotropic_equiv_erg_s","emergent_z_isotropic_equiv_erg_s","known_geometric_fraction","approximate_recovery_erg_s"))
            writer.writerows([r+[ap[j]] for j,r,_,_,_ in rows])
        np.savez_compressed(out/"velocity_profiles.npz",line_names=model.names,wavelength_A=wave,velocity_edges_km_s=vel.velocity_edges(),profiles=[r[2] for r in rows],tails=[r[3] for r in rows],unprofiled_power=[r[4] for r in rows])
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(1,2,figsize=(12,4),layout="constrained")
        lum=np.array([r[1][2:6] for r in rows])
        for i,label in enumerate(("Intrinsic","Emergent x","Emergent y","Emergent z")):
            good=lum[:,i]>0;ax[0].loglog(wave[good],lum[good,i],".",label=label)
        ax[0].set(xlabel="Wavelength (Å)",ylabel="Selected-line isotropic-equivalent power (erg/s)");ax[0].legend()
        for line in ("OIII_5007","Halpha","SXV_z","FeXXVI_Lyalpha1"):
            j=model.names.index(line);ax[1].stairs(rows[j][2][0]/np.diff(vel.velocity_edges()),vel.velocity_edges(),label=format_line_label(line))
        ax[1].set(xlabel="LOS velocity x (km/s)",ylabel="Power per km/s",xlim=(-2500,2500));ax[1].legend()
        for fmt in a.formats:fig.savefig(out/"figures"/("selected_spectrum_profiles."+fmt),dpi=150)
        plt.close(fig)
        if a.reference_spectrum:
            with a.reference_spectrum.open() as fp:previous={r["line"]:r for r in csv.DictReader(fp)}
            require(set(previous)==set(model.names),"comparison must contain exactly the same 33 lines")
            with (out/"reference_comparison.csv").open("w") as fp:
                w=csv.writer(fp);w.writerow(("line","reference_intrinsic_erg_s","new_intrinsic_erg_s","ratio"))
                for j,r,_,_,_ in rows:
                    old=previous[r[0]];prior=float(old.get("combined_power_erg_s",old.get("intrinsic_erg_s","nan")))
                    require(np.isfinite(prior) and prior>=0,"invalid comparison power")
                    w.writerow((r[0],prior,r[2],r[2]/prior if prior>0 else ""))
        fig,ax=plt.subplots(1,3,figsize=(12,4),layout="constrained")
        nn=a.shield_side
        for target,field,label in zip(ax,(T,rt["fractions"][2,:,1],np.linalg.norm(rt["force_absorption_dyn_cm3"],axis=1)),("Hydro T (K)","H II fraction","Direct absorption force (dyn cm$^{-3}$)")):
            im=target.imshow(field.reshape((nn,)*3)[nn//2].T,origin="lower");target.set_title(label);fig.colorbar(im,ax=target)
        for fmt in a.formats:fig.savefig(out/"figures"/("shielding_force."+fmt),dpi=140)
        plt.close(fig)
        report.update(status="PASS",geometry=a.geometry,emission_leaves=len(ids),shield_side=a.shield_side,requested_groups=a.groups,actual_groups=len(src.grid.edges_eV)-1,native_cells=count,wall_seconds=time.monotonic()-start,rank_count=comm.size,
            snapshot_sha256=ref["snapshot_sha256"],reference_spectrum_sha256=sha(a.reference_spectrum) if a.reference_spectrum else None,sed_sha256=sha(sedpath),input_manifest=receipt,source_sha256={Path(__file__).name:sha(Path(__file__)), "bhw_amr_workstation.py":sha(Path(__file__).resolve().parents[2]/"src/chianti_tools/rt/bhw_amr_workstation.py")},warm_charge_error=err,warm_stationarity_residual=station,nuclear_excluded_volume_cm3=float(vol[nuclear].sum()),
            scope="phase-averaged 32/64 or Uniform64 emission, H/He/O coupled coarse direct RT with full-layout one-way branch-only warm PIE (no CX or secondary), cold/hot extended CIE, approximate line recovery, H/He/O continuum line-center observer attenuation; kinematic power above 0.05c explicitly unprofiled; no scattering feedback, resonance extinction, native-scale RT or convergence claim",prior_campaigns_repeated=False)
        (out/"REPORT.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        print("PASS M12.9.7 bounded full-33 workstation integration",flush=True)

if __name__=="__main__":
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)

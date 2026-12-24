"""Separate approximate PPV increments and combined selected-line products.

Reuse the strict Newtonian velocity window, exact Gaussian deposition and
kinematic limits. Never overwrite strict products or normalize away tails.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from chianti_tools.rt import bhw_ppv as ppv, bhw_velocity_profiles as velocity
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.synth.model import _WEIGHTS

FIELDS=("ids","t","vel","vol","power","known")


class RankEmitters:
    def __init__(self, enabled):
        self.enabled=enabled
        self.chunks=[]
    def add(self, ids,t,vel,vol,power,known):
        if not self.enabled:return
        mask=known.any(1)
        if mask.any():
            self.chunks.append(tuple(np.asarray(x)[mask] for x in (ids,t,vel,vol,power,known)))
    def write(self, folder, rank, nlines):
        if not self.enabled:return
        path=folder/f"rank-{rank:03d}";path.mkdir()
        empty=(np.empty(0,np.int64),np.empty(0),np.empty((0,3)),np.empty(0),
               np.empty((0,nlines)),np.empty((0,nlines),bool))
        for k,x in zip(FIELDS, map(np.concatenate,zip(*self.chunks)) if self.chunks else empty):
            np.save(path/(k+".npy"),x,allow_pickle=False)
        self.chunks.clear()


def load_rows(folder,ranks,j):
    pieces=[]
    for rank in range(ranks):
        path=folder/f"rank-{rank:03d}"
        a={k:np.load(path/(k+".npy"),mmap_mode="r",allow_pickle=False) for k in FIELDS}
        mask=a["known"][:,j]
        pieces.append({k:(a[k][mask,j] if k in ("power","known") else a[k][mask]) for k in FIELDS})
    return {k:np.concatenate([x[k] for x in pieces],axis=0) for k in FIELDS}


def strict_cube(data,kind,n,nb):
    total=np.zeros((n*n,nb))
    for phase in ("warm_PIE","hot_CIE"):
        k=kind+"_"+phase
        sparse=csr_matrix((data[k+"_data"],data[k+"_indices"],data[k+"_indptr"]),shape=total.shape)
        sparse.check_format(full_check=True)
        require(np.all(np.isfinite(sparse.data)&(sparse.data>=0)),"strict PPV power")
        total+=sparse.toarray()
    return total


def axis_extension(rows,n,axis,edges,mass,strict_c,strict_m):
    """Build one axis, retaining disjoint added/combined powers and tails."""
    sigma=velocity.thermal_sigma(rows["t"],mass)
    ok=(np.linalg.norm(rows["vel"],axis=1)<.05*velocity.C_KM_S)&(sigma<.05*velocity.C_KM_S)
    pixel=ppv.pixel_ids(rows["ids"],n,axis)
    p=rows["power"]
    z=ppv.deposit(pixel[ok],rows["vel"][ok,axis],sigma[ok],p[ok],edges,n*n)
    bc=lambda v:np.bincount(pixel,weights=v,minlength=n*n)
    known=bc(rows["vol"]); kin=bc(rows["vol"]*ok)
    excluded=bc(p*~ok)
    strict_raw=strict_m["raw_moments"][2].reshape(4,n*n)
    strict_excluded=strict_m["kinematic_unprofiled_power_erg_s"].sum(0).ravel()
    strict_known=strict_m["known_volume_cm3"].sum(0).ravel()
    strict_kin=strict_m["kinematic_known_volume_cm3"].sum(0).ravel()
    geom=strict_m["geometric_volume_cm3"].ravel()
    require(np.all(strict_known+known<=geom*(1+2e-8)),"extended projected coverage overlap")
    require(np.allclose(z["raw_moments"][0]+excluded,bc(p),rtol=2e-8,atol=0),"increment PPV pixel closure")
    payload={};profiles=[]
    for k,kind in enumerate(("bulk","thermal")):
        strict=strict_cube(strict_c,kind,n,len(edges)-1)
        approx=z[kind]; combined=strict+approx
        strict_tail=strict_m["window_tails_erg_s"][k].sum(0).reshape(n*n,2)
        tails=z[kind+"_tails"];combined_tail=strict_tail+tails
        require(np.allclose(combined.sum(1)+combined_tail.sum(1)+strict_excluded+excluded,
                            strict_raw[0]+strict_excluded+bc(p),rtol=2e-8,atol=0),"combined PPV pixel closure")
        for role,v in (("approximate",approx),("combined",combined)):
            csr=csr_matrix(v);prefix=kind+"_"+role
            payload.update({prefix+"_data":csr.data,prefix+"_indices":csr.indices,prefix+"_indptr":csr.indptr})
        payload[kind+"_approximate_tails_erg_s"]=tails.reshape(n,n,2)
        payload[kind+"_combined_tails_erg_s"]=combined_tail.reshape(n,n,2)
        profiles.append((approx.sum(0),combined.sum(0),tails.sum(0),combined_tail.sum(0)))
    analytic=ppv.moments(strict_raw+z["raw_moments"]).reshape(5,n,n)
    payload.update(approximate_raw_moments=z["raw_moments"].reshape(4,n,n),
                   combined_raw_moments=(strict_raw+z["raw_moments"]).reshape(4,n,n),
                   combined_analytic_moments=analytic,
                   combined_analytic_surface_brightness_erg_s_cm2_sr=np.where(
                       (strict_kin+kin).reshape(n,n)>0,
                       analytic[0]/(4*np.pi*strict_m["pixel_area_cm2"]),np.nan),
                   approximate_known_volume_cm3=known.reshape(n,n),
                   combined_known_volume_cm3=(strict_known+known).reshape(n,n),
                   combined_kinematic_known_volume_cm3=(strict_kin+kin).reshape(n,n),
                   approximate_unprofiled_power_erg_s=excluded.reshape(n,n),
                   combined_unprofiled_power_erg_s=(strict_excluded+excluded).reshape(n,n),
                   combined_known_geometric_fraction=((strict_known+known)/geom).reshape(n,n),
                   combined_kinematic_geometric_fraction=((strict_kin+kin)/geom).reshape(n,n))
    return payload,np.array([p[0] for p in profiles]),np.array([p[1] for p in profiles]),np.array([p[2] for p in profiles]),np.array([p[3] for p in profiles]),np.array([excluded.sum(),(excluded+strict_excluded).sum()])


def load_cube(path,role="combined",kind="thermal"):
    """Read extended CSR [sky0,sky1,velocity] bin power."""
    require(role in ("combined","approximate") and kind in ("bulk","thermal"),"extended cube selection")
    with np.load(path,allow_pickle=False) as z:
        nx,ny,nv=map(int,z["shape"]);prefix=kind+"_"+role
        v=csr_matrix((z[prefix+"_data"],z[prefix+"_indices"],z[prefix+"_indptr"]),shape=(nx*ny,nv))
        v.check_format(full_check=True)
        require(np.all(np.isfinite(v.data)&(v.data>=0)),"extended cube power")
        return v.toarray().reshape(nx,ny,nv)


def generate(comm,driver,strict,out,staging,model,run,report,n):
    """Disjoint line ownership. Write new cubes only; strict source read-only."""
    edges=velocity.velocity_edges();folder=out/"extended_ppv";profiles=out/"extended_profiles"
    if comm.rank==0:folder.mkdir();profiles.mkdir()
    comm.Barrier()
    for j in range(comm.rank,len(model.names),comm.size):
        name=model.names[j]; rows=load_rows(staging,comm.size,j)
        with np.load(out/"maps"/(name+".npz"),allow_pickle=False) as m:
            approx_power=m["approximate_power_erg_s"];strict_power=m["strict_power_erg_s"]
            require(np.allclose(np.bincount(rows["ids"],weights=rows["power"],minlength=n**3),
                                approx_power,rtol=2e-8,atol=0),"staged emitter/map closure")
            require(np.allclose(np.bincount(rows["ids"],weights=rows["vol"],minlength=n**3),
                                m["approximate_volume_cm3"],rtol=2e-8,atol=0),"staged volume/map closure")
        results=[]
        for axis,los in enumerate("xyz"):
            c=driver.load_checkpoint(strict/"cubes"/f"{name}_{los}.npz",run,report["emitter_index_sha256"])
            m=driver.load_checkpoint(strict/"moments"/f"{name}_{los}_moments.npz",run,report["emitter_index_sha256"])
            require(np.array_equal(c["velocity_edges_km_s"],edges),"strict velocity grid")
            payload,*profile=axis_extension(rows,n,axis,edges,_WEIGHTS[model.z[j]],c,m)
            np.savez_compressed(folder/f"{name}_{los}.npz",line=name,los_axis=los,sky_axes=c["sky_axes"],
                spatial_edges_cm=c["spatial_edges_cm"],velocity_edges_km_s=edges,
                shape=np.array([n,n,len(edges)-1]),**payload)
            for kind_idx,kind in enumerate(("bulk","thermal")):
                for role,expected in (("approximate",profile[0][kind_idx]),("combined",profile[1][kind_idx])):
                    v=load_cube(folder/f"{name}_{los}.npz",role,kind)
                    require(np.allclose(v.sum((0,1)),expected,rtol=2e-8,atol=0),"extended CSR roundtrip")
            results.append(profile)
        ap,co,at,ct,ex=map(np.stack,zip(*results))
        for p,t,e,L in ((ap,at,ex[:,0],approx_power.sum()),(co,ct,ex[:,1],(strict_power+approx_power).sum())):
            require(np.allclose(p.sum(-1)+t.sum(-1)+e[:,None],L,rtol=2e-8,atol=0),"extended profile line closure")
        np.savez_compressed(profiles/(name+".npz"),approximate_bin_power_erg_s=ap,combined_bin_power_erg_s=co,
            approximate_tails_erg_s=at,combined_tails_erg_s=ct,unprofiled_power_erg_s=ex)
    comm.Barrier()
    if comm.rank!=0:return {}
    values=[]
    for name in model.names:
        with np.load(profiles/(name+".npz"),allow_pickle=False) as z:values.append(dict(z))
    np.savez_compressed(out/"extended_velocity_profiles.npz",line_names=model.names,axes=list("xyz"),
        kinds=["bulk","thermal"],velocity_edges_km_s=edges,**{k:np.stack([v[k] for v in values]) for k in values[0]})
    return {str(p.relative_to(out)):driver.sha(p) for p in (*folder.glob("*.npz"),*profiles.glob("*.npz"),out/"extended_velocity_profiles.npz")}


def spectrum(driver,strict,out,rows,run,report):
    """Separate strict, increment and combined selected-line luminosities."""
    z=driver.load_checkpoint(strict/"selected_line_spectrum.npz",run,report["emitter_index_sha256"])
    names=[r["line"] for r in rows]
    require(names==list(z["line_names"]),"strict selected-line identity")
    sp=np.array([r["strict_power_erg_s"] for r in rows]);ep=np.array([r["approximate_power_erg_s"] for r in rows])
    require(np.allclose(sp,z["combined_power_erg_s"],rtol=2e-8,atol=0),"strict spectrum/map closure")
    np.savez_compressed(out/"extended_selected_line_spectrum.npz",line_names=names,wavelength_A=z["wavelength_A"],
        strict_power_erg_s=sp,approximate_power_erg_s=ep,combined_power_erg_s=sp+ep)
    with (out/"extended_selected_line_spectrum.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["line","wavelength_A","strict_power_erg_s","approximate_power_erg_s","combined_power_erg_s"])
        w.writerows(zip(names,z["wavelength_A"],sp,ep,sp+ep))
    return {k:driver.sha(out/k) for k in ("extended_selected_line_spectrum.npz","extended_selected_line_spectrum.csv")}

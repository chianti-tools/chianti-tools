"""M12.8k.1d.1: data/charge inventory only, no line or continuum rate solve.

A wavelength window is a discovery filter, not a transition identification.
The charge EM weights are not luminosities or new continuum contributions.
"""
from pathlib import Path
import numpy as np
from .. import io
from .bhw_prepare import require, digest

# Broad candidate discovery windows (Angstrom); each component must be
# identified from actual level configurations before coefficient production.
TARGETS = (("SiXIII",14,13,"si",6.60,6.80),
           ("SiXIV",14,14,"si",6.15,6.22),
           ("SXV",16,15,"s",5.00,5.13),
           ("SXVI",16,16,"s",4.70,4.76),
           ("FeXXV",26,25,"fe",1.83,1.88),
           ("FeXXVI",26,26,"fe",1.76,1.81))
CONTINUUM=("gffgu.dat","gffint.dat","itoh.dat","itoh_integrated_gaunt.txt",
           "itoh_integrated_gaunt_nonrel.txt")

def record(path,root):
    path=Path(path)
    if not path.is_file():
        return dict(path=str(path.relative_to(root)),status="missing")
    return dict(path=str(path.relative_to(root)),status="present",bytes=path.stat().st_size,
                sha256=digest(path),references=io.extract_references(path))

def candidate_rows(levels,radiative,collisions,lo,hi):
    lookup={r.level:r for r in levels}
    require(len(lookup)==len(levels) and bool(lookup),"duplicate or empty levels")
    require(all(r.level>=1 and np.isfinite(r.g) and r.g>0 for r in levels),"invalid level weight")
    pairs={(r.lower,r.upper) for r in collisions}
    out=[]
    for r in radiative:
        # Negative wavelengths may be theoretical; preserve sign, do not
        # turn a zero-wavelength two-photon entry into a line.
        if not lo<=abs(r.wavelength)<=hi:continue
        require(r.lower in lookup and r.upper in lookup and r.lower!=r.upper
                and np.isfinite(r.a_value) and r.a_value>=0,"invalid candidate transition")
        a,b=lookup[r.lower],lookup[r.upper]
        out.append(dict(lower=r.lower,upper=r.upper,wavelength_A=r.wavelength,
          wavelength_theoretical=r.wavelength<0,A_s_1=r.a_value,g_lower=a.g,g_upper=b.g,
          lower_configuration=a.configuration,upper_configuration=b.configuration,
          lower_term=a.term,upper_term=b.term,lower_J=a.j,upper_J=b.j,
          label=r.label,direct_collision_pair=(r.lower,r.upper) in pairs,
          status="candidate_only_requires_physical_identification"))
    return out

def inventory(root,reference_continuum):
    root=Path(root)
    require((root/"VERSION").read_text().strip()=="11.0.2","CHIANTI 11.0.2 required")
    report=dict(version="11.0.2",version_sha256=digest(root/"VERSION"),ions=[],continuum=[])
    for label,z,stage,symbol,lo,hi in TARGETS:
        folder=io.ion_path(root,symbol,stage);stem=io.ion_basename(symbol,stage)
        files=[folder/(stem+x) for x in (".elvlc",".wgfa",".scups",".splups",".reclvl",".cilvl",".auto")]
        rec=dict(label=label,Z=z,stage=stage,charge=stage-1,window_A=[lo,hi],
                 files=[record(p,root) for p in files],status="missing_required_data",candidates=[])
        if files[0].is_file() and files[1].is_file() and any(p.is_file() for p in files[2:4]):
            levels=io.read_levels_raw(files[0]);rad=io.read_aij_raw(files[1])
            rows,path,fmt=io.read_collisions_raw(root,symbol,stage)
            require(bool(rad) and bool(rows),"empty radiative or collision list")
            rec.update(status="parsed_pending_line_identification",
                       counts=dict(levels=len(levels),radiative=len(rad),collision=len(rows)),
                       collision_format=fmt,scaled_collision_types=sorted({x.spline_type for x in rows}),
                       candidates=candidate_rows(levels,rad,rows,lo,hi))
            if not rec["candidates"]:rec["status"]="no_candidate_in_window"
        report["ions"].append(rec)
    for name in CONTINUUM:
        p=root/"continuum"/name;ref=Path(reference_continuum)/name
        entry=record(p,root)
        entry["frozen_reference_sha256"]=digest(ref) if ref.is_file() else None
        entry["matches_frozen_reference"]=entry.get("sha256") is not None and entry.get("sha256")==entry["frozen_reference_sha256"]
        entry["domain_status"]="not_qualified_for_native_hot_metal_emission"
        report["continuum"].append(entry)
    # Fail on input drift between capture and parse. Missing files are
    # inventoried, not interpreted as zero-emission states.
    for entry in [r for ion in report["ions"] for r in ion["files"]]+report["continuum"]:
        path=root/entry["path"]
        require((not path.is_file()) if entry["status"]=="missing" else
                (path.is_file() and digest(path)==entry["sha256"]), "atomic member changed")
    require(digest(root/"VERSION")==report["version_sha256"],"VERSION changed")
    report["candidate_ion_count"]=sum(bool(r["candidates"]) for r in report["ions"])
    report["all_priority_data_present"]=all(r["status"]=="parsed_pending_line_identification" for r in report["ions"])
    report["physical_line_coefficients_qualified"]=False
    report["hot_metal_continuum_qualified"]=False
    return report

def charge_em_weights(t,nh,ne,f,vol,layout,ab):
    """Per-stage integral n_e n_Zq V [cm^-3], binned by supplied rows.
    q²-weighted H/He and metal sums are *prefactors*, not Gaunt-weighted powers.
    """
    t,nh,ne,f,vol,ab=map(lambda x:np.asarray(x,float),(t,nh,ne,f,vol,ab))
    n=len(t)
    require(t.ndim==1 and nh.shape==ne.shape==vol.shape==(n,) and f.shape==(n,layout.nstages)
            and ab.shape==(len(layout.atomic_numbers),),"state shape")
    require(all(np.isfinite(x).all() for x in (t,nh,ne,f,vol,ab)) and
            (t>0).all() and (nh>0).all() and (ne>=0).all() and
            (vol>0).all() and (ab>0).all() and ab[0]==1 and (f>=0).all(),"invalid state")
    q=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers])
    a=np.repeat(ab,[z+1 for z in layout.atomic_numbers])
    z=np.repeat(layout.atomic_numbers,[z+1 for z in layout.atomic_numbers])
    for l,r in zip(layout.offsets[:-1],layout.offsets[1:]):
        require(np.allclose(f[:,l:r].sum(1),1,rtol=0,atol=2e-12),"charge normalization")
    require(np.allclose(ne,nh*(f@(a*q)),rtol=2e-10,atol=0),"electron closure")
    w=f*(ne*nh*vol)[:,None]*a
    require(np.isfinite(w).all() and (w>=0).all(),"invalid EM")
    stage=w.sum(0)
    hh=float(stage[z<=2]@(q[z<=2]**2));metal=float(stage[z>2]@(q[z>2]**2))
    require(np.isclose(hh+metal,stage@(q*q),rtol=2e-14,atol=0),"charge weight closure")
    return stage,hh,metal

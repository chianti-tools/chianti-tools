"""Read-only all-priority-element emission inventory (D5e.3c).

No ion/level solve, coefficient evaluation, new emissivity or production activation.
Stage EM is n_e n_Zq V, not a line luminosity or a bound. A file or a parsed
transition is not evidence of physical validity over the required T range.
"""
import math
from pathlib import Path
from .. import io
from .bhw_prepare import require, digest
from .bhw_xray_lines import SOURCE_BOUNDS

ELEMENTS = ((1,"h"),(2,"he"),(6,"c"),(7,"n"),(8,"o"),(10,"ne"),
            (12,"mg"),(14,"si"),(16,"s"),(26,"fe"))
LEGACY = {"OIII_5007":(8,2),"OIII_4363":(8,2),"NII_6584":(7,1),
          "SII_6716":(16,1),"SII_6731":(16,1),"CIV_1548":(6,3),
          "OVI_1032":(8,5),"OVII_21p60":(8,6),"OVIII_18p97":(8,7)}
HYDROGENIC = {"Halpha":1,"Hbeta":1,"Hgamma":1,"Lya":1,"HeII1640":2,"HeII4686":2}
XRAY = {"SiXIII":(14,12),"SiXIV":(14,13),"SXV":(16,14),
        "SXVI":(16,15),"FeXXV":(26,24),"FeXXVI":(26,25)}
SUFFIXES=(".elvlc",".wgfa",".scups",".splups",".reclvl",".cilvl",".auto",
          ".rrparams",".drparams",".diparams",".easplups",".easplom")
def number(x):
    require(isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x) and x>=0,"invalid nonnegative number")
    return float(x)

def close(a,b):
    return math.isclose(a,b,rel_tol=2e-8,abs_tol=0.)

def stage_inventory(hot):
    require(hot["atomic_numbers"]==[z for z,_ in ELEMENTS],"priority element identity")
    v=hot["stage_em_cm3_1"]
    require(len(v)==sum(z+1 for z,_ in ELEMENTS),"stage count")
    require(hot["not_luminosity"] is True,"EM semantics")
    out=[];i=0
    for z,sym in ELEMENTS:
        w=[number(x) for x in v[i:i+z+1]];i+=z+1
        for q,em in enumerate(w):
            n=z-q
            out.append(dict(Z=z,symbol=sym,charge=q,stage=q+1,bound_electrons=n,
                family={0:"bare",1:"hydrogenic",2:"helium_like"}.get(n,"multi_electron"),
                ionic_em_cm3_1=em,element_stage_em_fraction=em/sum(w) if sum(w)>0 else None,
                bound_line_status="not_applicable_bare_emitter" if n==0 else "not_inferred_from_EM",
                required_hot_T_K=hot["temperature_K"],density_extent_status="not_in_parent_receipt"))
    return out

def _coverage(known,total):
    known,total=number(known),number(total)
    require(total>0 and (known<=total or close(known,total)),"volume containment")
    return dict(hot_known_volume_cm3=known,hot_unavailable_volume_cm3=max(total-known,0.),
        hot_known_volume_fraction=min(known/total,1.))

def build_inventory(d1,d5e,d5d,k1b):
    hot=d1["hot_diagnostic"];total=number(hot["volume_cm3"]);stages=stage_inventory(hot)
    em={(x["Z"],x["charge"]):x["ionic_em_cm3_1"] for x in stages}
    require(hot["native_rows"]==d5e["coverage"]["hot_cells"]==k1b["cie_cells"],"hot count disagreement")
    require(close(total,number(k1b["cie_volume_cm3"])),"hot volume disagreement")
    maps=d5d["maps"]; rows=[]
    def add(name,z,q,channel,parent,known,**kw):
        require((z,q) in em,"unknown emitter")
        rows.append(dict(line=name,Z=z,charge=q,channel=channel,baseline=parent,
            emitting_stage_em_cm3_1=em[z,q],**_coverage(known,total),**kw))
    legacy={x["name"]:x for x in k1b["lines"]}
    require(set(legacy)==set(LEGACY)|{"Halpha","Hbeta"},"legacy catalog drift")
    for name,(z,q) in LEGACY.items():
        r=legacy[name]
        add(name,z,q,"legacy_selected_line","K1b/D5d preserved",r["hot_modeled_volume_cm3"],
            hot_known_power_erg_s=number(r["hot_power"]),hot_status="legacy_scoped_model_not_full_channel_validation",
            source_T_K=None,source_range_status="requires_transition_source_review")
    for name,z in HYDROGENIC.items():
        a=maps["hot_CIE_"+name+"_RR"]
        add(name,z,z-1,"radiative_recombination","D5d/D5b preserved",a["modeled_volume_cm3"],
            recombining_parent_em_cm3_1=em[z,z],hot_known_power_erg_s=number(a["power_erg_s"]),
            hot_status="partial_finite_classical_RR",source_T_K=None,
            source_range_status="D5b finite model through 1.778279410e8 K; no external high_T line validation")
        add(name,z,z-1,"ground_impact","D5d unchanged",0.,hot_known_power_erg_s=None,
            hot_status="unavailable_not_zero",source_T_K=None,source_range_status="high_T_impact_unqualified")
    expected={label+"_"+c for label in XRAY for c in
              (("w","x","y","z") if XRAY[label][0]-XRAY[label][1]==2 else ("Lyalpha1","Lyalpha2"))}
    require(set(d5e["coverage"]["lines"])==expected,"D5e line catalog drift")
    for name,r in d5e["coverage"]["lines"].items():
        label=name.split("_")[0];z,q=XRAY[label];vol=r["hot_volume_cm3"];weights=r["hot_ionic_em_cm3_1"]
        require(set(vol)==set(weights)==set(r["hot_counts"]) and "known" in vol,"reason mismatch")
        require(close(sum(map(number,vol.values())),total) and close(sum(map(number,weights.values())),em[z,q]),"D5e EM/volume closure")
        require(sum(r["hot_counts"].values())==hot["native_rows"],"D5e count closure")
        a=maps["D5c_hot_CIE_"+name]
        require(close(a["modeled_volume_cm3"],vol["known"]) or (a["modeled_volume_cm3"]==vol["known"]==0),"D5d/D5e support")
        add(name,z,q,"D5c_selected_excitation","D5e/D5d preserved",vol["known"],
            hot_known_power_erg_s=number(a["power_erg_s"]) if vol["known"]>0 else None,
            hot_status="partial_scoped" if vol["known"]>0 else "unavailable_not_zero",
            source_T_K=SOURCE_BOUNDS[label],source_range_status="prior_documented_classical_range_only",
            hot_reason_volume_cm3=vol,hot_reason_counts=r["hot_counts"],hot_reason_ionic_em_cm3_1=weights,
            hot_unavailable_ionic_em_fraction=(sum(v for k,v in weights.items() if k!="known")/em[z,q]) if em[z,q]>0 else None,
            warm_unavailable_volume_cm3=number(r["warm_gap_volume_cm3"]))
    # Discovery requests are not actual spectroscopic identifications.
    targets=[]
    for s in stages:
        if s["family"] not in ("hydrogenic","helium_like"):continue
        z,q=s["Z"],s["charge"];n=s["bound_electrons"]
        targets.append(dict(Z=z,charge=q,family=s["family"],
            components=["Lyalpha1","Lyalpha2"] if n==1 else ["w","x","y","z"],
            role="HeI_special_multielectron_review" if z==2 and n==2 else "sequence_discovery_only",
            existing_component_names=[r["line"] for r in rows if r["Z"]==z and r["charge"]==q],
            required_hot_T_K=hot["temperature_K"],independent_relativistic_data_status="pending",
            mechanisms=["excitation","radiative_recombination","cascade"]+([] if n==1 else ["dielectronic_recombination","inner_shell_feeding_review"])))
    require(len({(r["line"],r["channel"]) for r in rows})==len(rows),"duplicate channel")
    return dict(hot_cells=hot["native_rows"],hot_volume_cm3=total,required_hot_T_K=hot["temperature_K"],
        stages=stages,existing_line_channels=rows,sequence_discovery_targets=targets,
        continuum_channels=[
            dict(channel="electron_ion_free_free",status="preserve_D5d_known_and_D5a_conditional_separately"),
            dict(channel="electron_electron_free_free",status="independent_high_T_validation_pending"),
            dict(channel="free_bound",status="all_element_scope_pending"),
            dict(channel="two_photon",status="all_element_scope_pending")],
        unmodeled_phases=dict(zip(["residual_1e9_to_1e10","above_1e10","cold","nuclear_excluded"],d5e["coverage"]["other_volume_cm3"])),
        stage_em_is_not_luminosity=True,full_emission_coverage=False)

def atomic_inventory(root,stages,emit):
    """Capture all bound charge stages, emitting discovery rows to a private sink.

    Existing CHIANTI readers are reused; this is a catalog capture, not a
    completeness audit of each raw parser or a temperature-validity proof.
    Missing files remain explicit. No extrapolation from scaled ordinates.
    """
    root=Path(root);version=root/"VERSION"
    require(version.read_text().strip()=="11.0.2","CHIANTI version")
    vh=digest(version);records=[]
    for s in stages:
        z,q,sym=s["Z"],s["charge"],s["symbol"]
        r=dict(Z=z,charge=q,stage=q+1,family=s["family"],source_T_K=None,physical_validation=False)
        if q==z:
            r.update(status="bare_no_bound_bound_catalog",files=[],parsed_lines=0);records.append(r);continue
        stem=io.ion_path(root,sym,q+1)/io.ion_basename(sym,q+1)
        files=[]
        for ext in SUFFIXES:
            p=Path(str(stem)+ext);f=dict(path=str(p.relative_to(root)),status="missing")
            if p.is_file():f.update(status="present",sha256=digest(p),bytes=p.stat().st_size,references=io.extract_references(p))
            files.append(f)
        r["files"]=files;le,ra=map(lambda ext:Path(str(stem)+ext),SUFFIXES[:2])
        r.update(status="missing_structure_or_radiative",parsed_lines=0)
        if le.is_file() and ra.is_file():
            levels=io.read_levels_raw(le);rad=io.read_aij_raw(ra);ids={v.level for v in levels}
            require(len(ids)==len(levels),"duplicate levels")
            cs=[];fmt=None
            if any(Path(str(stem)+ext).is_file() for ext in SUFFIXES[2:4]):
                cs,_,fmt=io.read_collisions_raw(root,sym,q+1)
            pairs={(v.lower,v.upper) for v in cs}
            bad=0;two=0;n=0
            for line in rad:
                if line.lower not in ids or line.upper not in ids or line.lower==line.upper or not math.isfinite(line.wavelength) or not math.isfinite(line.a_value) or line.a_value<0:
                    bad+=1;continue
                if line.wavelength==0:two+=1;continue
                emit(dict(Z=z,charge=q,lower=line.lower,upper=line.upper,wavelength_A=line.wavelength,
                    theoretical=line.wavelength<0,direct_collision_pair=(line.lower,line.upper) in pairs,
                    status="discovery_only_source_range_unverified"));n+=1
            r.update(status="parsed_discovery_with_invalid_rows" if bad else "parsed_discovery_only",
                parsed_lines=n,zero_wavelength_rows=two,invalid_radiative_rows=bad,levels=len(levels),
                collision_rows=len(cs),collision_format=fmt,collision_spline_types=sorted({v.spline_type for v in cs}))
        records.append(r)
    for r in records:
        for f in r["files"]:
            p=root/f["path"]
            require((not p.is_file()) if f["status"]=="missing" else p.is_file() and digest(p)==f["sha256"],"atomic member drift")
    require(digest(version)==vh,"atomic version drift")
    return dict(version="11.0.2",version_sha256=vh,stages=records,physical_validation=False,
        rights="private metadata only; per-source distribution rights pending")

#!/usr/bin/env python3
"""Audit all new PPV, convergence, response and angular products locally."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from chianti_tools.rt import conservative_rebin,grouped_moments,angular_diagnostics,axial_directions
from chianti_tools.rt.observer_products import _ratio_error
from chianti_tools.rt.observer_transfer import RTOL,FOURPI
from chianti_tools.rt.amr_spectral import HC_EV_A,C_CM_S
from chianti_tools.rt.sed import HC_EV_A as HC_SED
ROOT=Path(__file__).resolve().parents[2];F=ROOT/"frozen-references/v0.6.12-M12.12.3"
F2=ROOT/"frozen-references/v0.6.12-M12.12.2"
FREQ_TOL=.005
BOUNDS={"SII_doublet":(1.8,1.9),"OVIII":(635.,675.),"FeK_blend":(6500.,7100.)}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def close(a,b):np.testing.assert_allclose(a,b,rtol=RTOL,atol=0)
def centroid_parity(actual,stored,ppv,edges):
    """Test a signed first moment on its non-cancelling physical scale.

    BLAS dot-product reduction order can change a nearly zero centroid.
    Retain RTOL, but apply it to sum(P*abs(v_mid))/sum(P), rather than
    abs(sum(P*v_mid)/sum(P)). Zero-power pixels must remain undefined.
    """
    a,b=np.asarray(actual),np.asarray(stored)
    p=np.asarray(ppv);e=np.asarray(edges)
    power=p.sum(-1);mid=e[:-1]+np.diff(e)/2
    require(a.shape==b.shape==power.shape,"centroid shape")
    good=power>0
    require(np.array_equal(np.isfinite(a),good) and np.array_equal(np.isfinite(b),good)
            and np.all(np.isnan(a[~good])) and np.all(np.isnan(b[~good])),"centroid support")
    scale=np.divide(np.sum(p*np.abs(mid),axis=-1),power,out=np.zeros_like(power),where=good)
    require(np.isfinite(scale).all(),"finite centroid comparison scale")
    err=np.abs(a[good]-b[good]);norm=scale[good]
    require(np.all(err<=RTOL*norm),"centroid parity on absolute first-moment scale")
    ratio=np.divide(err,norm,out=np.zeros_like(err),where=norm>0)
    return float(np.max(ratio,initial=0.))
def audit(directory,name,run):
    ref=F/(name+"-REPORT.json");old=json.loads(ref.read_text());old2=json.loads((F2/(name+"-REPORT.json")).read_text());q=json.loads((directory/"REPORT.json").read_text())
    require(q["status"] in ("PASS_M12124_SCOPED","PARTIAL_M12124_FREQUENCY") and q["accepted_run"]==run and q["rows"]==old["rows"] and q["previous_report_sha256"]==sha(ref),"accepted run/receipt")
    for k in ("intrinsic_report_sha256","geometry_receipt_sha256","velocity_sha256","gaunt_sha256"):require(q[k]==old[k],"frozen input "+k)
    require(q["frequency_tolerance"]==FREQ_TOL,"frequency tolerance")
    seen=set();max_spatial=max_frequency=max_response=max_centroid=0.;passed=True
    for w in q["windows"]:
        k=w["window"];require(k in BOUNDS and k not in seen and w["file"]==k+".npz","window identity");seen.add(k)
        p=directory/w["file"];require(sha(p)==w["sha256"],"raw window hash")
        refw=next(v for v in old["windows"] if v["window"]==k and v["view"]=="axis0-sign+1")
        with np.load(p,allow_pickle=False) as z:
            names=tuple(z["components"]);require(names==tuple(refw["components"])==tuple(w["components"]),"component identity")
            e,ef=z["energy_coarse"],z["energy_fine"];nc=len(names);ng=len(e)-1;nf=len(ef)-1
            require((e[0],e[-1])==BOUNDS[k] and (ef[0],ef[-1])==BOUNDS[k] and np.isin(e,ef).all() and ng==w["coarse_groups"] and nf==w["fine_groups"] and nf>ng,"nested spectral edges")
            c,s,f,ok=(z[a] for a in ("coarse","spatial","fine","fine_complete"))
            require(c.shape==(2,2,nc,ng) and s.shape==(4,4,nc,ng) and f.shape==ok.shape==(4,4,nc,nf) and ok.dtype.kind=="b" and ok.all(),"complete spatial grids")
            require(all(np.isfinite(a).all() and np.all(a>=0) for a in (c,s,f)),"nonnegative products")
            coarse=s.reshape(2,2,2,2,nc,ng).sum((1,3));close(coarse,c);se=_ratio_error(coarse,c);require(se<=RTOL and w["spatial_relative_l1"]<=RTOL,"spatial relative closure");np.testing.assert_allclose(se,w["spatial_relative_l1"],rtol=RTOL,atol=RTOL)
            rem=z["fine_removed"];fg=z["fine_foreground"];I=z["fine_intrinsic"]
            require(rem.shape==fg.shape==(4,4,3,nc,nf) and I.shape==f.shape and np.all(rem>=0) and np.all(rem[:,:,2]==0) and np.all(fg==0),"direct removal scope")
            close(f+rem.sum(2)+fg.sum(2),I)
            fine=conservative_rebin(f.sum((0,1)),ok.all((0,1)),ef,e);require(np.all(fine["known_tails"]==0),"frequency tails")
            coarse_spec=s.sum((0,1));errs=[_ratio_error(fine["known"][j],coarse_spec[j]) for j in range(nc)];np.testing.assert_allclose(errs,w["frequency_relative_l1"],rtol=RTOL,atol=RTOL)
            fine_map=conservative_rebin(f,ok,ef,e);require(np.all(fine_map["known_tails"]==0),"pixel frequency tails")
            maperrs=[_ratio_error(fine_map["known"][:,:,j],s[:,:,j]) for j in range(nc)]
            np.testing.assert_allclose(maperrs,w["frequency_map_relative_l1"],rtol=RTOL,atol=RTOL)
            require(w["frequency_pass"]==bool(max(errs+maperrs)<=FREQ_TOL),"frequency gate");passed &= w["frequency_pass"]
            close(z["volume"].sum(),refw["material_volume_cm3"]);close(z["volume"].sum(),w["volume_cm3"])
            close(z["analytic_window"],I[:,:,:-1].sum(-1))
            close(z["analytic_window"]+z["tails"].sum(-1)+z["unresolved"],z["analytic_full"])
            close(z["analytic_full"].sum((0,1)),refw["intrinsic_line_erg_s_sr"])
            close(z["analytic_full"].sum((0,1)),w["intrinsic_line_erg_s_sr"])
            close(z["tails"].sum((0,1)),w["tails_erg_s_sr"]);close(z["unresolved"].sum((0,1)),w["unresolved_erg_s_sr"])
            raw=z["analytic_raw"].sum((0,1));close(raw[:,0]+z["unresolved"].sum((0,1)),z["analytic_full"].sum((0,1)))
            ppv=z["ppv"];close(ppv,np.moveaxis(f[:,:,:-1,::-1],2,0));close(ppv.sum((1,2)),z["profiles"])
            close(ppv.sum(1),z["pv_horizontal"]);close(ppv.sum(2),z["pv_vertical"])
            for j,m in enumerate(w["moment_errors"]):
                require(m["line"]==names[j],"moment tracer")
                ve=z["velocity_edges_kms"][j];require(len(ve)==nf+1 and np.all(np.diff(ve)>0),"velocity coordinate")
                rest=HC_EV_A/(HC_SED/old2["energy_samples_eV"][old2["channels"].index(names[j])])
                np.testing.assert_allclose(ve,(C_CM_S/1e5*(1-ef/rest))[::-1],rtol=RTOL,atol=1e-8)
                mm=grouped_moments(ppv[j],np.ones(ppv[j].shape,bool),ve)
                close(mm["power"],z["moments"][j,0])
                max_centroid=max(max_centroid,centroid_parity(mm["centroid"],z["moments"][j,1],ppv[j],ve))
                np.testing.assert_allclose(mm["dispersion"],z["moments"][j,2],rtol=RTOL,atol=0,equal_nan=True)
                L,M,Q,S=raw[j]
                if L>0 and z["tails"][:,:,j].sum()==0 and z["unresolved"][:,:,j].sum()==0:
                    mu=M/L;sig=np.sqrt(max(0.,(Q+S)/L-mu*mu));im=grouped_moments(I[:,:,j,::-1].sum((0,1)),np.ones(nf,bool),ve)
                    ce=abs(float(im["centroid"])-mu);de=abs(float(im["dispersion"])-sig);bound=np.diff(ve).max()
                    np.testing.assert_allclose([ce,de,bound],[m["centroid_error_kms"],m["dispersion_error_kms"],m["bin_width_bound_kms"]],rtol=RTOL,atol=1e-9)
                    require(ce<=bound*(1+1e-8) and de<=bound*(1+1e-8),"intrinsic moment gate")
                else:require(m["centroid_error_kms"] is None and m["dispersion_error_kms"] is None,"finite-window analytic scope")
            close(z["field_spectrum"],f.sum((0,1,2)))
            close(z["aperture"],z["aperture_retraced"]);close(z["aperture"]+z["aperture_outside"],f.sum((0,1)))
            response=z["response"];loss=z["response_losses"];require(response.shape==(4,4,nc,128) and loss.shape==(3,nc,2) and np.all(response>=0) and np.all(loss>=0) and z["response_complete"].all(),"response identity")
            power=f.sum((0,1,3));retained=response.sum((0,1,3));recovered=retained+loss.sum((0,2))
            close(recovered,power);close(power,w["input_erg_s_sr"]);close(retained,w["response_retained_erg_s_sr"]);close(loss,w["response_losses_erg_s_sr"])
            re=_ratio_error(recovered,power);require(re<=RTOL and w["response_relative_closure"]<=RTOL,"response relative closure");np.testing.assert_allclose(re,w["response_relative_closure"],rtol=RTOL,atol=RTOL)
            close(z["response_aperture"]+z["response_aperture_outside"],response.sum((0,1)))
            max_spatial=max(max_spatial,se);max_frequency=max(max_frequency,max(errs+maperrs));max_response=max(max_response,re)
    require(seen==set(BOUNDS) and (q["status"]=="PASS_M12124_SCOPED")==passed,"window coverage and status")
    p=directory/"angular.json";require(sha(p)==q["angular_sha256"],"angular receipt hash");a=json.loads(p.read_text())
    np.testing.assert_array_equal(a["directions"],axial_directions());close(a["weights_sr"],np.full(6,FOURPI/6))
    v=next(w for w in old["windows"] if w["window"]=="OVIII")["material_volume_cm3"];close(a["material_volumes_cm3"],np.full(6,v))
    powers=np.array(a["directional_powers"]);require(powers.shape==(6,2) and a["components"]==["OVIII_18p97","continuum"],"angular component shape")
    ang=angular_diagnostics(a["directions"],a["weights_sr"],powers,np.ones(powers.shape,bool))
    for dest,key in (("weighted_luminosity_estimate","weighted_luminosity"),("directional_min","directional_min"),("directional_max","directional_max")):close(a[dest],ang[key])
    require(len(a["oblique"])==2,"oblique diagnostic count")
    close(a["oblique"][0]["direction"],-np.asarray(a["oblique"][1]["direction"]))
    for b in a["oblique"]:
        require(b["rays"]==[64,256] and np.isfinite(b["relative_volume_error"]).all() and np.all(np.array(b["relative_volume_error"])>=-1),"reported sampled volume")
        values=np.asarray(b["directional_powers"]);require(values.shape==(2,2) and np.all(values>=0) and np.isfinite(values).all(),"oblique powers")
        close(_ratio_error(values[0],values[1]),b["spatial_sampling_relative_l1"])
    return dict(run=run,rows=q["rows"],windows=len(seen),frequency_pass=passed,max_spatial_relative_l1=max_spatial,
        max_frequency_relative_l1=max_frequency,max_response_relative_closure=max_response,
        max_centroid_scale_relative_error=max_centroid,angular_diagnostics=True,report_sha256=sha(directory/"REPORT.json"))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--legacy64",required=True,type=Path);p.add_argument("--native512",required=True,type=Path);p.add_argument("--report",required=True,type=Path);a=p.parse_args()
    r=[audit(a.legacy64,"legacy64","legacy64"),audit(a.native512,"native512","strong8")]
    status="PASS_M12124_SCOPED_AUDIT" if all(x["frequency_pass"] for x in r) else "PARTIAL_M12124_FREQUENCY_AUDIT"
    a.report.write_text(json.dumps(dict(status=status,results=r,centroid_parity="absolute first-moment scale; RTOL=2e-12",scope="exact axial products and nested spectral comparison; angular estimates, not angular convergence"),indent=2,allow_nan=False)+"\n");print(status)
if __name__=="__main__":main()

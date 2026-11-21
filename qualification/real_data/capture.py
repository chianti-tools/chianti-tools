#!/usr/bin/env python3
"""Real-table qualification; run against either source tree using PYTHONPATH."""
import argparse, hashlib, json, platform, resource, time
from pathlib import Path
import numpy as np
import chianti_tools as ct
from chianti_tools import rc, pie

p = argparse.ArgumentParser()
p.add_argument("--chianti", type=Path)
p.add_argument("--rc", type=Path, required=True)
p.add_argument("--output", type=Path, required=True)
p.add_argument("--nsample", type=int, default=1000)
p.add_argument("--partial", action="store_true", help="Allow missing CHIANTI/full O II, never qualifies full run")
a = p.parse_args()
assert a.nsample > 0 and a.rc.is_dir()
if not a.partial:
    assert a.chianti and a.chianti.is_dir()
    assert (a.rc/"rc_o_iii_SSB17/OIIlines_ABC").is_file(), "Full SSB17 data required"
def manifest(root):
    out = {}
    for f in sorted(root.rglob("*")):
        if f.is_file():
            h = hashlib.sha256()
            with f.open("rb") as stream:
                for block in iter(lambda: stream.read(1024*1024), b""): h.update(block)
            out[str(f.relative_to(root))] = h.hexdigest()
    return out
def encode(x):
    if isinstance(x, ct.DiagnosticResult):
        return {k: encode(getattr(x,k)) for k in ("value","err_minus","err_plus","samples")}
    if isinstance(x, np.ndarray): return encode(x.tolist())
    if isinstance(x, (list,tuple)): return [encode(v) for v in x]
    if isinstance(x, dict): return {str(k):encode(v) for k,v in x.items()}
    if isinstance(x, (float,np.floating,int,np.integer)):
        assert np.isfinite(x), f"Nonfinite result: {x}"
        return float(x)
    return x
r = {"version":ct.__version__, "partial":a.partial, "platform":platform.platform(),
     "numpy":np.__version__, "nsample":a.nsample,"science":{},"errors":{},"timings":{},
     "rc_manifest":manifest(a.rc), "chianti_manifest":manifest(a.chianti) if a.chianti else None}
def capture(name, fn, positive=False):
    try:
        t=time.perf_counter(); v=encode(fn()); elapsed=time.perf_counter()-t
        if positive: assert np.all(np.asarray(v)>0), f"Nonpositive: {v}"
        r["science"][name]=v; r["timings"][name]=elapsed
    except Exception as e:
        r["errors"][name]=f"{type(e).__name__}: {e}"
rc.set_rc_root(a.rc.resolve())
if a.chianti: ct.set_root(a.chianti.resolve())
status=ct.compiled_backend_status()
r["backend_status"]=status
for b in ("cpp","f90"):
    if not status[b]["usable"]: r["errors"][b]="Native CEL unavailable"
for ion,wave,source in [("h_i",4861.33,"SH95"),("he_i",4471.5,"PFSD13"),("he_ii",4686,"SH95"),
                        ("c_ii",6151.43,None),("c_iii",4647.42,None),
                        ("n_ii",5679,"FSL13"),("n_iii",4640.64,None),("o_ii",4649,"SSB17"),("ne_ii",3777.14,None)]:
    kw={} if source is None else {"source":source}
    capture("rl_emiss_"+ion,lambda:rc.calc_emiss_rl(ion,10000.,5000.,wave,**kw),True)
    if ion!="h_i":
        capture("rl_abund_"+ion,lambda:rc.calc_abund_rl(ion,10000.,5000.,wave,line_flux=1.,**kw),True)
if a.chianti:
    mc=dict(error_method="mc",nsample=a.nsample,random_seed=12345,keep_samples=True)
    for b in ("numpy","cpp","f90"):
        d="equib" if b=="numpy" else b+"_fast"
        for ion,wave in [("o_iii","5007"),("n_ii","6584"),("s_ii","6731"),("ar_iv","4740"),("cl_iii","5537")]:
            capture(f"pop/{b}/{ion}",lambda:ct.calc_populations(ion,temperature=10000.,density=1000.,level_num=5,pop_solver=b))
            capture(f"emiss/{b}/{ion}",lambda:ct.calc_emissivity(ion,temperature=10000.,density=1000.,wave=wave,level_num=5,pop_solver=b),True)
        tk=dict(density=1000.,wave_ratio="4363/(5007+4959)",level_num=5,diag_solver=d)
        dk=dict(temperature=10000.,wave_ratio="6731/6716",level_num=5,diag_solver=d)
        capture("te/"+b,lambda:ct.calc_temperature("o_iii",line_flux_ratio=.01,**tk),True)
        capture("ne/"+b,lambda:ct.calc_density("s_ii",line_flux_ratio=1.3,**dk),True)
        capture("te_mc/"+b,lambda:ct.calc_temperature("o_iii",line_fluxes={"4363":(10.,.2),"4959":(250.,5.),"5007":(750.,15.)},**tk,**mc))
        capture("ne_mc/"+b,lambda:ct.calc_density("s_ii",line_fluxes={"6731":(130.,2.),"6716":(100.,2.)},**dk,**mc))
        ak=dict(wave="5007",level_num=5,pop_solver=b)
        capture("abund/"+b,lambda:ct.calc_abundance("o_iii",temperature=10000.,density=1000.,line_flux=100.,hbeta_flux=100.,**ak),True)
        capture("abund_mc/"+b,lambda:ct.calc_abundance("o_iii",temperature=(10000.,100.),density=(1000.,50.),line_flux=(100.,5.),hbeta_flux=(100.,2.),**ak,**mc))
        capture("cross_mc/"+b,lambda:ct.calc_cross_temden(temp_ion="o_iii",temp_wave_ratio="4363/(5007+4959)",dens_ion="s_ii",dens_wave_ratio="6731/6716",temp_level_num=5,dens_level_num=5,diag_solver=d,temp_line_fluxes={"4363":(10.,.2),"4959":(250.,5.),"5007":(750.,15.)},dens_line_fluxes={"6731":(130.,2.),"6716":(100.,2.)},**mc))
    for b in ("cpp","f90"):
        for k,v in list(r["science"].items()):
            if "/numpy/" in k and k.startswith(("pop/","emiss/")):
                try:
                    np.testing.assert_allclose(r["science"][k.replace("/numpy/","/"+b+"/")],v,rtol=1e-10,atol=1e-13 if k.startswith("pop/") else 0)
                except Exception as e: r["errors"]["parity/"+b+"/"+k]=str(e)
root=Path(ct.__file__).resolve().parents[2]/"atomic"
def fractions():
    data=pie.load_atomic_rate_data(root)
    e=pie.HHeOPIEBackend(teff=103000.,te=11300.,ne=1800.,n_h=1800.,rate_data=data,backend="cpp")
    assert e.cpp_available, e.cpp_error
    v=e.fractions_for(-3.5,["H","He","O"])
    assert e.cpp_eval_count>0
    return v
capture("pie_fractions_cpp",fractions)
pk=dict(teff=103000.,te=11300.,ne=1800.,o_plus=4.92764e-5,o_plusplus=1.45255e-4,he_plus=4.571410e-2,he_plusplus=1.028380e-1,atomic_data_root=root,solver="cpp")
capture("pie_icfs",lambda:{k:v.value for k,v in pie.calc_icfs(**pk).icf.items()})
capture("pie_icfs_mc",lambda:{k:{"value":v.value,"median":v.median,"lower":v.lower,"upper":v.upper} for k,v in pie.calc_icfs(**pk,o_plus_err=2.5e-6,o_plusplus_err=7.3e-6,he_plus_err=2.3e-3,he_plusplus_err=5.1e-3,teff_err=0.,te_err=0.,ne_err=0.,error_method="mc",mc_mode="solution_resample",calib_nsample=50,nsample=a.nsample,seed=12345).icf.items()})
r["peak_rss_kib_linux"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
a.output.parent.mkdir(parents=True,exist_ok=True)
a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
print("Captured",len(r["science"]),"cases; errors:",r["errors"])
raise SystemExit(1 if r["errors"] else 0)

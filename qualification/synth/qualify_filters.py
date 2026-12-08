#!/usr/bin/env python3
"""M10.10 three-format physical-filter qualification (with independent masks)."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def verify(source,name,f,expected):
    actual=f.evaluate(source)
    np.testing.assert_array_equal(actual,expected)
    c=source.cells if isinstance(source,synth.PlasmaState) else source
    return dict(status="PASS",matching_cells=int(expected.sum()),volume_pc3=float(c.cell_volume[expected].sum()/PC**3))

def hydro(c):
    v=np.array(c.velocity_cm_s)/1e5
    pos=np.array(c.position_cm)/PC
    speed=np.linalg.norm(v,axis=0)
    r=np.linalg.norm(pos,axis=0)
    radial=np.divide(np.sum(v*pos,axis=0),r,out=np.zeros(r.shape),where=r>0)
    rho=float(np.median(c.mass_density)); pressure=float(np.median(c.pressure))
    t=(c.temperature>=1e4)&(c.temperature<=1e5)
    d=c.mass_density>=rho
    checks=[
        ("temperature",synth.field_range("temperature",1e4,1e5),t),
        ("mass_density",synth.field_range("mass_density",rho),d),
        ("pressure",synth.field_range("pressure",upper=pressure),c.pressure<=pressure),
        ("vx",synth.field_range("vx_kms",-100,100),(v[0]>=-100)&(v[0]<=100)),
        ("vy",synth.field_range("vy_kms",-100,100),(v[1]>=-100)&(v[1]<=100)),
        ("vz",synth.field_range("vz_kms",-100,100),(v[2]>=-100)&(v[2]<=100)),
        ("speed",synth.field_range("speed_kms",100),speed>=100),
        ("los",synth.field_range("los_velocity_kms",-50,50,axis=(1,2,3)),(np.array([1,2,3])@v/np.sqrt(14)>=-50)&(np.array([1,2,3])@v/np.sqrt(14)<=50)),
        ("radial",synth.field_range("radial_velocity_kms",10,center_pc=(0,0,0)),radial>=10)]
    a,b=checks[0][1],checks[1][1]
    checks.extend([("and",a&b,t&d),("or",a|b,t|d),("difference",a-b,t&~d),("not",~a,~t)])
    out={name:verify(c,name,f,m) for name,f,m in checks}
    g=synth.select_region(c,synth.shell(inner_radius=10,outer_radius=15),method="fractional")
    s=synth.filter_cells(c,a,geometry=g); other=synth.filter_cells(c,~a,geometry=g)
    np.testing.assert_array_equal(s.weights,g.weights*t)
    np.testing.assert_array_equal(s.weights+other.weights,g.weights)
    np.testing.assert_allclose(s.effective_volume_cm3+other.effective_volume_cm3,g.effective_volume_cm3,rtol=1e-12)
    out["region_and_temperature"]=dict(status="PASS",matching_cells=s.matching_cells,selected_cells=s.selected_cells,volume_pc3=s.effective_volume_pc3)
    return out,g

def atomic(c,g,root,ioneq):
    p=synth.plasma_state(c,synth.Composition({"H":1,"He":.1,"O":4.9e-4}),root=root,ioneq_path=ioneq)
    checks={}
    for field in ("hydrogen_density","electron_density","nuclei_density","electron_per_hydrogen","mean_molecular_weight"):
        a=getattr(p,field); lo=float(np.median(a))
        checks[field]=verify(p,field,synth.field_range(field,lo),a>=lo)
    for ion in ("O III","O VI","O VII"):
        a=p.ion_fraction(ion); d=p.ion_density(ion)
        checks["fraction "+ion]=verify(p,ion,synth.field_range("ion_fraction",.01,ion=ion),a>=.01)
        checks["density "+ion]=verify(p,ion,synth.field_range("ion_density",float(np.median(d)),ion=ion),d>=float(np.median(d)))
    model=synth.cie_model(p,root=root,pop_solver="numpy")
    line=model.line_emissivity("O III",5008.24,nlevels=5)
    f=synth.field_range("temperature",1e4,1e5)&synth.field_range("ion_fraction",.01,ion="O III")
    mask=(c.temperature>=1e4)&(c.temperature<=1e5)&(p.ion_fraction("O III")>=.01)
    selected=synth.filter_plasma(p,f,geometry=g); other=synth.filter_plasma(p,~f,geometry=g)
    np.testing.assert_array_equal(selected.mask,mask)
    np.testing.assert_array_equal(selected.weights+other.weights,g.weights)
    x=selected.apply(line); y=other.apply(line)
    L=synth.luminosity(x); comp=synth.luminosity(y); base=synth.luminosity(g.apply(line))
    ref=float(np.sum(line.emissivity*c.cell_volume*g.weights*mask))
    assert L>0 and base>0
    np.testing.assert_allclose(L,ref,rtol=1e-12)
    np.testing.assert_allclose(L+comp,base,rtol=1e-12)
    m=synth.project(x); q=synth.ppv(x,np.linspace(-1000,1000,51))
    np.testing.assert_allclose(q.luminosity_map,m.luminosity_map,rtol=1e-12,atol=0)
    np.testing.assert_allclose(q.total_luminosity,L,rtol=1e-12)
    return dict(status="PASS",fields=checks,selected_cells=selected.selected_cells,geometry_luminosity=base,selected_luminosity=L,complement_luminosity=comp,reference_luminosity=ref,ppv_luminosity=q.total_luminosity)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("athenapp","athenak","athenapk"): p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--root",type=Path); p.add_argument("--ioneq",type=Path)
    p.add_argument("--hydro-only",action="store_true")
    p.add_argument("--out",type=Path,default=Path("filter_qualification.json"))
    args=p.parse_args(); out={"hydro_only":args.hydro_only}; fail=False
    for name in ("athenapp","athenak","athenapk"):
        try:
            c=synth.read_snapshot(getattr(args,name),format=name)
            checks,g=hydro(c)
            out[name]=dict(status="PASS",hydro=checks,physical={"status":"NOT RUN"} if args.hydro_only else atomic(c,g,args.root,args.ioneq))
            del c,g
        except Exception as e:
            out[name]=dict(status="FAIL",error=f"{type(e).__name__}: {e}"); fail=True
        print(name,out[name]["status"],flush=True)
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2)); return int(fail)
if __name__=="__main__": raise SystemExit(main())

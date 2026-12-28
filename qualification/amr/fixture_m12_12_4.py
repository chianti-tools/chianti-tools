#!/usr/bin/env python3
"""Manufactured raw-product audit only; temporary synthetic references, never physical evidence."""
import argparse,sys,tempfile,hashlib,json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt import LeafMesh,FixedIonicState,IonLayout,PlasmaState,ObserverSources
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.amr_spectral import HC_EV_A
from chianti_tools.rt.sed import HC_EV_A as HC_SED
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"examples/bhw_uniform64"))
from observer_m12_12_4 import window_products,angular_products
from observer_m12_12_3 import WINDOWS
import qualify_m12_12_4 as audit
parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--library",required=True,type=Path);args=parser.parse_args()
root=ROOT;m=LeafMesh.uniform([0,0,0],[2e13,2e13,2e13],[2,2,2]);n=m.nleaf
st=FixedIonicState(m,PlasmaState(IonLayout((1,)),np.full(n,2e4),np.ones(n),[1.],np.tile([.5,.5],(n,1))),m.ids)
vel=np.column_stack((np.linspace(-1e7,1e7,n),np.zeros(n),np.zeros(n)))
with tempfile.TemporaryDirectory() as temp:
 dr=Path(temp);(dr/"continuum").mkdir();p=dr/"continuum/gffgu.dat"
 with p.open("w") as f:
  f.write("# fixture\n"*5)
  for u in np.logspace(-4,4,81):
   for gamma in np.logspace(-4,4,41):f.write(f"{gamma:.16e} {u:.16e} 1\n")
 h=hashlib.sha256(p.read_bytes()).hexdigest()
 a=SimpleNamespace(atomic_root=root/"atomic",chianti_root=dr,library=args.library,max_groups=2048,groups=64)
 old={"rows":n,"intrinsic_report_sha256":"synthetic","geometry_receipt_sha256":"synthetic","velocity_sha256":"synthetic","gaunt_sha256":h,"windows":[]}
 old2={"channels":[],"energy_samples_eV":[]}
 reports=[];out=dr/"out";out.mkdir();audit.F=dr/"f1";audit.F.mkdir();audit.F2=dr/"f2";audit.F2.mkdir()
 for label,_,_,names,zs,trans in WINDOWS:
  lo,hi=13.8,14.2;audit.BOUNDS[label]=(lo,hi)
  l=ObserverSources(m,names,np.broadcast_to(1e-25*np.arange(1,len(names)+1),(n,len(names))),np.ones((n,len(names)),bool),"synthetic")
  wave=HC_EV_A/(14+np.arange(len(names))*.003);mass=np.ones(len(names))
  z,q=window_products(m,st,l,wave,mass,vel,"fixture",[],EnergyGrid(np.linspace(lo,hi,65)),a,h)
  p=out/(label+".npz");np.savez(p,**z);reports.append(dict(window=label,file=p.name,sha256=audit.sha(p),**q))
  old["windows"].append(dict(window=label,view="axis0-sign+1",components=q["components"],material_volume_cm3=q["volume_cm3"],intrinsic_line_erg_s_sr=q["intrinsic_line_erg_s_sr"]))
  old2["channels"].extend(names);old2["energy_samples_eV"].extend((HC_SED/wave).tolist())
  if label=="OVIII":
   angular=angular_products(m,st,l,wave,mass,vel,"fixture",[],lo,hi,a,h);(out/"angular.json").write_text(json.dumps(angular))
 ref=audit.F/"legacy64-REPORT.json";ref.write_text(json.dumps(old));(audit.F2/"legacy64-REPORT.json").write_text(json.dumps(old2))
 q={k:old[k] for k in ("rows","intrinsic_report_sha256","geometry_receipt_sha256","velocity_sha256","gaunt_sha256")}
 q.update(status="PASS_M12124_SCOPED" if all(r["frequency_pass"] for r in reports) else "PARTIAL_M12124_FREQUENCY",accepted_run="legacy64",previous_report_sha256=audit.sha(ref),windows=reports,frequency_tolerance=audit.FREQ_TOL,angular_sha256=audit.sha(out/"angular.json"))
 (out/"REPORT.json").write_text(json.dumps(q))
 print("PASS_MANUFACTURED_M12124_REPORT_AUDIT",audit.audit(out,"legacy64","legacy64"))

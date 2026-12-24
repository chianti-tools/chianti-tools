#!/usr/bin/env python3
"""Build BHW input catalogs and rate kernels directly from scientific data.

No qualification archive is read. Advanced selected-line coefficients, if
available under their original terms, can be supplied as verified raw files.
The default nine legacy excitation lines have no such dependency.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

from prepare_inputs import manifest, sha, verify_inputs, ADVANCED_FILES

def write_json(path, data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

def build(snapshot, sed, chianti, atomic, library, output, coefficients=None):
    # Keep imports lazy for help and file-preflight checks.
    from chianti_tools.rt.bhw_prepare import build_catalog, iter_prepared_cells
    from chianti_tools.rt.bhw_illumination import CentralAGN, BAND, build_illumination, catalog_digest
    from chianti_tools.rt.sed import SED
    from chianti_tools.synth.model import Composition
    from chianti_tools.synth.readers.blackholeweather import blackholeweather_metadata, iter_blackholeweather
    from chianti_tools.rt.cooling_table import WARM_LAYOUT
    from chianti_tools.rt.bhw_pie import rate_domain, prepare_radiation
    from chianti_tools.rt.electron_rates import ChiantiElectronRates
    from chianti_tools.rt.chianti_rates import inventory_chianti_rates
    from chianti_tools.rt.charge_exchange import ChargeExchangeFits
    from chianti_tools.rt.native import native_rt_status, _load
    import numpy as np
    def check(ok,msg):
        if not ok:raise ValueError(msg)
    ref=manifest();meta=ref["physical_input_metadata"]
    check(not output.exists(),"fresh output directory required")
    check(sha(sed)==meta["sed_sha256"],"supply original PG1211+143 SED (raw input file; not G archive)")
    snapshot_hash=sha(snapshot)
    check(snapshot_hash==ref["snapshot_sha256"],"original reference BHW snapshot required")
    check((chianti/"VERSION").read_text().strip()=="11.0.2","CHIANTI 11.0.2 required")
    am=atomic/"RESTORED-DATA-SHA256.json"
    check(sha(am)==ref["restored_manifest_sha256"],"restored atomic manifest")
    for name,item in json.loads(am.read_text())["files"].items():
        check(sha(atomic/name)==item["sha256"],"restored atomic "+name)
    status=native_rt_status(library)
    check(status["available"] and status["openmp"],"native H4 OpenMP library required")
    import ctypes
    lib,_=_load(library)
    check(hasattr(lib,"ct_rt_bhw_h4_version") and hasattr(lib,"ct_rt_bhw_h4"),"build Makefile.bhw_h4 rt-bhw-h4")
    lib.ct_rt_bhw_h4_version.restype=ctypes.c_int
    check(lib.ct_rt_bhw_h4_version()==1,"H4 ABI")
    # Validate advanced coefficients before expensive input scans.
    extras={}
    if coefficients is not None:
        expected={m["file"]:m["sha256"] for a in ref["archives"].values() for m in a["members"].values()
                  if m["file"] in ADVANCED_FILES}
        check(set(expected)==set(ADVANCED_FILES),"advanced input inventory")
        for name,h in expected.items():
            check(sha(coefficients/name)==h,"advanced coefficient identity: "+name)
        extras=expected
    print("Validate complete CHIANTI rate inventory",flush=True)
    inv=inventory_chianti_rates(chianti)
    inv_hash=hashlib.sha256(json.dumps(inv,sort_keys=True).encode()).hexdigest()
    check(inv_hash==meta["rate_inventory_sha256"],"CHIANTI rate inventory differs from accepted full 11.0.2 database")
    output.parent.mkdir(parents=True,exist_ok=True)
    temp=Path(tempfile.mkdtemp(prefix=".bhw-build-",dir=output.parent))
    try:
        comp=Composition({int(k):v for k,v in meta["composition_abundance_per_H"].items()})
        src=CentralAGN(SED.from_shape(sed,format="nu_nuFnu",ionizing_luminosity_erg_s=1.567e45,
                                    emin_eV=BAND[0],emax_eV=BAND[1]),(0.,0.,0.),3.052,
                       "PG 1211+143 template; illustrative BHW pilot, not measured luminosity")
        print("Build native geometry catalog directly from snapshot",flush=True)
        md=blackholeweather_metadata(snapshot);chunk=65536
        f=build_catalog(iter_blackholeweather(snapshot,chunk_size=chunk),md,comp,
                        snapshot_sha256=snapshot_hash,chunk_size=chunk,
                        allow_composition_mismatch=True,reference=True)
        write_json(temp/"prepared.json",f)
        print("Build illumination catalog directly from snapshot and SED",flush=True)
        g=build_illumination(iter_prepared_cells(snapshot,f),f,src,prepared_catalog_sha256=catalog_digest(f))
        check(g["flag_bins"]["0"]["cells"]==17287764 and len(g["records"])==312,"accepted geometric candidate counts")
        write_json(temp/"illumination.json",g)
        layout=WARM_LAYOUT;abund=f["composition"]["abundances"]
        lo,hi,limits=rate_domain(chianti,layout)
        print("Prepare 801-node fixed-temperature electron rate table",flush=True)
        provider=ChiantiElectronRates(chianti)
        rt=provider.prepare_table(layout,np.geomspace(lo,hi,801),fit_policy="full",di_interpolation="local_pchip",
            di_negative="error",recombination="prefer_total",quadrature="split",ngl=24,temperature_scope="nonrelativistic")
        check(all(inv["files"].get(k)==v for k,v in provider.source_sha256.items()),"consumed rate identity")
        np.savez(temp/"electron_rates.npz",temperature_K=rt.temperature_K,collisional=rt.collisional_cm3_s,
                 rr=rt.rr_cm3_s,dr=rt.dr_cm3_s,total=rt.total_recombination_cm3_s)
        print("Prepare 4096-group factorized radiation and FS10 feedback",flush=True)
        rad,_,_,_=prepare_radiation(src,layout,atomic,chianti,str(library),4096)
        np.savez(temp/"radiation.npz",adjacent=rad.adjacent,jumps=np.asarray(rad.jumps,dtype=np.int32),
                 jump=rad.jump,secondary_channels=rad.channels,missing_absorption=rad.missing_absorption,
                 total_absorption=rad.total_absorption)
        cx=ChargeExchangeFits(atomic/"cx/CHXDAT.txt")
        report=dict(layout=dict(atomic_numbers=layout.atomic_numbers,offsets=layout.offsets,
                     abundance_per_H=[abund[str(z)] for z in layout.atomic_numbers]),
                     cx_sha256=cx.sha256,rate_domain=dict(lo_K=lo,hi_K=hi,total_rate_limits=limits),
                     rate_provenance=rt.provenance,radiation={"4096":rad.provenance})
        write_json(temp/"rate_report.json",report)
        for name,h in extras.items():
            dest=temp/name;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(coefficients/name,dest);check(sha(dest)==h,"advanced file changed during copy")
        files={str(p.relative_to(temp)):sha(p) for p in sorted(temp.rglob("*")) if p.is_file()}
        write_json(temp/"input_receipt.json",dict(schema="bhw-direct-inputs-v1",snapshot_sha256=snapshot_hash,
            sed_sha256=sha(sed),rate_inventory_sha256=inv_hash,line_set="advanced33" if extras else "legacy9",
            files=files,library_sha256=sha(library),atomic_manifest_sha256=sha(am)))
        verify_inputs(temp)
        check(sha(snapshot)==snapshot_hash,"snapshot changed during preparation")
        check(sha(sed)==meta["sed_sha256"],"SED changed during preparation")
        temp.rename(output)
    finally:
        if temp.exists():shutil.rmtree(temp)
    print("PASS built direct scientific inputs; no historical archives used",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot","sed","chianti-root","atomic-root","library","out-dir"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--coefficients",type=Path,help="optional original verified advanced coefficient files, not qualification archives")
    a=p.parse_args()
    build(a.snapshot.resolve(strict=True),a.sed.resolve(strict=True),a.chianti_root.resolve(strict=True),
          a.atomic_root.resolve(strict=True),a.library.resolve(strict=True),a.out_dir.resolve(),
          a.coefficients.resolve(strict=True) if a.coefficients else None)
if __name__=="__main__":main()

#!/usr/bin/env python3
"""Build BHW input catalogs and rate kernels directly from scientific data.

No qualification archive or private coefficient kit is read. All 33 selected
line coefficients are generated from CHIANTI and Cloudy C25 supplementary
atomic data using the original accepted numerical support recipe.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile

from prepare_inputs import manifest, sha, verify_inputs, ADVANCED_FILES

def write_json(path, data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

def build(snapshot, sed, chianti, atomic, library, output, ionizing_luminosity, cloudy=None):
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
    from line_coefficients import regenerate, verify_cloudy, verify_xray, recipe
    from chianti_tools.supplemental_data import get_hydrogenic_root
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
    check(math.isfinite(ionizing_luminosity) and ionizing_luminosity>0,"positive finite ionizing luminosity (erg/s)")
    cloudy=cloudy if cloudy is not None else get_hydrogenic_root()
    if cloudy is None:
        raise FileNotFoundError("Install verified Cloudy C25.00 supplementary data: "
            "python -c 'from chianti_tools import download_hydrogenic_data; download_hydrogenic_data()' "
            "or provide --cloudy-root to an existing C25 data directory.")
    verify_cloudy(cloudy);verify_xray(chianti,recipe())
    print("Validate complete CHIANTI rate inventory",flush=True)
    inv=inventory_chianti_rates(chianti)
    inv_hash=hashlib.sha256(json.dumps(inv,sort_keys=True).encode()).hexdigest()
    check(inv_hash==meta["rate_inventory_sha256"],"CHIANTI rate inventory differs from accepted full 11.0.2 database")
    output.parent.mkdir(parents=True,exist_ok=True)
    temp=Path(tempfile.mkdtemp(prefix=".bhw-build-",dir=output.parent))
    try:
        print("Generate the 33-line coefficient inputs from original atomic data",flush=True)
        line_provenance=regenerate(cloudy,chianti,temp)
        comp=Composition({int(k):v for k,v in meta["composition_abundance_per_H"].items()})
        src=CentralAGN(SED.from_shape(sed,format="nu_nuFnu",ionizing_luminosity_erg_s=ionizing_luminosity,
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
        files={str(p.relative_to(temp)):sha(p) for p in sorted(temp.rglob("*")) if p.is_file()}
        write_json(temp/"input_receipt.json",dict(schema="bhw-direct-inputs-v2",snapshot_sha256=snapshot_hash,
            sed_sha256=sha(sed),ionizing_luminosity_erg_s=ionizing_luminosity,
            rate_inventory_sha256=inv_hash,line_set="advanced33",line_coefficients=line_provenance,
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
    p.add_argument("--ionizing-luminosity",type=float,required=True,help="L_ion in erg/s integrated over 1--1000 ryd")
    p.add_argument("--cloudy-root",type=Path,help="optional explicit C25 data directory; defaults to configured supplementary atomic data")
    a=p.parse_args()
    build(a.snapshot.resolve(strict=True),a.sed.resolve(strict=True),a.chianti_root.resolve(strict=True),
          a.atomic_root.resolve(strict=True),a.library.resolve(strict=True),a.out_dir.resolve(),
          a.ionizing_luminosity,a.cloudy_root.resolve(strict=True) if a.cloudy_root else None)
if __name__=="__main__":main()

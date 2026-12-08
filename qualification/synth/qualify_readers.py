#!/usr/bin/env python3
"""Run end-to-end reader qualification on the three supplied final snapshots."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers import CodeUnits

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp", "athenak", "athenapk"):
        parser.add_argument("--"+kind, type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("reader_qualification.json"))
    args=parser.parse_args()
    pc=CodeUnits().length_cm
    reference={
        "athenapp": (10005.593053524424,3627079.4941882496,3.762893467358058e37,481.1444636728187),
        "athenak": (10005.592755378453,3627235.7072886275,3.76289346740943e37,481.1447919111744),
        "athenapk": (10005.593471523654,3627235.7390027447,3.762893335512263e37,481.1447956294052),
    }
    out={}
    failed=False
    for kind,expected in reference.items():
        try:
            cells=synth.read_snapshot(getattr(args,kind),format=kind)
            n=cells.temperature.size
            stats=dict(cells=n,time_myr=cells.time_myr,
                       volume_pc3=float(cells.cell_volume.sum()/pc**3),
                       temperature_min_K=float(cells.temperature.min()),
                       temperature_max_K=float(cells.temperature.max()),
                       mass_g=float(np.sum(cells.mass_density*cells.cell_volume)),
                       max_component_velocity_kms=float(max(np.max(np.abs(v))/1e5 for v in cells.velocity_cm_s)))
            actual=[stats[k] for k in ("temperature_min_K","temperature_max_K","mass_g","max_component_velocity_kms")]
            np.testing.assert_allclose(actual,expected,rtol=1e-5,atol=0)
            assert n==128**3
            np.testing.assert_allclose(stats["volume_pc3"],125000,rtol=1e-6)
            np.testing.assert_allclose(stats["time_myr"],.1,rtol=1e-6)
            stats["status"]="PASS"
            out[kind]=stats
            del cells
        except Exception as exc:
            out[kind]={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
            failed=True
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
    return int(failed)

if __name__=="__main__":
    raise SystemExit(main())

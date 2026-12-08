#!/usr/bin/env python3
"""M10.2 real-snapshot qualification with explicit elemental abundances."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import cie, synth

MH=1.6735575e-24
KB=1.380649e-16

def reference_charge(table, abundances, temperature):
    # Independent scalar stage summation: interpolate each normalized stage
    # individually, rather than the aggregate mean-charge grid.
    result=np.zeros_like(temperature)
    for z,a in abundances.items():
        if not a:
            continue
        fractions=np.array([table.fractions.get((z,q+1),np.zeros_like(table.log_temperature))
                            for q in range(z+1)])
        total=fractions.sum(axis=0)
        for q in range(1,z+1):
            result += a*q*np.interp(np.log10(temperature),table.log_temperature,
                                    fractions[q]/total)
    return result

def qualify(path,kind,composition,table):
    cells=synth.read_snapshot(path,format=kind)
    fixed=synth.plasma_state(cells,composition,ionization="fully_ionized")
    np.testing.assert_allclose(fixed.electron_per_hydrogen,
                               sum(z*a for z,a in composition.abundances.items()),rtol=1e-13)
    del fixed
    # No user-specified temperature extrapolation in this qualification.
    state=synth.plasma_state(cells,composition,ioneq_path=table.path)
    assert state.temperature is cells.temperature and state.clipped_cells==0
    np.testing.assert_allclose(state.hydrogen_density*composition.mass_per_hydrogen,
                               cells.mass_density,rtol=1e-13)
    np.testing.assert_allclose(state.electron_density,
                               state.hydrogen_density*state.electron_per_hydrogen,rtol=1e-13)
    np.testing.assert_allclose(state.mean_molecular_weight,
                               cells.mass_density/(MH*(state.nuclei_density+state.electron_density)),rtol=1e-13)
    np.testing.assert_allclose(state.eos_pressure_ratio,
                               cells.mu/state.mean_molecular_weight,rtol=1e-13)
    assert np.all(state.electron_per_hydrogen>=0)
    assert np.all(state.electron_per_hydrogen<=composition.max_electrons_per_hydrogen*(1+1e-13))
    sample=np.unique(np.r_[np.linspace(0,cells.temperature.size-1,4096,dtype=int),
                           np.argmin(cells.temperature),np.argmax(cells.temperature)])
    reference=reference_charge(table,composition.abundances,cells.temperature[sample])
    np.testing.assert_allclose(state.electron_per_hydrogen[sample],reference,rtol=1e-12,atol=1e-14)
    # Check charge neutrality on the same sample from explicitly requested ions.
    from chianti_tools.io import _ELEMENTS
    from dataclasses import replace
    sample_cells=replace(cells,temperature=cells.temperature[sample],mass_density=cells.mass_density[sample],pressure=cells.pressure[sample],
                         position_cm=tuple(a[sample] for a in cells.position_cm),
                         width_cm=tuple(a[sample] for a in cells.width_cm),
                         velocity_cm_s=tuple(a[sample] for a in cells.velocity_cm_s),cell_volume=cells.cell_volume[sample])
    sample_state=synth.plasma_state(sample_cells,composition,ioneq_path=table.path)
    charge=np.zeros(sample.size)
    for z,a in composition.abundances.items():
        if a:
            for q in range(1,z+1):
                charge += q*sample_state.ion_density((_ELEMENTS[z-1],q+1))
    np.testing.assert_allclose(charge,state.electron_density[sample],rtol=1e-12,atol=1e-20)
    def extrema(x): return [float(np.min(x)),float(np.max(x))]
    return dict(status="PASS",cells=int(cells.temperature.size),charge_reference_samples=int(sample.size),
                temperature_K=extrema(state.temperature),hydrogen_density_cm3=extrema(state.hydrogen_density),
                electron_density_cm3=extrema(state.electron_density),electron_per_hydrogen=extrema(state.electron_per_hydrogen),
                mean_molecular_weight=extrema(state.mean_molecular_weight),hydro_mu=state.hydro_mu,
                eos_pressure_ratio=extrema(state.eos_pressure_ratio),
                max_charge_reference_abs_error=float(np.max(np.abs(state.electron_per_hydrogen[sample]-reference))),
                clipped_cells=state.clipped_cells)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path,help="Optional CHIANTI .abund file; default is explicit H/He/O test mixture")
    p.add_argument("--out",type=Path,default=Path("plasma_qualification.json"))
    args=p.parse_args()
    comp=synth.Composition.from_chianti(args.abund_file) if args.abund_file else synth.Composition(
        {"H":1,"He":.1,"O":4.9e-4},source="Explicit H/He/O qualification mixture")
    table=cie.read_ioneq(root=args.root,path=args.ioneq)
    out={"composition":dict(comp.abundances),"composition_source":comp.source,
         "hydrogen_mass_fraction":comp.hydrogen_mass_fraction,"ioneq":str(table.path)}
    fail=False
    for kind in ("athenapp","athenak","athenapk"):
        try:
            out[kind]=qualify(getattr(args,kind),kind,comp,table)
        except Exception as exc:
            out[kind]={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
            fail=True
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
    return int(fail)

if __name__=="__main__":
    raise SystemExit(main())

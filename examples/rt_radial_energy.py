#!/usr/bin/env python3
"""Direct radial energy accounting on a prescribed H/He plasma."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chianti-root",type=Path)
    a=parser.parse_args()
    p=PreparedRadialEnergy(Path(__file__).resolve().parents[1]/"atomic",
        IonLayout((1,2)),EnergyGrid.logarithmic(10,1000,30),
        mode="detailed" if a.chianti_root else "fs10",chianti_root=a.chianti_root)
    g=SphericalShellGrid(np.geomspace(1e18,1e19,17));n=g.nshells
    x=np.linspace(.01,.95,n)
    s=PlasmaState(p.opacity.layout,np.full(n,1e4),np.geomspace(10,1,n),[1.,.1],
        np.column_stack([x,1-x,x,(1-x)/2,(1-x)/2]))
    r=p.evaluate(g,s,p.grid.bin(SED([10.,1000.],[1e38,1e36])))
    print("mode:",r.mode)
    print("absorbed power [erg/s]:",r.absorbed_species_erg_s.sum())
    print("local electron heat [erg/s]:",r.heat_erg_s.sum())
    print("signed relaxation remainder [erg/s]:",r.signed_relaxation_remainder_erg_s.sum())
    print("max global energy closure:",np.max(abs(r.global_energy_relative_closure)))

if __name__=="__main__":main()

#!/usr/bin/env python3
"""Direct primary rates in prescribed H/He shells (no ionization solve)."""
from pathlib import Path
import numpy as np
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_photoionization import evaluate_primary_photoionization

def main():
    atomic=Path(__file__).resolve().parents[1]/"atomic"
    layout=IonLayout((1,2))
    p=PreparedIonicOpacity(atomic,layout,EnergyGrid.logarithmic(10,1000,30),align_thresholds=True)
    shells=SphericalShellGrid(np.geomspace(1e18,1e19,129))
    n=shells.nshells
    f=np.linspace(.01,.95,n)
    s=PlasmaState(layout,np.full(n,1e4),np.geomspace(100,1,n),[1,.1],
                   np.column_stack([f,1-f,f,(1-f)/2,(1-f)/2]))
    source=p.grid.bin(SED([10.,1000.],[1e38,1e36]))
    r=evaluate_primary_photoionization(p,shells,s,source)
    print("cells, stages:",r.gamma_s.shape)
    print("H I gamma first shell [s^-1]:",r.gamma_s[0,layout.stage_index(1,0)])
    print("total primary absorption [photons/s]:",r.absorbed_photon_rate_s.sum())
    print("maximum global group closure:",np.max(abs(r.global_group_relative_closure)))

if __name__=="__main__":main()

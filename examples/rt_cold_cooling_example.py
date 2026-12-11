#!/usr/bin/env python3
"""Prescribed cold electron-only diagnostic; no thermal or ionization solve.

python examples/rt_cold_cooling_example.py --chianti-root ./chianti --temperature 300
"""
import argparse
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chianti-root',required=True);p.add_argument('--temperature',type=float,default=300.);a=p.parse_args()
    l=rt.IonLayout((1,2,6,7,8,10,12,14,16,26));ab=[1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5]
    f=np.zeros(l.nstages);f[np.asarray(l.offsets[:-1])]=.8;f[np.asarray(l.offsets[:-1])+1]=.2
    state=rt.PlasmaState(l,[a.temperature],[100.],ab,[f]);provider=rt.ColdAtomicCooling(a.chianti_root);nodes=provider.prepare_nodes(l,[a.temperature],missing='partial',exclude_inverted_radiative=True,generalized_metastable=True)
    rec=rt.RecombinationThermalLosses(a.chianti_root);cont=rt.ChiantiContinuumLosses(a.chianti_root)
    v=rt.cold_thermal_losses(state,nodes,rec,cont,missing='partial',mao_unavailable='derivative',gaunt_outside='clip');r=v.rates
    print('Prescribed plasma; cold fit validity unverified:',v.fit_validity_unverified)
    print('CEL + DI + EA:',r.baseline.total_power)
    print('RR, DR, FF:',r.ion_rr_power.sum(1),r.ion_dr_power.sum(1),r.ion_free_free_power.sum(1))
    print('Electron cooling (erg cm^-3 s^-1):',r.electron_cooling)
    print('Missing/partial CEL stages:',r.baseline.missing_cel.sum(1),r.baseline.partial_cel.sum(1))
    print('Mao stages, Sutherland clipped stages:',v.mao_used.sum(1),v.gaunt_outside.sum(1))
    print('Unresolved recombination moments:',r.recombination.missing_moment.sum())
    print('SCUPS records outside knot span:',v.scups_outside.sum(1))

if __name__=='__main__':main()

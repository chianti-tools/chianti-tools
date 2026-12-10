#!/usr/bin/env python3
"""Fixed-temperature equilibrium using the evaluated reference rate table."""
import argparse
from pathlib import Path
from chianti_tools import rt
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rate-comparison',type=Path,required=True);p.add_argument('--sed',type=Path,required=True);p.add_argument('--threads',type=int,default=1);a=p.parse_args()
root=Path(__file__).resolve().parents[1];table=rt.ElectronRateTable.from_comparison(a.rate_comparison);layout=table.layout;data=rt.PhotoCrossSections(root/'atomic');grid=rt.EnergyGrid.logarithmic(1,1e5,512,thresholds_eV=data.thresholds(layout));sed=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45);field=rt.PointSource(sed).thin_field([[1,0,0],[1e4,0,0]],grid)
branches=rt.AugerProbabilities(root/'atomic/auger/table2').kernels(data,layout,grid,missing='single');ab=[1,.085]+[1e-4]*8 # illustrative, not BHW composition
s=branches.solve(table,[1e4,1e5],[100,100],ab,field,threads=a.threads)
print('provider:',table.provenance);print('model:',s.model,'unlisted shells explicitly assumed single:',len(branches.missing_shells));print('ne [cm^-3]:',s.electron_density_cm3);print('charge residual:',s.relative_charge_error)
for z,lo,hi in zip(layout.atomic_numbers,layout.offsets[:-1],layout.offsets[1:]):print('Z',z,'fractions',s.state.fractions[:,lo:hi])

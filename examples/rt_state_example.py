"""M12.1 state/ABI example; supplied fractions, NOT a PIE or RT calculation.

make -C src/chianti_tools/cpp rt OPENMP=1
PYTHONPATH=src python examples/rt_state_example.py
"""
from chianti_tools import rt

layout=rt.IonLayout((1,2))  # H q=0,1; He q=0,1,2
state=rt.PlasmaState(layout=layout,temperature_K=[1e4,2e4],
    hydrogen_density_cm3=[10.,20.],abundance_per_H=[1.,0.1],
    fractions=[[0.,1.,0.,0.,1.],[1.,0.,0.,1.,0.]])
field=rt.RadiationField([13.6,54.4,100.],[[1e8,1e6],[0.,0.]])
print('RT native status:',rt.native_rt_status())
print('packed stage offsets:',layout.offsets)
print('electron density [cm^-3]:',rt.electron_density(state))
print('supplied local photon intensity [cm^-2 s^-1 per group]:',field.photon_intensity_cm2_s)

"""Read a real or analytical SED and construct conservative source groups.

python examples/rt_sed_example.py --sed examples/sed/pg1211_spectrum.dat --format nu_nuFnu --relative-shape --ionizing-luminosity 1.567e45
python examples/rt_sed_example.py --sed sed/standard.spectrum1 --format starburst99
python examples/rt_sed_example.py --sed sed/evolving/standard.spectrum1 --format starburst99 --age-myr 5
"""
import argparse
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sed'); p.add_argument('--format',default='starburst99'); p.add_argument('--age-myr',type=float); p.add_argument('--component',default='stellar',choices=['stellar','total','nebular']); p.add_argument('--groups',type=int,default=128)
    from chianti_tools.rt.sed import RYD_EV
    p.add_argument('--ionizing-luminosity',type=float,help='Target ionizing luminosity in erg/s')
    p.add_argument('--ionizing-emin-eV',type=float,default=RYD_EV)
    p.add_argument('--ionizing-emax-eV',type=float,default=1000*RYD_EV)
    p.add_argument('--relative-shape',action='store_true',help='Read relative spectrum with sample-count header')
    a=p.parse_args()
    if a.relative_shape:
        if a.sed is None or a.ionizing_luminosity is None: p.error('--relative-shape requires --sed and --ionizing-luminosity')
        s=rt.SED.from_shape(a.sed,format=a.format,ionizing_luminosity_erg_s=a.ionizing_luminosity,emin_eV=a.ionizing_emin_eV,emax_eV=a.ionizing_emax_eV)
    elif a.sed is None: s=rt.SED.blackbody(40000,luminosity_erg_s=1e40)
    elif a.format=='starburst99': s=rt.SED.from_starburst99(a.sed,age_myr=a.age_myr,component=a.component)
    else: s=rt.SED.from_table(a.sed,format=a.format)
    if not a.relative_shape and a.ionizing_luminosity is not None:
        s=s.with_ionizing_luminosity(a.ionizing_luminosity,emin_eV=a.ionizing_emin_eV,emax_eV=a.ionizing_emax_eV)
    print("L_ion [erg/s] over",a.ionizing_emin_eV,a.ionizing_emax_eV,"eV:",s.ionizing_luminosity(a.ionizing_emin_eV,a.ionizing_emax_eV))
    g=rt.EnergyGrid.logarithmic(s.energy_eV[0],s.energy_eV[-1],a.groups,thresholds_eV=[13.6,24.6,54.4]); b=g.bin(s)
    print('L [erg/s]:',s.bolometric_luminosity(),'Q_H [photons/s]:',s.photon_rate(13.6)); print('groups:',len(b.photon_rate_s),'L grouped:',b.luminosity_erg_s.sum(),'Q grouped:',b.photon_rate_s.sum())
    u,xi=rt.PointSource(s).ionization_parameters([[1,0,0],[10,0,0]],100)
    print('thin U at 1,10 pc:',u,'xi:',xi)
if __name__=='__main__': main()

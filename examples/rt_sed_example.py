"""Read a real or analytical SED and construct conservative source groups.

python examples/rt_sed_example.py --sed sed/pg1211_sed.dat --format log_nu_log_nuLnu
python examples/rt_sed_example.py --sed sed/standard.spectrum1 --format starburst99
python examples/rt_sed_example.py --sed sed/evolving/standard.spectrum1 --format starburst99 --age-myr 5
"""
import argparse
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sed'); p.add_argument('--format',default='starburst99'); p.add_argument('--age-myr',type=float); p.add_argument('--component',default='stellar',choices=['stellar','total','nebular']); p.add_argument('--groups',type=int,default=128)
    a=p.parse_args()
    if a.sed is None: s=rt.SED.blackbody(40000,luminosity_erg_s=1e40)
    elif a.format=='starburst99': s=rt.SED.from_starburst99(a.sed,age_myr=a.age_myr,component=a.component)
    else: s=rt.SED.from_table(a.sed,format=a.format)
    g=rt.EnergyGrid.logarithmic(s.energy_eV[0],s.energy_eV[-1],a.groups,thresholds_eV=[13.6,24.6,54.4]); b=g.bin(s)
    print('L [erg/s]:',s.bolometric_luminosity(),'Q_H [photons/s]:',s.photon_rate(13.6)); print('groups:',len(b.photon_rate_s),'L grouped:',b.luminosity_erg_s.sum(),'Q grouped:',b.photon_rate_s.sum())
    u,xi=rt.PointSource(s).ionization_parameters([[1,0,0],[10,0,0]],100)
    print('thin U at 1,10 pc:',u,'xi:',xi)
if __name__=='__main__': main()

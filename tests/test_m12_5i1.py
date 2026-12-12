import numpy as np
import pytest
from chianti_tools import rt
from pathlib import Path
from test_m12_5f import raw_hydrogen
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'qualification/private/m12_5/m12_5i1/superwind_reference'

@pytest.mark.parametrize('name',['ism','gnat','gass10'])
def test_actual_gf(name):
    l=rt.IonLayout((1,2,6,7,8,10,12,14,16,26)); t=np.geomspace(1e4,1e8,81); a=rt.read_superwind_abundance(REF/'abundances.dat',name); f=rt.superwind_cie_fractions(l,t,REF/'cie_ion_fractions'); s=rt.PlasmaState(l,t,np.ones(len(t)),a[np.array(l.atomic_numbers)-1],f); gf=rt.GnatFerlandCooling(ROOT/'atomic/cooling'); d=rt.compare_cooling(s,gf,abundance_30=a); np.testing.assert_allclose(d['gf_same']*d['electron_density_cm3'],gf.prepare_table(l).volume_rates(s).total_power,rtol=1e-14); assert np.all(d['gf_published_30']>=d['gf_published']); assert np.all(d['gf_same_plus_published_extra']>=d['gf_same'])

def test_charge_order(tmp_path):
    (tmp_path/'cie_Z01.dat').write_text('4 0 1\n5 1 0\n'); l=rt.IonLayout((1,)); np.testing.assert_allclose(rt.superwind_cie_fractions(l,[1e4,10**4.5,1e5],tmp_path),[[1,0],[.5,.5],[0,1]])
    with pytest.raises(ValueError):rt.superwind_cie_fractions(l,[1e3],tmp_path)

def test_modern_contraction(tmp_path):
    raw_hydrogen(tmp_path); l=rt.IonLayout((1,)); t=[1e4,1e6]; b=rt.ChiantiCooling(tmp_path).prepare_table(l,t); rec=rt.RecombinationThermalLosses(tmp_path).evaluate(l,t); s=rt.PlasmaState(l,t,[0,100],[1],[[1,0],[.1,.9]]); gf=rt.GnatFerlandCooling(ROOT/'atomic/cooling'); d=rt.compare_cooling(s,gf,baseline=b,recombination=rec,gaunt=1.2); v=rt.modern_thermal_losses(s,b,rec,gaunt_factor=1.2); np.testing.assert_allclose(d['modern_total']*d['electron_density_cm3']*s.hydrogen_density_cm3,v.electron_cooling,rtol=1e-14); assert np.isfinite(d['modern_total']).all(); assert d['modern_process'].shape==(2,6)
    with pytest.raises(ValueError):rt.compare_cooling(s,gf,baseline=b)

def test_abundance_validation(tmp_path):
    p=tmp_path/'a';p.write_text('ism: 1 2\n');
    with pytest.raises(ValueError):rt.read_superwind_abundance(p)

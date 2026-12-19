import math
from types import SimpleNamespace as N
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path
from chianti_tools.rt import bhw_multiion_coverage as m

def fixture():
    stages=[z for z,_ in m.ELEMENTS]
    hot=dict(atomic_numbers=stages,stage_em_cm3_1=[1.]*sum(z+1 for z in stages),
             not_luminosity=True,temperature_K=[1.01e8,9.99e8],native_rows=5,volume_cm3=10.)
    k1=dict(cie_cells=5,cie_volume_cm3=10.,lines=[dict(name=k,hot_modeled_volume_cm3=10.,hot_power=0.) for k in list(m.LEGACY)+['Halpha','Hbeta']])
    maps={f"hot_CIE_{k}_RR":dict(modeled_volume_cm3=2.,power_erg_s=1.) for k in m.HYDROGENIC}
    lines={}
    for k,(z,q) in m.XRAY.items():
        for c in ('w','x','y','z') if z-q==2 else ('Lyalpha1','Lyalpha2'):
            name=k+'_'+c
            lines[name]=dict(hot_volume_cm3={'known':0.,'above_source':10.},hot_ionic_em_cm3_1={'known':0.,'above_source':1.},
                hot_counts={'known':0,'above_source':5},warm_gap_volume_cm3=0.)
            maps['D5c_hot_CIE_'+name]=dict(modeled_volume_cm3=0.,power_erg_s=0.)
    return dict(d1={'hot_diagnostic':hot},d5e={'coverage':dict(hot_cells=5,lines=lines,other_volume_cm3=[1.,2.,3.,4.])},d5d={'maps':maps},k1b=k1)

class TestCoverage(unittest.TestCase):
    def test_full_stage_and_family_partition(self):
        out=m.build_inventory(**fixture());s=out['stages']
        assert len(s)==112 and sum(x['family']=='bare' for x in s)==10
        assert sum(x['family']=='hydrogenic' for x in s)==10
        assert sum(x['family']=='helium_like' for x in s)==9
        assert len(out['sequence_discovery_targets'])==19
        assert len({(x['Z'],x['charge']) for x in s})==112

    def test_existing_and_missing_distinct(self):
        out=m.build_inventory(**fixture());rows=out['existing_line_channels']
        assert len(rows)==39 and len({x['line'] for x in rows})==33
        assert next(x for x in rows if x['line']=='OIII_5007')['hot_known_power_erg_s']==0.
        for x in rows:
            if x['channel']=='radiative_recombination':assert x['hot_known_volume_fraction']==.2
            if x['channel'] in ('ground_impact','D5c_selected_excitation'):assert x['hot_known_power_erg_s'] is None
        assert out['full_emission_coverage'] is False

    def test_zero_em_not_a_zero_line(self):
        f=fixture();f['d1']['hot_diagnostic']['stage_em_cm3_1'][0]=0.
        assert m.stage_inventory(f['d1']['hot_diagnostic'])[0]['bound_line_status']=='not_inferred_from_EM'

    def test_fail_closed(self):
        for change in ['element','stage','nan','reason','line','volume','map']:
            with self.subTest(change=change):
                f=fixture();h=f['d1']['hot_diagnostic'];c=f['d5e']['coverage']
                if change=='element':h['atomic_numbers'][0]=3
                if change=='stage':h['stage_em_cm3_1'].pop()
                if change=='nan':h['stage_em_cm3_1'][0]=math.nan
                if change=='reason':c['lines']['SiXIII_w']['hot_ionic_em_cm3_1']['above_source']=2
                if change=='line':del c['lines']['SiXIII_w']
                if change=='volume':f['k1b']['cie_volume_cm3']=8.
                if change=='map':f['d5d']['maps']['D5c_hot_CIE_SiXIII_w']['modeled_volume_cm3']=1.
                with self.assertRaises(ValueError):m.build_inventory(**f)

    def test_live_missing_and_bare(self):
        with TemporaryDirectory() as d:
            tmp_path=Path(d)
            (tmp_path/'VERSION').write_text('11.0.2\n')
            rows=[];r=m.atomic_inventory(tmp_path,m.stage_inventory(fixture()['d1']['hot_diagnostic']),rows.append)
            assert len(r['stages'])==112 and not rows
            assert sum(x['status']=='bare_no_bound_bound_catalog' for x in r['stages'])==10
            assert sum(x['status']=='missing_structure_or_radiative' for x in r['stages'])==102

    def test_live_discovery_no_physics(self):
        with TemporaryDirectory() as d:
            tmp_path=Path(d)
            (tmp_path/'VERSION').write_text('11.0.2\n');p=tmp_path/'h/h_1';p.mkdir(parents=True)
            for ext in ('.elvlc','.wgfa','.scups'):(p/('h_1'+ext)).write_text('fixture')
            with patch.object(m.io,'extract_references',return_value=[]), patch.object(m.io,'read_levels_raw',return_value=[N(level=1),N(level=2)]), patch.object(m.io,'read_aij_raw',return_value=[N(lower=1,upper=2,wavelength=-1215.,a_value=1.),N(lower=1,upper=2,wavelength=0.,a_value=1.)]), patch.object(m.io,'read_collisions_raw',return_value=([N(lower=1,upper=2,spline_type=1)],p,'scups')):
                rows=[];r=m.atomic_inventory(tmp_path,[dict(Z=1,charge=0,symbol='h',family='hydrogenic')],rows.append)
            assert len(rows)==1 and rows[0]['theoretical'] and rows[0]['direct_collision_pair']
            assert r['stages'][0]['zero_wavelength_rows']==1 and r['stages'][0]['source_T_K'] is None
            assert r['physical_validation'] is False

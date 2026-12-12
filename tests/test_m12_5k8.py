"""Actual radial replay orchestration, masks, anchors and archive safeguards.

Standard-library unittest cases are also discoverable by pytest.
"""
from dataclasses import replace
from pathlib import Path
from types import MappingProxyType
from unittest.mock import patch
import hashlib
import io
import json
import sys
import tarfile
import tempfile
import unittest
import numpy as np
from chianti_tools import rt
from chianti_tools.rt.superwind_state import SuperwindState
from chianti_tools.rt.cooling_table import WARM_LAYOUT
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_5k8 as k8


def make_tar(p,rows):
    with tarfile.open(p,'w:gz') as f:
        for name,data in rows:
            m=tarfile.TarInfo(name);m.size=len(data);f.addfile(m,io.BytesIO(data))


def snapshot():
    l=WARM_LAYOUT;n=3
    f=np.zeros((n,l.nstages));f[:,np.array(l.offsets[:-1])]=1;f[:,0]=0;f[:,1]=1
    a=np.zeros(len(l.atomic_numbers));a[0]=1
    s=rt.PlasmaState(l,[9999.999,2e4,2e8],[1.,2.,3.],a,f)
    v=np.array([1.,2.,3.])*1e58;rho=np.ones(n)*1e-24
    masks={'floor_ambiguous':np.array([True,False,False])}
    diag={'cooling_rate':np.zeros(n),'photoheating_rate':np.zeros(n)}
    return SuperwindState(s,.1,4,'nei','primitive_passive_scalars',np.array([1.5,2.5,3.5]),np.array([1.,2.,3.]),np.array([2.,3.,4.]),v,v*1e-6/(4*np.pi),1e-6,1e-6,rho,np.ones(n)*1e-12,np.zeros((n,3)),np.ones(n),s.hydrogen_density_cm3,s.hydrogen_density_cm3,np.r_[1.,np.zeros(29)],5/3,MappingProxyType(masks),MappingProxyType(diag),MappingProxyType({}))


def table():
    t=np.array([1e4,1e5,1e8]);l=WARM_LAYOUT;n=l.nstages
    c=np.full((3,n,6),1e-25);neutral=np.array(l.offsets[:-1]);bare=np.array(l.offsets[1:])-1
    c[:,bare,:3]=0;c[:,bare,4]=0;c[:,neutral,3:]=0
    b=np.zeros(n,bool);d=np.zeros((3,n),bool)
    return rt.ModernCoolingNodes(t,c,b,b.copy(),np.zeros((n,2),bool),b.copy(),d,d.copy(),{'a':'a'*64})


def anchor_fixture():
    return dict(model='nei',policy='strict_warm',evaluated_cells=2,gf_erg_s=5.,modern_erg_s=6.),dict(physical=[dict(case='root/production_nei_final_strict_warm.npz',cells=2,gf_integrated_erg_s=5.,modern_integrated_erg_s=6.)])


class TestRadialReplay(unittest.TestCase):
    def test_inventory(self):
        n=k8.expected_members({'datafile1A.txt':'hash'})
        self.assertEqual(len(n),252)
        self.assertEqual(sum(x.endswith('.athdf') for x in n),230)
        self.assertIn('runs/smoke/nei_pie_rt/superwind.uov.00001.athdf',n)
        self.assertIn('runs/production/adiabatic/superwind.prim.00020.athdf',n)

    def test_reference_integrity(self):
        r=json.loads(k8.REF.read_text())
        self.assertTrue(all(k8.digest(k8.ROOT/k)==v for k,v in r['files'].items()))

    def test_reject_wrong_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'wrong.tar.gz';p.write_bytes(b'wrong')
            for loader in (k8.accepted_k7,lambda p:k8.load_cache(p,None,p.parent),lambda p:k8.extract_profiles(p,p.parent,{})):
                with self.subTest(loader=loader),self.assertRaisesRegex(ValueError,'incorrect'):loader(p)

    def test_extract_rejects(self):
        for kind in ('missing','duplicate','nonregular','gf_hash'):
            with self.subTest(kind=kind),tempfile.TemporaryDirectory() as tmp:
                tmp=Path(tmp);name='atomic/cooling/GF.txt';prefix=k8.PREFIX;p=tmp/'test.tar.gz'
                rows=[(prefix+name,b'good')]
                if kind=='missing':rows=[]
                elif kind=='duplicate':rows*=2
                if kind=='nonregular':
                    with tarfile.open(p,'w:gz') as f:
                        m=tarfile.TarInfo(prefix+name);m.type=tarfile.SYMTYPE;m.linkname='/etc/passwd';f.addfile(m)
                else:make_tar(p,rows)
                with patch.object(k8,'SUPERWIND_SHA',k8.digest(p)),patch.object(k8,'expected_members',lambda x:{name}),self.assertRaises(ValueError):
                    k8.extract_profiles(p,tmp/'out',{'GF.txt':'wrong'})

    def test_extract_allowlist(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp);p=tmp/'test.tar.gz';name='atomic/cooling/GF.txt'
            make_tar(p,[(k8.PREFIX+name,b'good'),(k8.PREFIX+'../../escape',b'bad')]);h=hashlib.sha256(b'good').hexdigest()
            with patch.object(k8,'SUPERWIND_SHA',k8.digest(p)),patch.object(k8,'expected_members',lambda x:{name}):
                self.assertEqual(k8.extract_profiles(p,tmp/'out',{'GF.txt':h}),{name:h})
            self.assertFalse((tmp/'escape').exists())

    def test_final_anchor(self):
        r,p=anchor_fixture();self.assertEqual(k8.final_anchor(r,p),0.)

    def test_final_anchor_failure(self):
        for kind in ('missing','duplicate','cells','gf','modern'):
            with self.subTest(kind=kind):
                r,p=anchor_fixture()
                if kind=='missing':p['physical']=[]
                elif kind=='duplicate':p['physical']*=2
                elif kind=='cells':r['evaluated_cells']=3
                elif kind=='gf':r['gf_erg_s']*=2
                else:r['modern_erg_s']*=2
                with self.assertRaises(ValueError):k8.final_anchor(r,p)

    def test_policy_replay(self):
        if not rt.native_rt_status()['available']:self.skipTest('optional native library')
        s=snapshot();nodes=table();gf=rt.GnatFerlandCooling(k8.ROOT/'atomic/cooling').prepare_table(nodes.layout)
        with rt.prepare_modern_cooling_total(nodes) as prepared:
            for policy,expected in [('strict_warm',[False,True,False]),('floor_boundary',[True,True,False])]:
                with self.subTest(policy=policy):
                    r,a=k8.evaluate_policy(s,nodes,gf,prepared,policy,1)
                    np.testing.assert_array_equal(a['evaluated'],expected)
                    m=a['evaluated'];self.assertTrue(np.isnan(a['cooling_modern_erg_cm_minus3_s'][~m]).all())
                    self.assertEqual(r['evaluated_cells'],sum(expected));self.assertGreater(r['modern_erg_s'],0)
                    self.assertTrue(np.isclose(r['modern_erg_s'],a['cumulative_modern_erg_s'][-1],rtol=1e-14))
                    self.assertTrue(np.isclose(r['modern_wedge_erg_s'],r['modern_erg_s']*s.solid_angle_input_sr/(4*np.pi),rtol=1e-14))
                    self.assertTrue(np.isfinite(a['cooling_only_time_s'][m]).all());self.assertLessEqual(max(r['errors'].values()),k8.TARGET)

    def test_empty_policy(self):
        s=snapshot();st=s.plasma_state;st=rt.PlasmaState(st.layout,[1e3,2e3,3e3],st.hydrogen_density_cm3,st.abundance_per_H,st.fractions);s=replace(s,plasma_state=st)
        r,a=k8.evaluate_policy(s,None,None,None,'strict_warm',1)
        self.assertEqual(r['evaluated_cells'],0);self.assertEqual(r['modern_erg_s'],0);self.assertIsNone(r['modern_over_gf'])
        self.assertTrue(np.isnan(a['cooling_modern_erg_cm_minus3_s']).all());self.assertTrue(np.all(a['cumulative_modern_erg_s']==0))

    def test_bad_policy(self):
        with self.assertRaises(ValueError):k8.evaluate_policy(snapshot(),None,None,None,'cold',1)


if __name__=='__main__':unittest.main()

import hashlib
import math
import unittest
import tempfile
from pathlib import Path

# Use standard-library tests to avoid test-runner dependency.
from chianti_tools.rt import bhw_xray_published as p

def fixture(n):
    return '\n'.join(f'{i:2d} {j:2d}'+''.join(f' {1+k:8.2E}' for k in range(n)) for i in range(1,25) for j in range(i+1,26)).encode()

def meta(raw,**kw):
    m=dict(schema='ct-published-excitation-v1', citation='manufactured',source_url='fixture',
           table_id='fixture',version='1',convention_reference='fixture',rights_reference='fixture',
           lower_level='1',upper_level='2',rights_status='permission_pending',
           method='other_benchmark',Z=26,charge=24,threshold_keV=10.,
           sha256=hashlib.sha256(raw).hexdigest(),energy_axis='excess',energy_unit='keV',
           quantity='cross_section',sigma_convention='barn')
    m.update(kw);return m

class TestPublishedReaders(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.f = Path(self.tmp.name)/'q'

    def test_cds_all_pairs(self):
        for table,n in ((4,6),(5,12)):
            q=p.cds_collision(fixture(n),table=table)
            self.assertEqual(len(q),300)
            self.assertEqual(q[1,25],tuple(range(1,n+1)))

    def test_cds_corruption(self):
        r=fixture(6).splitlines()
        r[-1]=r[0]
        with self.assertRaises(ValueError): p.cds_collision(b'\n'.join(r),table=4)

    def test_cds_effective_not_raw(self):
        with self.assertRaises(ValueError): p.cds_collision(fixture(12),table=4)

    def test_cds_levels(self):
        rows=[]
        for i in range(1,26):
            s=f'{i:2d} 1s '+f'Term{i:<8}'+' '+''.join(f'{i-1:9.5f} ' for _ in range(5))+f'{i-1:8.4f}'
            self.assertEqual(len(s),77)
            rows.append(s)
        d=p.cds_levels('\n'.join(rows).encode())
        self.assertEqual(d[25]['energy_Ryd'],24)

    def test_cds_radiative(self):
        for t,n in ((2,197),(3,189)):
            r=[f'{i:2d} {j:2d}'+''.join(f' {k:9.3E}' for k in range(1,8)) for i in range(1,25) for j in range(i+1,26)]
            d=p.cds_radiative('\n'.join(r[:n]).encode(),table=t)
            self.assertEqual(len(d),n)
            self.assertEqual(d[1,2]['A_quadrupole_s_1'],5.)

    def test_cross_section(self):
        raw=b'0 2\n5 3\n'; self.f.write_bytes(raw)
        q=p.read_two_column(self.f,meta(raw))
        self.assertEqual(q['energy_keV'],[10,15])
        self.assertTrue(all(math.isclose(a,b,rel_tol=1e-13) for a,b in zip(q['sigma_cm2'],[2e-24,3e-24])))
        self.assertTrue(q['threshold_node_present'] and not q['production_activation'])

    def test_omega(self):
        for conv,rel in [('nonrel_E_over_Ryd',False),('rel_p2_over_2m_Ryd',True)]:
            raw=b'1 2\n2 3'; self.f.write_bytes(raw)
            m=meta(raw,quantity='collision_strength',sigma_convention=conv,g_lower=2,
                   energy_axis='threshold_ratio',energy_unit='dimensionless')
            q=p.read_two_column(self.f,m)
            expect=math.pi*(5.29177210903e-9)**2*2/(2*10/.013605693122994)
            if rel: expect/=1+10/(2*510.99895069)
            self.assertTrue(math.isclose(q['sigma_cm2'][0],expect,rel_tol=1e-13))

    def test_fail_closed(self):
        raw=b'0 2\n5 3'; self.f.write_bytes(raw)
        for kw in [dict(quantity='effective_collision_strength'),dict(sigma_convention='unknown'),dict(rights_status=''),dict(sha256='0'*64)]:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                p.read_two_column(self.f,meta(raw,**kw))

    def test_malformed(self):
        for raw in [b'2 3\n1 2',b'1 NaN\n2 3',b'1 -3\n2 4',b'1 2\n1 3']:
            self.f.write_bytes(raw)
            with self.subTest(raw=raw), self.assertRaises(ValueError): p.read_two_column(self.f,meta(raw))

    def test_threshold_gap(self):
        raw=b'1 2\n2 3'; self.f.write_bytes(raw)
        self.assertFalse(p.read_two_column(self.f,meta(raw))['threshold_node_present'])

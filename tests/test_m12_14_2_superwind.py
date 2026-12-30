import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
import qualify_m12_14_2 as q

class Suite(unittest.TestCase):
    def test_frozen_provenance(self):
        if not (Path(__file__).resolve().parents[1]/"frozen-references").is_dir():
            self.skipTest("private frozen evidence not distributed")
        r=q.compact();self.assertFalse(r['actual_pairs_read']);self.assertEqual(r['domain_pc'],[1.,16.5625])
    def test_both_matched_identities(self):
        for name,pair in [('workstation',q.WORKSTATION_PAIR),('archive',q.ARCHIVE_PAIR)]:
            self.assertEqual(q.classify_superwind(dict(q.COMMON_INPUTS,prim=pair[0],uov=pair[1]),name),name)
    def test_identify_independently_of_directory(self):
        for name,pair in [('archive',q.ARCHIVE_PAIR),('workstation',q.WORKSTATION_PAIR)]:
            self.assertEqual(q.identify_pair(dict(q.COMMON_INPUTS,prim=pair[0],uov=pair[1])),name)
    def test_auto_identity_rejects_mixed_and_bad_sed(self):
        with self.assertRaises(ValueError):
            q.identify_pair(dict(q.COMMON_INPUTS,prim=q.ARCHIVE_PAIR[0],uov=q.WORKSTATION_PAIR[1]))
        with self.assertRaises(ValueError):
            q.identify_pair(dict(q.COMMON_INPUTS,prim=q.ARCHIVE_PAIR[0],uov=q.ARCHIVE_PAIR[1],sed='wrong'))
    def test_single_and_optional_dual_selection(self):
        from types import SimpleNamespace
        a=SimpleNamespace(**{k:Path(k) for k in ('prim','uov','input','abundance','sed','atomic_root','library')},second_prim=None,second_uov=None)
        self.assertEqual(q.requested_pairs(a),[(a.prim,a.uov)])
        a.second_prim=Path('second_prim')
        with self.assertRaises(ValueError):q.requested_pairs(a)
        a.second_uov=Path('second_uov')
        self.assertEqual(len(q.requested_pairs(a)),2)
    def test_single_comparison_explicitly_deferred(self):
        c=q.comparison_state(['archive'])
        self.assertFalse(c['performed']);self.assertEqual(c['missing_identity'],'workstation')
        self.assertEqual(c['status'],'DEFERRED_SECOND_DISTINCT_PAIR_NOT_SUPPLIED')
        self.assertFalse(q.comparison_state(['archive','workstation'])['performed'])
        with self.assertRaises(ValueError):q.comparison_state(['archive','archive'])
    def test_mixed_pair_rejected(self):
        with self.assertRaises(ValueError):q.classify_superwind(dict(q.COMMON_INPUTS,prim=q.WORKSTATION_PAIR[0],uov=q.ARCHIVE_PAIR[1]),'workstation')
    def test_common_input_rejected(self):
        with self.assertRaises(ValueError):q.classify_superwind(dict(q.COMMON_INPUTS,prim=q.ARCHIVE_PAIR[0],uov=q.ARCHIVE_PAIR[1],sed='wrong'),'archive')
    def test_domain_matching(self):
        f=np.linspace(1,16.5625,129)*q.PC;q.domain_check(f,f.copy());g=f.copy();g[42]*=1.00001
        with self.assertRaises(ValueError):q.domain_check(f,g)
    def test_analytic_nonuniform_zero_thin_thick(self):
        from chianti_tools.rt.radial_transport import SphericalShellGrid,transport_photons
        grid=SphericalShellGrid([1.,2.,4.,9.]);k=np.array([[0.,1e-9,1000],[1e-12,2.,1],[1.,0.,0.]])
        inc=np.array([1e40,4e36,0.]);r=transport_photons(grid,k,inc)
        self.assertLess(max(q.audit_moment(grid.widths_cm,k,inc,r.face_photon_rate_s,r.absorbed_photon_rate_s).values()),2e-12)
        face,dep=q.analytic_faces(grid.widths_cm,k,np.ones(3));self.assertEqual(face[1,2],0.);self.assertEqual(dep[0,2],1.)
    def test_corrupt_transport_rejected(self):
        w=np.array([1.]);k=np.array([[1.]]);i=np.array([10.]);f,d=q.analytic_faces(w,k,i)
        with self.assertRaises(ValueError):q.audit_moment(w,k,i,f*i,d*i+1)
    def test_nonfinite_or_negative_opacity(self):
        for v in [-1.,float('nan')]:
            with self.assertRaises(ValueError):q.analytic_faces([1.],[[v]],[1.])
    def test_element_charge(self):
        ne,norm=q.populations([[.2,.8,.1,.4,.5]],[2.],[1.,.1],[1,2]);np.testing.assert_allclose(ne,[1.88]);self.assertEqual(norm,0.)
    def test_unnormalized_population_rejected(self):
        with self.assertRaises(ValueError):q.populations([[.2,.7]],[1.],[1.],[1])
if __name__=='__main__': unittest.main()

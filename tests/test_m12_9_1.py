"""Only M12.9.1 geometry/transfer fixtures; no atomic-data qualification."""
import itertools
import math
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from chianti_tools.rt.amr_geometry import (
    LeafMesh, LeafIndex, select_volume, projected_volume, overlap_receipt)
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.rt.amr_transfer import CellField, integrate_column, formal_transfer

RTOL=2e-12
ATOL=2e-12


def cube(n=2):
    return LeafMesh.uniform([-1,-1,-1],[1,1,1],[n]*3)


def adaptive():
    # Root cube split into 8 level-1 children; refine one twice.
    lv=[]; ix=[]
    def split(level,index):
        if level==0 or (level==1 and index==(1,0,0)) or (level==2 and index==(2,0,0)):
            for b in itertools.product(range(2),repeat=3):
                split(level+1,tuple(2*a+c for a,c in zip(index,b)))
        else:
            lv.append(level);ix.append(index)
    split(0,(0,0,0))
    return LeafMesh([-1]*3,[1]*3,[1]*3,lv,ix,ids=np.arange(len(lv))+100)


def oracle(mesh,ray):
    """Independent small-fixture oracle: partition by all coordinate planes
    then locate interval midpoints by half-open membership. No slab/BVH
    routine or per-cell intersection code from production is called."""
    planes=[ray.start_cm,ray.stop_cm]
    for a,d in enumerate(ray.direction):
        if d!=0:
            for coord in np.unique(np.r_[mesh.left_cm[:,a],mesh.right_cm[:,a]]):
                t=(coord-ray.origin_cm[a])/d
                if ray.start_cm<t<ray.stop_cm:
                    planes.append(t)
    cuts=np.unique(planes)
    result=[]
    for l,h in zip(cuts[:-1],cuts[1:]):
        mid=l+(h-l)*.5
        point=ray.origin_cm+mid*ray.direction
        ix=np.flatnonzero(np.all((mesh.left_cm<=point)&(point<mesh.right_cm),axis=1))
        if len(ix)>1:
            raise AssertionError("oracle duplicate ownership")
        if len(ix):
            row=int(ix[0])
            if result and result[-1][0]==row and result[-1][2]==l:
                result[-1]=(row,result[-1][1],h)
            else:
                result.append((row,l,h))
    return result


def path(mesh, o=(-2,0,0), d=(1,0,0), stop=4., start=0.):
    return trace_ray(LeafIndex(mesh,bucket_size=3),Ray(o,d,stop,start))


class GeometryTests(unittest.TestCase):
    def test_uniform_signed_anisotropic(self):
        m=LeafMesh.uniform([-2,-3,4],[2,1,10],[2,4,3])
        self.assertEqual(m.nleaf,24)
        self.assertEqual(m.covered_finest_cells,m.finest_cells)
        assert_allclose(m.volume_cm3,4)
        self.assertEqual(sum(m.volume_cm3),96)
        assert_array_equal(m.indices[0],[0,0,0])
        assert_array_equal(m.indices[-1],[1,3,2])

    def test_adaptive_exact_partition(self):
        m=adaptive()
        self.assertEqual(m.nleaf,22)
        self.assertEqual(m.covered_finest_cells,512)
        self.assertEqual(m.finest_cells,512)
        self.assertEqual(sum(m.volume_cm3),8.)

    def test_duplicate_geometry(self):
        with self.assertRaisesRegex(ValueError,"duplicate leaf geometry"):
            LeafMesh([0]*3,[1]*3,[1]*3,[0,0],[[0]*3,[0]*3])

    def test_duplicate_ids(self):
        with self.assertRaisesRegex(ValueError,"duplicate leaf IDs"):
            LeafMesh([0]*3,[1]*3,[2,1,1],[0,0],[[0]*3,[1,0,0]],ids=[4,4])

    def test_parent_child_overlap_even_with_holes(self):
        with self.assertRaisesRegex(ValueError,"overlapping"):
            LeafMesh([0]*3,[1]*3,[1]*3,[0,2],[[0]*3,[2,1,3]],allow_holes=True)

    def test_holes_explicit(self):
        with self.assertRaisesRegex(ValueError,"incomplete"):
            LeafMesh([0]*3,[2,1,1],[2,1,1],[0],[[1,0,0]])
        m=LeafMesh([0]*3,[2,1,1],[2,1,1],[0],[[1,0,0]],allow_holes=True)
        self.assertEqual(m.coverage_fraction,.5)

    def test_empty_explicit(self):
        m=LeafMesh([0]*3,[1]*3,[1]*3,np.empty(0,int),np.empty((0,3),int),allow_holes=True)
        self.assertEqual(m.nleaf,0)
        p=path(m,o=(-1,.5,.5),stop=3)
        self.assertEqual(p.vacuum_length_cm,1.)

    def test_invalid_geometry_reject(self):
        for args in [([0]*3,[0,1,1],[1]*3,[0],[[0]*3]),
                     ([0]*3,[1]*3,[1]*3,[0],[[1,0,0]]),
                     ([0]*3,[1]*3,[1]*3,[22],[[0]*3]),
                     ([0]*3,[1]*3,[1]*3,[0.5],[[0]*3]),
                     ([0]*3,[1]*3,[True]*3,[0],[[0]*3])]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                LeafMesh(*args,allow_holes=True)
        with self.assertRaises(ValueError):LeafMesh.uniform([0]*3,[1]*3,[100]*3,max_cells=100)

    def test_copied_geometry_and_id_order(self):
        indices=np.array([[1,0,0],[0,0,0]])
        ids=np.array([8,3])
        m=LeafMesh([0]*3,[2,1,1],[2,1,1],[0,0],indices,ids)
        indices[:]=0;ids[:]=0
        assert_array_equal(m.ids,[8,3])
        assert_array_equal(m.indices,[[1,0,0],[0,0,0]])
        with self.assertRaises(ValueError):m.ids[0]=0
        p=path(m,o=(-1,.5,.5),stop=4)
        assert_array_equal(p.ids,[3,8])

    def native_fixture(self,declared=True):
        from chianti_tools.synth.readers._common import HydroCells, MeshInfo
        a=adaptive();n=a.nleaf
        meta=MeshInfo(a.levels,np.arange(n),np.zeros(n,int),"synthetic native","active",
                      tuple(a.domain_left_cm),tuple(a.domain_right_cm),(1,1,1) if declared else None)
        return HydroCells(tuple(a.centers_cm.T.copy()),tuple(a.widths_cm.T.copy()),
                          tuple(np.zeros((3,n))),np.arange(1,n+1,dtype=float),
                          np.ones(n),np.ones(n)*1e4,a.volume_cm3.copy(),0.,"fixture",.61,mesh=meta)

    def test_native_adapter_declared_and_inferred(self):
        for declared in (True,False):
            c=self.native_fixture(declared)
            native=LeafMesh.from_hydro_cells(c)
            assert_allclose(native.volume_cm3,c.cell_volume)
            assert_allclose(native.centers_cm,np.column_stack(c.position_cm))
            assert_array_equal(native.block_ids,c.mesh.grid_id)
            assert_array_equal(native.local_ids,c.mesh.local_cell_id)
            assert_allclose(np.dot(native.volume_cm3,c.mass_density),np.dot(c.cell_volume,c.mass_density))

    def test_native_reject_off_lattice_and_bad_volume(self):
        c=self.native_fixture()
        c.position_cm[0][0]+=.03
        with self.assertRaisesRegex(ValueError,"lattice"):
            LeafMesh.from_hydro_cells(c)
        c=self.native_fixture();c.cell_volume[0]*=2
        with self.assertRaisesRegex(ValueError,"volume"):
            LeafMesh.from_hydro_cells(c)

    def test_native_duplicate_native_pair(self):
        c=self.native_fixture()
        c.mesh=replace(c.mesh,grid_id=np.zeros(len(c.cell_volume),int))
        with self.assertRaisesRegex(ValueError,"duplicate native"):
            LeafMesh.from_hydro_cells(c)

    def test_stream_native_geometry_and_snapshot_identity(self):
        c=self.native_fixture()
        from types import SimpleNamespace
        def chunk(s,source="fixture"):
            m=replace(c.mesh,level=c.mesh.level[s],grid_id=c.mesh.grid_id[s],local_cell_id=c.mesh.local_cell_id[s])
            return SimpleNamespace(mesh=m,source=source,time_myr=c.time_myr,
                position_cm=tuple(x[s] for x in c.position_cm),
                width_cm=tuple(x[s] for x in c.width_cm),cell_volume=c.cell_volume[s])
        chunks=[chunk(slice(None,7)),chunk(slice(7,None))]
        m=LeafMesh.from_hydro_chunks(iter(chunks))
        assert_allclose(m.volume_cm3,c.cell_volume)
        assert_array_equal(m.block_ids,c.mesh.grid_id)
        with self.assertRaisesRegex(ValueError,"one snapshot"):
            LeafMesh.from_hydro_chunks([chunks[0],chunk(slice(7,None),"other")])
        with self.assertRaisesRegex(ValueError,"max_cells"):
            LeafMesh.from_hydro_chunks(chunks,max_cells=10)

    def test_actual_athenak_uniform_vtk_reader(self):
        from chianti_tools.synth.readers import read_athenak,CodeUnits
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/"tiny.vtk"
            f.write_text("# vtk DataFile Version 2.0\n# time=0.1\nASCII\nDATASET STRUCTURED_POINTS\n"
                         "DIMENSIONS 3 2 2\nORIGIN -1 0 0\nSPACING 1 2 3\nCELL_DATA 2\n"+
                         "".join(f"SCALARS {k} float\nLOOKUP_TABLE default\n{v}\n"
                                 for k,v in {"dens":"1 2","velx":"0 0","vely":"0 0","velz":"0 0","eint":"3 6"}.items()))
            c=read_athenak(f,units=CodeUnits(1,1,1));m=LeafMesh.from_hydro_cells(c)
        assert_allclose(m.volume_cm3,[6,6])
        assert_allclose(path(m,o=(-2,1,1.5),stop=4).length_cm,[1,1])


class RayTests(unittest.TestCase):
    def test_axis_and_shared_face(self):
        p=path(cube())
        assert_array_equal(p.ids,[3,7])
        assert_allclose(p.length_cm,[1,1])
        self.assertEqual(p.outside_length_cm,2)
        self.assertEqual(p.vacuum_length_cm,0)

    def test_reverse_direction(self):
        m=adaptive()
        a=path(m,o=(-2,-.8,-.8))
        b=path(m,o=(2,-.8,-.8),d=(-5,0,0))
        assert_array_equal(a.ids,b.ids[::-1])
        assert_allclose(a.length_cm,b.length_cm[::-1],rtol=RTOL,atol=ATOL)

    def test_domain_upper_parallel_outside(self):
        p=path(cube(),o=(-2,1,0))
        self.assertEqual(len(p.ids),0)
        self.assertIsNone(p.domain_interval_cm)

    def test_domain_lower_parallel_inside(self):
        p=path(cube(),o=(-2,-1,-1))
        assert_array_equal(p.ids,[0,4])

    def test_diagonal_corner(self):
        p=path(cube(),o=(-2,-2,-2),d=(1,1,1),stop=7)
        assert_array_equal(p.ids,[0,7])
        assert_allclose(p.length_cm,[math.sqrt(3)]*2,rtol=RTOL,atol=ATOL)

    def test_tangent_corner_zero(self):
        p=path(cube(),o=(-2,0,0),d=(1,1,0),stop=5)
        self.assertEqual(len(p.ids),0)

    def test_finite_clip_inside(self):
        p=path(cube(),start=1.25,stop=2.4)
        assert_allclose(p.length_cm,[.75,.4],rtol=RTOL,atol=ATOL)
        self.assertEqual(p.outside_length_cm,0)
        q=path(cube(),o=(0,.5,.5),d=(1,0,0),stop=.3)
        assert_allclose(q.length_cm,[.3])

    def test_hole_and_vacuum_ledger(self):
        m=LeafMesh([0]*3,[3,1,1],[3,1,1],[0,0],[[0,0,0],[2,0,0]],allow_holes=True)
        p=path(m,o=(-1,.5,.5),stop=5)
        assert_allclose(p.vacuum_intervals_cm,[[2,3]])
        self.assertEqual(p.material_length_cm,2)
        self.assertEqual(p.domain_length_cm,3)
        self.assertEqual(p.outside_length_cm,2)

    def test_invalid_ray(self):
        for d,a,b in [((0,0,0),0,1),((1,0,0),-1,1),((1,0,0),1,1),((1,float("nan"),0),0,1),((1,0,0),0,float("inf"))]:
            with self.subTest(d=d,a=a,b=b),self.assertRaises(ValueError):
                Ray((0,0,0),d,b,a)

    def test_nonrepresentable_ray_chord(self):
        m=LeafMesh.uniform([0]*3,[1]*3,[1]*3)
        with self.assertRaisesRegex(ValueError,"precision"):
            path(m,o=(-1e20,.5,.5),stop=2e20)

    def test_oracle_seeded(self):
        rng=np.random.default_rng(1291)
        for m in (cube(3),adaptive()):
            idx=LeafIndex(m,bucket_size=4)
            for i in range(160):
                o=rng.uniform(-2,2,3)
                d=rng.normal(size=3); start=float(rng.uniform(0,.4));stop=float(rng.uniform(1,6))
                r=Ray(o,d,stop,start)
                p=trace_ray(idx,r)
                ref=oracle(m,r)
                assert_array_equal(p.rows,[v[0] for v in ref])
                assert_allclose(p.enter_cm,[v[1] for v in ref],rtol=RTOL,atol=ATOL)
                assert_allclose(p.exit_cm,[v[2] for v in ref],rtol=RTOL,atol=ATOL)

    def test_index_prunes_path(self):
        m=cube(16);idx=LeafIndex(m)
        p=trace_ray(idx,Ray([-2,.031,.071],[1,0,0],4))
        self.assertEqual(len(p.ids),16)
        self.assertLess(p.tested_leaves,m.nleaf//8)
        assert_allclose(p.material_length_cm,2)

    def test_row_order_invariance(self):
        m=adaptive();rev=np.arange(m.nleaf)[::-1]
        other=LeafMesh(m.domain_left_cm,m.domain_right_cm,m.root_shape,m.levels[rev],m.indices[rev],m.ids[rev])
        p=path(m,o=(-2,-.8,-.8));q=path(other,o=(-2,-.8,-.8))
        assert_array_equal(p.ids,q.ids);assert_array_equal(p.length_cm,q.length_cm)


class SelectionAndTransferTests(unittest.TestCase):
    def test_partial_selection_complement(self):
        m=adaptive()
        a=select_volume(m,[-1]*3,[.17,1,1])
        b=select_volume(m,[.17,-1,-1],[1]*3)
        assert_allclose(a+b,m.volume_cm3,rtol=RTOL,atol=ATOL)
        assert_allclose(a.sum(),1.17*4,rtol=RTOL,atol=ATOL)

    def test_projected_window_and_finite_depth(self):
        m=adaptive()
        assert_allclose(projected_volume(m,2,[-.5,-.5],[.5,.5]).sum(),2)
        assert_allclose(projected_volume(m,2,[-.5,-.5],[.5,.5],depth_cm=(-.2,.3)).sum(),.5)
        assert_allclose(select_volume(m,[2,2,2],[3,3,3]).sum(),0)

    def test_conservative_native_to_uniform_and_adaptive(self):
        m=adaptive();u=cube(5)
        rho=np.arange(1,m.nleaf+1,dtype=float)
        r=overlap_receipt(m,u)
        assert_allclose(r.source_covered_cm3,m.volume_cm3,rtol=RTOL,atol=ATOL)
        assert_allclose(r.target_covered_cm3,u.volume_cm3,rtol=RTOL,atol=ATOL)
        res=r.remap_density(rho)
        assert_allclose(res["known_extensive"].sum(),np.dot(rho,m.volume_cm3),rtol=RTOL)
        back=overlap_receipt(u,m).remap_density(np.full(u.nleaf,3.))
        assert_allclose(back["known_extensive"].ravel(),3*m.volume_cm3,rtol=RTOL,atol=ATOL)

    def test_overlap_holes_and_missing_distinct(self):
        s=LeafMesh([0]*3,[3,1,1],[3,1,1],[0,0],[[0,0,0],[2,0,0]],allow_holes=True)
        t=LeafMesh.uniform([0]*3,[3,1,1],[1]*3)
        result=overlap_receipt(s,t).remap_density([2,np.nan],supported=np.array([True,False]))
        assert_allclose(result["known_extensive"],[[2]])
        assert_allclose(result["unknown_volume_cm3"],[[1]])
        assert_allclose(result["uncovered_volume_cm3"],[1])

    def test_homogeneous_absorption(self):
        m=cube();p=path(m)
        a=CellField(m,np.full(m.nleaf,.7))
        r=formal_transfer(p,a,2.)
        assert_allclose(r.outgoing,[2*np.exp(-1.4)],rtol=RTOL)
        assert_allclose(r.absorbed_incident.sum(),2-r.outgoing[0],rtol=RTOL)
        assert_allclose(r.closure_error,0,atol=ATOL)

    def test_stratified_ordered_emission(self):
        m=cube()
        k=np.where(m.centers_cm[:,0]<0,.3,1.)
        j=np.where(m.centers_cm[:,0]<0,2.,.5)
        r=formal_transfer(path(m),CellField(m,k),[1],emission=CellField(m,j))
        slab=lambda i,a,b:i*np.exp(-a)+b/a*(-np.expm1(-a))
        assert_allclose(r.outgoing,[slab(slab(1,.3,2),1,.5)],rtol=RTOL)
        reversed_r=formal_transfer(path(m,o=(2,0,0),d=(-1,0,0)),CellField(m,k),[1],emission=CellField(m,j))
        assert_allclose(reversed_r.outgoing,[slab(slab(1,1,.5),.3,2)],rtol=RTOL)
        self.assertGreater(abs(r.outgoing[0]-reversed_r.outgoing[0]),.1)

    def test_zero_and_thin_limit(self):
        m=cube();p=path(m)
        k=CellField(m,np.tile([0.,1e-12],(m.nleaf,1)))
        j=CellField(m,np.full((m.nleaf,2),2.))
        r=formal_transfer(p,k,[1,1],emission=j)
        assert_allclose(r.outgoing,[5.,5.],rtol=RTOL)
        self.assertEqual(r.absorbed_incident[:,0].sum(),0.)
        self.assertGreater(r.absorbed_local_emission[:,1].sum(),0.)

    def test_thick_absorption(self):
        m=cube();r=formal_transfer(path(m),CellField(m,np.full(m.nleaf,1e4)),[1.])
        assert_allclose(r.outgoing,0)
        assert_allclose(r.absorbed_incident.sum(),1.)

    def test_refinement_invariance_oblique(self):
        results=[]
        for m in (cube(1),cube(4),adaptive()):
            p=path(m,o=(-2,-.7,-.31),d=(1,.17,.12),stop=5)
            r=formal_transfer(p,CellField(m,np.full(m.nleaf,.8)),[3.],
                              emission=CellField(m,np.full(m.nleaf,.2)))
            n=integrate_column(p,CellField(m,np.full(m.nleaf,4.)))
            results.append([p.material_length_cm,n.total[0],r.optical_depth.total[0],r.outgoing[0]])
        assert_allclose(results,np.tile(results[0],(3,1)),rtol=RTOL,atol=ATOL)

    def test_missing_opacity_not_zero(self):
        m=cube(2);p=path(m);a=np.ones((m.nleaf,2));ok=np.ones_like(a,bool);ok[p.rows[0],1]=False
        a[p.rows[0],1]=np.nan
        op=CellField(m,a,ok);res=formal_transfer(p,op,[1,1])
        assert_allclose(res.optical_depth.known_total,[2,1])
        assert_allclose(res.optical_depth.missing_length_cm,[0,1])
        assert_array_equal(res.complete,[True,False])
        self.assertTrue(np.isnan(res.outgoing[1]))
        self.assertTrue(np.isnan(res.optical_depth.total[1]))

    def test_missing_emission_not_zero(self):
        m=cube();p=path(m);mask=np.ones(m.nleaf,bool);mask[p.rows[-1]]=False
        r=formal_transfer(p,CellField(m,np.zeros(m.nleaf)),[1],emission=CellField(m,np.ones(m.nleaf),mask))
        self.assertTrue(np.isnan(r.outgoing[0]));self.assertFalse(r.complete[0])
        assert_allclose(r.missing_emission_length_cm,[1])

    def test_vacuum_transparent(self):
        m=cube();p=path(m,o=(-2,2,0))
        r=formal_transfer(p,CellField(m,np.ones(m.nleaf)),[3.])
        assert_allclose(r.outgoing,[3]);assert_allclose(r.optical_depth.total,[0])

    def test_field_copy_and_invalid(self):
        m=cube();a=np.ones(m.nleaf);f=CellField(m,a);a[:]=0
        assert_allclose(f.values,1)
        with self.assertRaises(ValueError):CellField(m,a-1)
        with self.assertRaises(ValueError):CellField(m,np.full(m.nleaf,np.nan))
        with self.assertRaises(ValueError):CellField(m,np.ones(m.nleaf),np.ones(m.nleaf,int))
        with self.assertRaises(ValueError):integrate_column(path(m),CellField(cube(),np.ones(m.nleaf)))
        with self.assertRaises(ValueError):formal_transfer(path(m),f,[-1])
        with self.assertRaises(ValueError):overlap_receipt(m,cube(),index=LeafIndex(cube()))

    def test_cgs_geometry(self):
        pc=3.0856775814913673e18
        m=LeafMesh.uniform([-50*pc]*3,[50*pc]*3,[4]*3)
        p=path(m,o=(-60*pc,0,0),stop=120*pc)
        c=integrate_column(p,CellField(m,np.full(m.nleaf,3e-4)))
        assert_allclose(c.total,[100*pc*3e-4],rtol=RTOL)
        r=formal_transfer(p,CellField(m,np.full(m.nleaf,1e-21)),[1])
        assert_allclose(r.outgoing,[np.exp(-100*pc*1e-21)],rtol=RTOL)


if __name__=="__main__":
    unittest.main()

"""Manufactured M12.12.5 only. No earlier physical campaign or atomic data."""
import unittest
import numpy as np
from chianti_tools.rt import LeafMesh,CellField,ObserverSources,AxialDiffuseOperator,bounded_diffuse_source

def mesh(shape=(1,1,1)):
    return LeafMesh.uniform([0,0,0],shape,shape)

def run(m,q,a,s,**kw):
    q=np.asarray(q,float).reshape(m.nleaf,-1)
    src=ObserverSources(m,tuple("g"+str(i) for i in range(q.shape[1])),q,np.ones(q.shape,bool),"manufactured")
    return bounded_diffuse_source(AxialDiffuseOperator(m),src,CellField(m,np.broadcast_to(a,q.shape)),
                                CellField(m,np.broadcast_to(s,q.shape)),**kw)

def close(x,y,rtol=2e-12,atol=0):
    np.testing.assert_allclose(x,y,rtol=rtol,atol=atol)

class DiffuseTest(unittest.TestCase):
    def test_transparent_emission_and_boundary_once(self):
        m=mesh();b=np.arange(12).reshape(6,2)/10
        r=run(m,[[2,3]],0,0,boundary_intensity=b)
        close(r["escaped_power"],np.array([2,3])[None]/6+b*4*np.pi/6)
        close(r["boundary_power"],b.sum(0)*4*np.pi/6)
        close(r["absorbed_cell_power"],0);close(r["pending_cell_power"],0)
        self.assertEqual(r["orders"],1)
        self.assertEqual(r["status"],"BOUNDED_TOLERANCE")

    def test_analytic_absorbing_cube_thin_and_thick(self):
        m=mesh();a=np.array([1e-8,1.,1000.]);p=np.array([2.,3.,4.]);b=np.tile([.02,.03,.04],(6,1))
        r=run(m,p,a,0,boundary_intensity=b)
        phi=-np.expm1(-a)/a
        esc=p*phi+b.sum(0)*4*np.pi/6*np.exp(-a)
        close(r["escaped_power"].sum(0),esc)
        close(r["absorbed_cell_power"].sum(0),p+b.sum(0)*4*np.pi/6-esc,atol=1e-14)
        close(r["scattering_event_cell_power"],0)
        self.assertEqual(r["orders"],1)

    def test_single_cell_elastic_geometric_series(self):
        m=mesh();t=3.;phi=-np.expm1(-t)/t;d=1-phi;N=7
        r=run(m,[1.],0,t,max_orders=N,tolerance=1e-12)
        close(r["primary_escaped_power"].sum(),phi)
        close(r["pending_cell_power"].sum(),d**N)
        close(r["escaped_power"].sum(),1-d**N)
        close(r["scattering_event_cell_power"].sum(),d*(1-d**N)/(1-d))
        close(r["absorbed_cell_power"],0)
        self.assertEqual(r["status"],"BOUNDED_TRUNCATION")
        self.assertFalse(r["converged"][0])

    def test_mixed_single_cell_infinite_reference(self):
        m=mesh();a=.4;s=1.6;t=a+s;phi=-np.expm1(-t)/t;d=(1-phi)*s/t
        r=run(m,[4.],a,s,tolerance=1e-12,max_orders=256)
        close(r["escaped_power"].sum(),4*phi/(1-d),rtol=2e-12)
        close(r["absorbed_cell_power"].sum(),4*(1-phi)*a/t/(1-d),rtol=2e-12)
        self.assertEqual(r["status"],"BOUNDED_TOLERANCE")
        self.assertLessEqual(r["pending_fraction"][0],1e-12)

    def test_two_cell_independent_dense_reference(self):
        m=mesh((2,1,1));a=np.array([.3,.1]);s=np.array([.6,1.7]);t=a+s
        phi=-np.expm1(-t)/t;loss=-np.expm1(-t)
        # Each cell has 6 unit chords. Only one direction reaches its neighbour.
        encounter=np.diag(1-phi)
        encounter[1,0]=phi[0]*loss[1]/6
        encounter[0,1]=phi[1]*loss[0]/6
        K=(s/t)[:,None]*encounter;A=(a/t)[:,None]*encounter
        p=np.array([2.,.5]);full=np.linalg.solve(np.eye(2)-K,p)
        r=run(m,p,a[:,None],s[:,None],tolerance=1e-13,max_orders=256)
        close(r["absorbed_cell_power"][:,0],A@full)
        close(r["scattering_event_cell_power"][:,0],K@full)
        close(r["escaped_power"].sum(),p.sum()-(A@full).sum())
        self.assertTrue(r["converged"][0])

    def test_boundary_reuse_and_group_independence(self):
        m=mesh();b=np.zeros((6,2));b[0]=[3,4]
        r=run(m,[[0,0]],[[0,.5]],[[1,0]],boundary_intensity=b,max_orders=12)
        h=r["history_power"]
        close(h[0,1],b[0]*4*np.pi/6)
        close(h[1:,1],0);close(h[1:,0],h[:-1,4])
        close(r["absorbed_cell_power"][:,0],0);close(r["pending_cell_power"][:,1],0)
        close(r["escaped_power"][:,1],[b[0,1]*4*np.pi/6*np.exp(-.5),0,0,0,0,0])
        close(r["source_power"]+r["boundary_power"],r["escaped_power"].sum(0)+
              r["absorbed_cell_power"].sum(0)+r["pending_cell_power"].sum(0))
        self.assertTrue(r["converged"][1])

    def test_adaptive_exact_footprint_and_refinement(self):
        # Two root cells; second is refined into 8 unit half-side children.
        ix=np.array([[0,0,0]]+[[i,j,k] for i in (2,3) for j in (0,1) for k in (0,1)])
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],np.array([0]+[1]*8),ix)
        op=AxialDiffuseOperator(m);close(op.volume_by_direction,np.broadcast_to(m.volume_cm3,(6,9)))
        r=run(m,np.ones(9),.7,0)
        c=run(mesh((2,1,1)),[1.,1.],.7,0)
        close(r["escaped_power"],c["escaped_power"])
        close(r["absorbed_cell_power"].sum(),c["absorbed_cell_power"].sum())
        # Heterogeneous adaptive scattering budget and conservation.
        z=run(m,np.arange(1,10),.2,np.linspace(.1,1.,9)[:,None],max_orders=8)
        close(z["source_power"],z["escaped_power"].sum(0)+z["absorbed_cell_power"].sum(0)+z["pending_cell_power"].sum(0))

    def test_vacuum_hole_and_zero_power(self):
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],np.array([0]),np.array([[0,0,0]]),allow_holes=True)
        b=np.zeros((6,1));b[2]=1
        r=run(m,[0.],0,0,boundary_intensity=b)
        close(r["escaped_power"][2],2*4*np.pi/6)
        z=run(m,[0.],0,1000)
        self.assertTrue(z["converged"][0]);close(z["pending_fraction"],0)

    def test_unknown_group_fail_closed_and_inputs_unchanged(self):
        m=mesh();q=np.array([[1.,2.,3.]])
        src=ObserverSources(m,("a","b","c"),q,np.array([[True,False,True]]),"manufactured")
        a=CellField(m,[[0,0,0]],[[True,True,False]]);s=CellField(m,[[1,1,1]])
        r=bounded_diffuse_source(AxialDiffuseOperator(m),src,a,s,max_orders=2)
        np.testing.assert_array_equal(r["complete"],[True,False,False])
        for k in ("source_power","escaped_power","pending_cell_power","history_power","closure_power"):
            self.assertTrue(np.isnan(r[k][...,1:]).all(),k)
        self.assertEqual(r["status"],"INCOMPLETE_SUPPORT")
        close(src.known,q)
        self.assertFalse(src.known.flags.writeable)
        z=bounded_diffuse_source(AxialDiffuseOperator(m),src,CellField(m,[[0,0,0]],[[False,False,False]]),s)
        self.assertEqual(z["orders"],0);self.assertTrue(np.isnan(z["escaped_power"]).all())

    def test_limits_and_validation(self):
        m=mesh()
        for kw in (dict(max_rays=5),dict(max_segments=5),dict(max_bytes=1),dict(max_rays=True)):
            with self.assertRaises(ValueError):AxialDiffuseOperator(m,**kw)
        for kw in (dict(max_orders=0),dict(max_orders=10**9),dict(tolerance=0),dict(boundary_intensity=np.ones((5,1)))):
            with self.assertRaises(ValueError):run(m,[1.],1,1,**kw)
        src=ObserverSources(m,("g",),[[1]],[[True]],"fixture")
        with self.assertRaises(ValueError):bounded_diffuse_source(AxialDiffuseOperator(m),src,CellField(mesh(),[1]),CellField(m,[1]))

if __name__=="__main__":unittest.main()

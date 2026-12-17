"""K.1 nonphysical analytic fixture; no actual full BlackHoleWeather arrays."""
import tempfile
import unittest
from pathlib import Path
import json
import numpy as np
from chianti_tools.rt.bhw_pie_maps import geometry,project,slices,plot_panels
from chianti_tools.rt.bhw_prepare import require
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/rt"))
from qualify_m12_8k1 import save_product
import qualify_m12_8k1 as driver
from unittest.mock import patch
import hashlib

class Maps(unittest.TestCase):
    def setUp(self):
        self.n=3;self.ids=np.arange(27);self.ijk=np.array(list(np.ndindex(3,3,3)))
        self.w=np.array([2.,3.,5.])*1e21
        self.centers=np.array([-3.,7.,11.])*1e21+(self.ijk+.5)*self.w
        self.edges=geometry(self.ids,self.centers,self.w,3)
        self.v=np.full(27,np.prod(self.w)*.25)
        self.p=1+100*self.ijk[:,0]+10*self.ijk[:,1]+self.ijk[:,2]
        self.p=self.p.astype(float)*1e-20
        self.s=np.ones(27,np.uint8)
    def test_orientation_and_conservation(self):
        m,t=project(self.p,self.s,self.v,self.edges,1)
        cube=(self.p*self.v).reshape(3,3,3)
        for a,c in enumerate("xyz"):
            q=m[c];self.assertTrue(np.allclose(q["pixel_known_power"],cube.sum(axis=a).T))
            self.assertTrue(np.array_equal(q["slice_value"],np.take(self.p.reshape(3,3,3),1,axis=a).T))
            self.assertAlmostEqual(q["known_geometric_fraction"].mean(),.25)
            self.assertAlmostEqual(np.nansum(q["intrinsic_intensity"])*q["pixel_area_cm2"]*4*np.pi/t,1)
            self.assertTrue(np.all(q["status_counts"][1]==3))
    def test_unknown_and_zero(self):
        self.s[:3]=[0,2,3];self.p[:3]=np.nan
        self.s[3]=4;self.p[4]=0
        m,t=project(self.p,self.s,self.v,self.edges,0)
        self.assertTrue(np.isnan(m["z"]["pixel_known_power"][0,0]))
        self.assertEqual(m["z"]["status_counts"][2,0,0],1)
        self.assertTrue(m["z"]["incomplete"][0,0])
        self.assertAlmostEqual(t/np.nansum(self.p*self.v),1)
        self.assertEqual(m["z"]["slice_status"][1,0],4)
        self.s[:]=2;self.p[:]=np.nan
        m,t=project(self.p,self.s,self.v,self.edges,1)
        self.assertEqual(t,0);self.assertTrue(np.isnan(m["x"]["intrinsic_intensity"]).all())
    def test_invalid_geometry_or_value(self):
        with self.assertRaises(Exception):geometry(self.ids,self.centers[::-1],self.w,3)
        self.p[0]=np.nan
        with self.assertRaises(Exception):project(self.p,self.s,self.v,self.edges,1)
        self.p[0]=1.;self.s[0]=2
        with self.assertRaises(Exception):project(self.p,self.s,self.v,self.edges,1)
    def test_slices(self):
        self.s[0]=0;self.p[0]=np.nan
        m=slices(self.p,self.s,self.edges,0)
        self.assertEqual(m["x"]["slice_status"][0,0],0)
        self.assertTrue(np.isnan(m["x"]["slice_value"][0,0]))
    def test_plot_and_serialization(self):
        self.s[:3]=2;self.p[:3]=np.nan
        m,_=project(self.p,self.s,self.v,self.edges,0)
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)/"channel"
            save_product(out,m,{"units":{},"test":True})
            plot_panels(m,"Analytic fixture","erg cm-3 s-1",out,formats=("png","pdf","eps"),dpi=80)
            for e in (".npz",".png",".pdf",".eps"):self.assertGreater(out.with_suffix(e).stat().st_size,0)
            with np.load(out.with_suffix(".npz"),allow_pickle=False) as z:
                self.assertTrue(np.array_equal(z["x_pixel_known_power"],m["x"]["pixel_known_power"],equal_nan=True))
                self.assertEqual(json.loads(str(z["metadata_json"]))["test"],True)
    def test_reader_receipt_binding(self):
        # Tiny complete synthetic grid; a mutation must fail before plotting.
        h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
        write=lambda path,obj:path.write_text(json.dumps(obj))
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);pp=root/"p";ep=root/"e";pp.mkdir();ep.mkdir()
            ids=np.arange(8);ijk=np.array(list(np.ndindex(2,2,2)))
            width=np.array([2.,3.,4.]);vol=np.full(8,12.)
            t=np.full(8,1e6);nh=np.full(8,10.)
            grid=root/"grid.npz"
            np.savez(grid,n=2,ids=ids,center_cm=(ijk+.5)*width,width_cm=width,
                     eligible_moments=vol[:,None],temperature_K=t,nH_cm3=nh)
            pi={"atomic_numbers":[1,8]};ei={"lines":[{"label":"OVIII","ion":"o_8","charge":7}],
                "bands":[["UV",3.1,13.6]]}
            write(pp/"run.json",pi);write(ep/"run.json",ei)
            ir=[];jr=[]
            for k in range(2):
                sl=slice(4*k,4*k+4);p=pp/f"chunk-{k:06d}.npz";e=ep/p.name
                flags=np.array([0,0,1,0],dtype=np.uint8);mask=flags==0
                st=np.column_stack((t[sl][mask],nh[sl][mask],np.ones(3)))
                f=np.zeros((3,11));f[:,1]=1;f[:,9]=1
                common=dict(ids=ids[sl],solve_flags=flags,eligible_volume_cm3=vol[sl])
                np.savez(p,**common,solved_ids=ids[sl][mask],states=st,electron_density=np.full(3,10.),fractions=f)
                pr=dict(identity=pi,chunk=k,sha256=h(p),rows=4,solved=3)
                write(p.with_suffix(".json"),pr)
                ir.append(dict(chunk=k,sha256=h(p),receipt_sha256=h(p.with_suffix(".json")),rows=4,solved=3))
                val=np.array([[1.],[2.],[np.nan],[4.]]);status=np.array([[1],[1],[0],[1]],np.uint8)
                np.savez(e,**common,line_emissivity=val,line_status=status,free_free_band_emissivity=val,free_free_status=status)
                write(e.with_suffix(".json"),dict(identity=ei,chunk=k,sha256=h(e),input_sha256=h(p)))
                jr.append(dict(chunk=k,sha256=h(e),receipt_sha256=h(e.with_suffix(".json")),rows=4,solved=3,input_sha256=h(p)))
            r=dict(grid_sha256=h(grid),solved=6)
            a=dict(run_sha256=h(ep/"run.json"),identity=ei,chunk_receipts=jr)
            i=dict(run_sha256=h(pp/"run.json"),identity=pi,chunk_receipts=ir)
            with patch.multiple(driver,N=2,COUNT=2,BATCH=4):
                result=driver.assemble(grid,pp,ep,r,a,i)
                self.assertEqual(result[3]["o_8"][0],1)
                self.assertTrue(np.isnan(result[3]["ne"][2]))
                self.assertEqual(np.nansum(result[4]),14.)
                with (ep/"chunk-000000.npz").open("ab") as f:f.write(b"x")
                with self.assertRaises(Exception):driver.assemble(grid,pp,ep,r,a,i)

    def test_fits_if_installed(self):
        try:from astropy.io import fits
        except ImportError:self.skipTest("astropy not installed")
        m,_=project(self.p,self.s,self.v,self.edges,1)
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)/"channel"
            save_product(out,m,{"units":{"pixel_known_power":"erg/s"}},True)
            with fits.open(out.with_suffix(".fits"),checksum=True) as h:
                q=h["Z_PIXEL_KNOWN_POWER"]
                self.assertTrue(np.array_equal(q.data,m["z"]["pixel_known_power"]))
                self.assertEqual(q.header["CNAME1"],"x")
                self.assertEqual(q.header["CNAME2"],"y")

if __name__=="__main__":unittest.main()

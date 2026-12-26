"""Exercise the real BHW benchmark loader with synthetic frozen receipts.

The frozen scientific inputs are not redistributed with the source tree.
Only verify_inputs is substituted for the synthetic catalog; all other
hash, state, threshold, and transport checks are real.
"""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
LIB=Path(os.environ.get('CHIANTI_M12107_LIBRARY',ROOT/'src/chianti_tools/cpp/libctrt.so'))

class BHWBenchmarkHybrid(unittest.TestCase):
    def test_bhw_workload_under_hybrid_threads(self):
        # Explicitly disallow the legacy executable import, even if a test
        # has already imported it with OMP_NUM_THREADS=1.
        threads=max(2,int(os.environ.get('OMP_NUM_THREADS','1')))
        with patch.dict(os.environ,{'OMP_NUM_THREADS':str(threads)}), patch.dict(sys.modules,{'run':None}):
            spec=importlib.util.spec_from_file_location('m12107_benchmark',ROOT/'qualification/amr/benchmark_m12_10_7.py')
            b=importlib.util.module_from_spec(spec)
            # The benchmark adds the BHW example directory to sys.path.
            with patch.object(sys,'path',list(sys.path)):
                spec.loader.exec_module(b)
            with tempfile.TemporaryDirectory() as td:
                root=Path(td);inputs=root/'inputs';em=root/'em';bf=root/'bf'
                for p in (inputs,em,bf/'final',root/'examples/sed',root/'frozen-references/v0.6.10-M12.10.4/m12_10_4-ten-element'):
                    p.mkdir(parents=True)
                write=lambda p,x:p.write_text(json.dumps(x))
                atomic=ROOT/'atomic'
                grid=b.PreparedBoundFreeBranches(atomic,b.WARM_LAYOUT,b.EnergyGrid.logarithmic(13.6,13600,64),library=LIB,allow_missing_auger_single=True).grid
                source=[.125,0.,0.]
                write(inputs/'prepared.json',{'geometry':{'domain_left_cm':[-b.PC]*3,'domain_right_cm':[b.PC]*3},'composition':{'mass_per_hydrogen_g':2.34e-24},'metadata':{'assumptions':{'gamma':5/3}}})
                write(inputs/'illumination.json',{'source':{'position_pc':source,'inner_radius_pc':.01}})
                ab=np.array([1,.1,3e-4,1e-4,5e-4,1e-4,3e-5,3e-5,1e-5,3e-5])
                write(inputs/'rate_report.json',{'layout':{'abundance_per_H':ab.tolist()}})
                side=np.full(8,2);ids=np.arange(8);q=np.zeros((8,3,6));q[:,1,0]=1
                np.savez(em/'geometry.npz',side=side,ids=ids,phase_moments=q,nuclear_excluded=np.zeros(8,bool))
                write(em/'REPORT.json',{'fixture':True})
                f=np.zeros((8,b.WARM_LAYOUT.nstages));f[:,b.WARM_LAYOUT.offsets[:-1]]=1
                np.savez(bf/'final/state.npz',side=side,ids=ids,temperature_K=np.full(8,1e5),hydrogen_density_cm3=np.ones(8),fractions=f)
                np.savez(bf/'diagnostics.npz',energy_edges_eV=grid.edges_eV)
                sed=root/'examples/sed/pg1211_spectrum.dat';shutil.copyfile(ROOT/'examples/sed/pg1211_spectrum.dat',sed)
                receipt={p.name:b.sha(p) for p in inputs.iterdir()}
                write(bf/'REPORT.json',{'identity':{'emission_geometry_sha256':b.sha(em/'geometry.npz'),'emission_report_sha256':b.sha(em/'REPORT.json'),'input_manifest':receipt,'sed_sha256':b.sha(sed)},'state_sha256':b.sha(bf/'final/state.npz'),'diagnostics_sha256':b.sha(bf/'diagnostics.npz')})
                shutil.copyfile(bf/'REPORT.json',root/'frozen-references/v0.6.10-M12.10.4/m12_10_4-ten-element/REPORT.json')
                a=SimpleNamespace(bound_free_run=bf,emission_reference=em,inputs=inputs,atomic_root=atomic,library=LIB)
                with patch.object(b,'ROOT',root),patch.object(b,'verify_inputs',return_value=receipt):
                    loc,lo,hi,o,pts,d,sigma,src=b.bhw(a,8)
                np.testing.assert_array_equal(o,np.array(source)*b.PC)
                expected=b.Domain(lo,hi,o,.01*b.PC,2.34e-24,5/3).center(np.random.default_rng(12107).permutation(ids),2)
                np.testing.assert_array_equal(pts,expected)
                self.assertEqual(os.environ['OMP_NUM_THREADS'],str(threads))
                self.assertEqual(b.actual_threads(threads,LIB),threads)
                c=b.build_ray_cache(loc,lo,hi,o,pts,len(d),library=LIB,threads=threads)
                native=list(b.iter_transport(c,d,b.SparseOpacity.from_dense(sigma),library=LIB,threads=threads))
                ref,_=b.ray_columns(loc,lo,hi,o,pts,d)
                np.testing.assert_allclose(native[0][1],ref,rtol=2e-10,atol=0)
                np.testing.assert_allclose(native[0][2],ref@sigma,rtol=2e-10,atol=0)

if __name__=='__main__':unittest.main()

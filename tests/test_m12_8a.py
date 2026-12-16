"""Focused protocol tests: constructed inputs and reader fixtures, not physics validation."""
import hashlib
import json
import math
from pathlib import Path
import tempfile
import unittest
import numpy as np
from chianti_tools.rt.reference_models import (
    BAND_EV, TEN, SYMBOLS, ReferenceCase, Zone, abundance_vector, cloudy_abundances,
    xstar_abundances, moments, normalize, from_point_source, spectral_match,
    planned_cases, match_case, verify_provenance, read_cloudy, xstar_zone,
    read_incident_flux, verified_inputs, read_verified_reference, zone_diagnostics,
    compare_zones,
)
from chianti_tools.rt.sed import SED,C_CM_S,EV_ERG,RYD_EV


def cloudy_fixture(root):
    root=Path(root)
    o=root/"overview"; h=root/"hydrogen"; he=root/"helium"
    o.write_text("#depth\tHden\tEden\tTe\tHeat\tCool\n1\t100\t90\t10000\t1e-22\t2e-22\n")
    h.write_text("#depth\tH0\tH+\n1\t.2\t.8\n")
    he.write_text("#depth\tHe0\tHe+\tHe++\n1\t2\t6\t2\n")
    layout=dict(header=["#depth","Hden","Eden","Te","Heat","Cool"],
                columns=dict(depth_cm="#depth",n_H="Hden",n_e="Eden",temperature_K="Te",heating="Heat",cooling="Cool"))
    maps={"H":dict(header=["#depth","H0","H+"],depth_cm="#depth",charge_columns=["H0","H+"],quantity="fraction"),
          "He":dict(header=["#depth","He0","He+","He++"],depth_cm="#depth",charge_columns=["He0","He+","He++"],quantity="density_cm3")}
    return o,{"H":h,"He":he},layout,maps


def bundle(root,case):
    root=Path(root)
    o,ions,layout,maps=cloudy_fixture(root)
    def make(role,text):
        f=root/role;f.write_text(text);return f
    files={"executable":make("executable","fixture placeholder"),"input":make("input","fixture deck"),
           "log":make("log","manufactured converged record"),"output":o,
           "ions_H":ions["H"],"ions_He":ions["He"]}
    atom=make("atom","synthetic atomic file")
    files["atomic_inventory"]=make("atomic_inventory",json.dumps({atom.name:hashlib.sha256(atom.read_bytes()).hexdigest()}))
    flux=root/"incident_spectrum"
    np.savetxt(flux,np.column_stack([case.spectrum.energy_eV,case.spectrum.luminosity_erg_s_eV]),
               delimiter="\t",header="energy_eV\tF_E_erg_cm2_s_eV",comments="",fmt="%.17g")
    files["incident_spectrum"]=flux
    a=case.descriptor();a.update(max_absorption_optical_depth=1e-4,
        reader=dict(row=0,rows=1,ion_roles={"H":"ions_H","He":"ions_He"},overview_layout=layout,ion_layouts=maps))
    files["input_audit"]=make("input_audit",json.dumps(a))
    r=dict(provider="cloudy",case_sha256=case.identity,status="converged",version="fixture",
           atomic_version="fixture",command="not a provider run",physics_audit="manufactured only",
           zone_audit="manufactured only",artifacts={k:dict(path=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for k,f in files.items()})
    return r


class TestReferenceProtocol(unittest.TestCase):
    def setUp(self):
        self.lo,self.hi=BAND_EV
        self.shape=SED([self.lo,self.hi],[1.,1.])
        self.a={"H":1.,"He":.1}
        self.case=ReferenceCase("fixture",100,self.a,normalize(self.shape,100,convention="U_common",value=.01),"fixed_T",1e4,1e10)
    def test_analytic_flat_energy_flux(self):
        m=moments(self.shape,100)
        self.assertAlmostEqual(m["F_ion_erg_cm2_s"]/(self.hi-self.lo),1,places=13)
        self.assertAlmostEqual(m["phi_common_cm2_s"]/(math.log(1000)/EV_ERG),1,places=13)
        self.assertAlmostEqual(m["xi_erg_cm_s"]/(4*math.pi*C_CM_S*m["U_common"]*m["mean_energy_erg"]),1,places=13)
    def test_analytic_powerlaw(self):
        s=SED([self.lo,self.hi],[1.,.001])
        m=moments(s,100)
        self.assertAlmostEqual(m["F_ion_erg_cm2_s"]/(self.lo*math.log(1000)),1,places=12)
        self.assertAlmostEqual(m["phi_common_cm2_s"]/(.999/EV_ERG),1,places=12)
    def test_three_normalizations_and_tail(self):
        s=SED([self.lo,1e5],[1.,1.])
        for k,v in (("U_common",.1),("U_H",.1),("xi_erg_cm_s",5.)):
            m=moments(normalize(s,100,convention=k,value=v),100)
            self.assertAlmostEqual(m[k]/v,1,places=12)
            self.assertGreater(m["U_H"],m["U_common"])
    def test_geometric_dilution(self):
        f=from_point_source(self.shape,1e18)
        self.assertAlmostEqual(f.bolometric_luminosity()*4*math.pi*1e36/self.shape.bolometric_luminosity(),1,places=12)
    def test_abundances(self):
        a=abundance_vector(TEN);self.assertEqual(len(a),30);self.assertEqual(a["Zn"],0)
        self.assertAlmostEqual(10**cloudy_abundances(a)["O"],a["O"])
        self.assertIsNone(cloudy_abundances(a)["Zn"])
        b={s:1. for s in SYMBOLS};b["O"]=.001
        self.assertAlmostEqual(xstar_abundances(a,b)["O"]*b["O"],a["O"])
        with self.assertRaises(ValueError):xstar_abundances(a,{"H":1})
    def test_invalid_inputs(self):
        for a in ({"H":.5},{"H":1,"X":1},{"H":1,"O":-1},{"H":1,"O":np.nan}):
            with self.assertRaises(ValueError):abundance_vector(a)
        with self.assertRaises(ValueError): normalize(self.shape,0,convention="U_common",value=1)
        with self.assertRaises(ValueError):normalize(self.shape,100,convention="logxi",value=1)
        with self.assertRaises(ValueError):ReferenceCase("a",1,self.a,self.shape,"thermal_equilibrium",1e4,1)
    def test_spectral_shape(self):
        a=self.shape
        b=SED([self.lo,100.,self.hi],[1.,1.,1.])
        self.assertLess(spectral_match(a,b),1e-12)
        with self.assertRaises(ValueError):spectral_match(a,SED([self.lo,100.,self.hi],[1.,2.,1.]))
        with self.assertRaises(ValueError):spectral_match(a,SED([self.lo,2*self.hi],[1.,1.]))
        with self.assertRaises(ValueError):spectral_match(a,a.normalized("scale",1.01))
    def test_match_case_reject(self):
        c=self.case;kw=dict(mode=c.mode,temperature_K=c.temperature_K,column_cm2=c.column_cm2)
        self.assertLess(match_case(c,c.spectrum,c.n_H,self.a,**kw)["max_sampled_spectral_relative_error"],1e-12)
        for n,a,k in ((101.,self.a,kw),(100,{"H":1},kw),(100,self.a,dict(kw,temperature_K=2e4)),(100,self.a,dict(kw,column_cm2=2e10))):
            with self.assertRaises(ValueError):match_case(c,c.spectrum,n,a,**k)
    def test_planned_cases(self):
        cases=planned_cases();self.assertEqual(len(cases),6)
        self.assertEqual(len({c.identity for c in cases}),6)
        self.assertEqual(len({c.name for c in cases}),6)
        self.assertEqual(sum(c.mode=="thermal_equilibrium" for c in cases),1)
    def test_case_roundtrip(self):
        for c in planned_cases():
            d=json.loads(json.dumps(c.descriptor()))
            self.assertEqual(ReferenceCase.from_descriptor(d).identity,c.identity)
            d["U_common"]*=2
            with self.assertRaises(ValueError):ReferenceCase.from_descriptor(d)
    def test_cloudy_reader(self):
        with tempfile.TemporaryDirectory() as d:
            o,i,l,m=cloudy_fixture(d)
            z=read_cloudy(o,i,overview_layout=l,ion_layouts=m,abundance=self.a,row=0,rows=1)
            np.testing.assert_allclose(z.fractions["He"],[.2,.6,.2]);self.assertEqual(z.n_e,90.)
    def test_cloudy_zone_mismatch(self):
        with tempfile.TemporaryDirectory() as d:
            o,i,l,m=cloudy_fixture(d)
            i["He"].write_text(i["He"].read_text().replace("1\t2","2\t2"))
            with self.assertRaisesRegex(ValueError,"zone alignment"):
                read_cloudy(o,i,overview_layout=l,ion_layouts=m,abundance=self.a,row=0,rows=1)
    def test_cloudy_missing_stage_and_rows(self):
        with tempfile.TemporaryDirectory() as d:
            o,i,l,m=cloudy_fixture(d)
            with self.assertRaises(ValueError):read_cloudy(o,i,overview_layout=l,ion_layouts=m,abundance=self.a,row=0,rows=2)
            m["He"]["charge_columns"].pop()
            with self.assertRaises(ValueError):read_cloudy(o,i,overview_layout=l,ion_layouts=m,abundance=self.a,row=0,rows=1)
    def test_cloudy_split_power(self):
        with tempfile.TemporaryDirectory() as d:
            o,i,l,m=cloudy_fixture(d)
            paths={}
            for k,val in (("heating",1e-22),("cooling",2e-22)):
                p=Path(d)/k;p.write_text(f"#depth\ttotal\n1\t{val}\n")
                paths[k]=(p,dict(header=["#depth","total"],depth_cm="#depth",value="total"))
                l["header"].remove(l["columns"].pop(k))
            o.write_text("#depth\tHden\tEden\tTe\n1\t100\t90\t10000\n")
            z=read_cloudy(o,i,overview_layout=l,ion_layouts=m,abundance=self.a,row=0,rows=1,power_tables=paths)
            self.assertEqual(z.cooling,2e-22)
    def test_xstar_rows(self):
        x=dict(n_p=100.,x_e=.9,temperature=1.,h_i=.2,he_i=.2,he_ii=.6)
        z=xstar_zone(x,{"total":1e-22},{"total":2e-22},abundance=self.a,density_convention="n_p=n_H;x_e=n_e/n_H")
        self.assertEqual(z.temperature_K,1e4);np.testing.assert_allclose(z.fractions["He"],[.2,.6,.2])
        self.assertEqual(z.n_e,90);self.assertIn("bare by closure",z.notes[0])
    def test_xstar_censor_and_bad_closure(self):
        x=dict(n_p=100.,x_e=.9,temperature=1.,h_i=.2,he_ii=.6)
        kwargs=dict(abundance=self.a,density_convention="n_p=n_H;x_e=n_e/n_H")
        z=xstar_zone(x,{"total":0},{"total":0},**kwargs)
        self.assertIn("1 missing bound",z.notes[1]);self.assertEqual(z.fractions["He"][0],0)
        with self.assertRaises(ValueError):xstar_zone(dict(x,he_i=.8),{"total":0},{"total":0},**kwargs)
        with self.assertRaises(ValueError):xstar_zone(x,{"total":0},{"total":0},abundance=self.a,density_convention="unknown")
    def test_provenance_and_verified_ingest(self):
        with tempfile.TemporaryDirectory() as d:
            r=bundle(d,self.case)
            p=verify_provenance(d,r,case=self.case,provider="cloudy")
            self.assertTrue(p["output"].is_file())
            z,diag=read_verified_reference(d,r,case=self.case,provider="cloudy")
            self.assertAlmostEqual(diag["zone"]["charge_residual_per_H"],0,places=12)
            self.assertEqual(z.temperature_K,1e4)
    def test_provenance_reject_corruption(self):
        with tempfile.TemporaryDirectory() as d:
            r=bundle(d,self.case);Path(d,"atom").write_text("different")
            with self.assertRaises(ValueError):verify_provenance(d,r,case=self.case,provider="cloudy")
    def test_provenance_reject_path_and_case(self):
        with tempfile.TemporaryDirectory() as d:
            r=bundle(d,self.case)
            with self.assertRaises(ValueError):verify_provenance(d,dict(r,case_sha256="0"*64),case=self.case,provider="cloudy")
            r["artifacts"]["output"]["path"]="../escape"
            with self.assertRaises(ValueError):verify_provenance(d,r,case=self.case,provider="cloudy")
    def test_input_audit_reject_thick(self):
        with tempfile.TemporaryDirectory() as d:
            r=bundle(d,self.case);p=Path(d,"input_audit")
            a=json.loads(p.read_text());a["max_absorption_optical_depth"]=.1;p.write_text(json.dumps(a))
            r["artifacts"]["input_audit"]["sha256"]=hashlib.sha256(p.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError,"optically thin"):verified_inputs(d,r,case=self.case,provider="cloudy")
    def test_metrics_and_zone(self):
        z=Zone(100,90,1e4,1e-22,2e-22,{"H":[.2,.8],"He":[.2,.6,.2]})
        b=Zone(100,95,1e4,2e-22,1e-22,{"H":[.1,.9],"He":[.2,.6,.2]})
        m=compare_zones(z,b);self.assertAlmostEqual(m["ions"]["H"]["total_variation"],.1)
        self.assertAlmostEqual(zone_diagnostics(self.case,z)["charge_residual_per_H"],0)
        self.assertEqual(zone_diagnostics(self.case,z)["thermal_residual"],-.5)
        with self.assertRaises(ValueError):Zone(100,90,1e4,0,0,{"H":[.2,.5]})
    def test_missing_units(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"sed";p.write_text("energy_keV\tF\n1\t1\n2\t1\n")
            with self.assertRaises(ValueError):read_incident_flux(p,interpolation="loglog")

if __name__=="__main__":
    unittest.main()

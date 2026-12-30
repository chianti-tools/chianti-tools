#!/usr/bin/env python3
"""Resume ONLY the C II physical gate from the original failed workstation run."""
import argparse
import hashlib
import json
import math
import re
import shutil
import time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
ORIGINAL="b4f7d5ce3f4799f5a7c9dbc0ac14873587acdac07056f82554faf06f53d6f0e9"
AUDIT="493ae05e65c867f9642889880fb406d379a249e2113079f004610a7aa305bbcf"
CASES=("thin_gaussian","saturated_gaussian","saturated_voigt","damping_wing","damping_wider","damping_widest")
RECEIPTS=("M12.13.1-CANDIDATE-SHA256SUMS.json","source-identity.json","build.log","focused.log","qualification.json","qualification.log")

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def require(c,msg):
    if not c:raise ValueError(msg)

def verify_source():
    p=ROOT/"M12.13.1-CORRECTED-SHA256SUMS.json"
    d=json.loads(p.read_text())
    require(all((ROOT/k).is_file() and sha(ROOT/k)==v for k,v in d.items()),"corrected source identity")
    require(sha(ROOT/"M12.13.1-CANDIDATE-SHA256SUMS.json")==ORIGINAL,"original embedded manifest")
    return dict(status="PASS_EXACT_CORRECTED_CANDIDATE",entries=len(d),sha256=sha(p))

def validate_prior(w,lib):
    require(w.is_dir() and all((w/k).is_file() for k in RECEIPTS),"original failed-run receipt incomplete")
    p=w/RECEIPTS[0]
    require(sha(p)==ORIGINAL,"original candidate manifest identity")
    r=json.loads((w/"source-identity.json").read_text())
    require(r["status"]=="PASS" and r["entries"]==1770 and r["candidate_sha256"]==ORIGINAL,"original source verification receipt")
    focused=(w/"focused.log").read_text()
    passed=re.findall(r"^(test_\w+) \(.*\) \.\.\. ok$",focused,re.M)
    require(len(passed)==len(set(passed))==9 and re.search(r"^Ran 9 tests? in ",focused,re.M) and re.search(r"^OK\s*$",focused,re.M),"original nine focused tests")
    require(not re.search(r"\b(?:skipped|FAIL|ERROR)\b",focused),"original focused suite not all PASS")
    q=json.loads((w/"qualification.json").read_text())
    require(q["status"]=="PASS_M12131_MANUFACTURED" and not q["previous_science_repeated"],"original manufactured gate")
    require(q["prior_manifest_sha256"]==sha(ROOT/"M12.12.6-FROZEN-SHA256SUMS.json"),"frozen predecessor identity")
    require(q["prior_acceptance_sha256"]==sha(ROOT/"frozen-references/v0.6.12-M12.12.6/ACCEPTANCE.json"),"frozen acceptance identity")
    require(q["library_sha256"]==sha(lib),"reuse exact original workstation native library; do not rebuild")
    require(q["physical"]["status"]=="FAIL_PHYSICAL_GATE" and q["physical"]["error"]=="ValueError: partial CHIANTI level network not supported","original failed gate identity")
    require(set(q["cases"])==set(CASES),"original six case identities")
    for k in CASES:
        c=q["cases"][k]
        require([r["samples_per_width"] for r in c["refinements"]]==[8,16,32,64],"original refinement controls")
        fine=c["refinements"][-1]
        require(all(math.isfinite(v) and 0<=v<1e-3 for v in (fine["relative_reference_eV"],fine["relative_reference_A"],c["final_grid_relative_change"])),"prior numerical tolerance")
        require(math.isfinite(c["fine_ew_eV"]) and c["fine_ew_eV"]>0 and math.isfinite(c["native_relative_ew"]) and 0<=c["native_relative_ew"]<=2e-12,"prior native/positive EW receipt")
    require(abs(q["cases"]["thin_gaussian"]["thin_ratio"]-1)<4e-5 and q["cases"]["saturated_gaussian"]["thin_ratio"]<.03,"prior COG checks")
    wv=[q["cases"][k]["fine_ew_eV"] for k in CASES[-3:]]
    require(q["cases"]["saturated_voigt"]["fine_ew_eV"]>q["cases"]["saturated_gaussian"]["fine_ew_eV"] and wv[0]<wv[1]<wv[2] and abs(wv[2]-wv[1])/wv[2]<.01,"prior damping checks")
    return dict(status="PASS_REUSED_ORIGINAL_RECEIPTS",candidate_sha256=ORIGINAL,library_sha256=sha(lib),
                original_receipt_hashes={k:sha(w/k) for k in RECEIPTS},
                original_tests=9,original_manufactured_cases=6,original_physical=q["physical"],
                original_qualification_recomputed=False)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prior",type=Path,required=True);p.add_argument("--library",type=Path,required=True)
    p.add_argument("--chianti-root",type=Path,required=True);p.add_argument("--out-dir",type=Path,required=True)
    a=p.parse_args();out=a.out_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    lib=a.library.resolve();root=a.chianti_root.resolve();prior=a.prior.resolve()
    require(prior!=out,"preserve original evidence directory")
    report=dict(status="PENDING",previous_science_repeated=False,original_nine_tests_repeated=False,original_six_cases_repeated=False,
                native_build_repeated=False)
    start=time.monotonic()
    def save():
        report["elapsed_seconds"]=time.monotonic()-start
        (out/"physical-resume.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    try:
        report["corrected_source"]=verify_source()
        report["prior"]=validate_prior(prior,lib)
        dst=out/"original-workstation-unchanged";dst.mkdir()
        for k in RECEIPTS:
            shutil.copyfile(prior/k,dst/k)
            require(sha(dst/k)==report["prior"]["original_receipt_hashes"][k],"copied original receipt identity")
        print("PASS retained original source/build, nine tests and six manufactured receipts",flush=True)
        expected_path=ROOT/"qualification/amr/evidence/m12_13_1-cii-network-audit.json"
        require(sha(expected_path)==AUDIT,"submitted C II audit file identity")
        expected=json.loads(expected_path.read_text())
        from chianti_tools.rt import chianti_absorber_model
        from chianti_tools.rt.electron_rates import ChiantiElectronRates
        from qualify_m12_13_1 import physical
        cat=chianti_absorber_model(root,6,1,network_policy="bound_threshold")
        audit=cat.network_audit
        (out/"live-cii-network-audit.json").write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n")
        require(audit==expected["audit"],"live C II exclusion ledger differs from submitted audit")
        require(ChiantiElectronRates(root)._ip[6,1]==expected["summary"]["ionization_potential_eV"],"C II threshold changed")
        require(cat.level_ids==tuple(range(1,54)),"exact 53 bound C II levels")
        require(audit["partial_network"] and audit["excluded_level_ids"]==list(range(54,205)),"C II excluded identities")
        report["network"]=dict(status="PASS_MATCHED_CII_THRESHOLD_AUDIT",audit_sha256=AUDIT,
            live_audit_sha256=sha(out/"live-cii-network-audit.json"),original_levels=204,retained_levels=53,
            retained_radiative_records=314,retained_collision_records=1378,
            excluded_radiative_records=3414,excluded_collision_records=19328,
            reversed_collision_pairs=audit["reversed_collision_pairs"],
            max_scaled_fit_energy_difference=audit["max_scaled_fit_energy_difference"])
        print("PASS exact threshold-only audit: 53 retained, 151 excluded",flush=True)
        save()
        report["physical"]=physical(root,6,1,12.011,str(lib),catalog=cat)
        require(report["physical"]["status"]=="PASS_PINNED_CHIANTI_SELECTED_ION","physical gate")
        require(report["physical"]["network_policy"]=="bound_threshold" and report["physical"]["partial_network"],"conditional physical model scope")
        require(all(abs(v-1)<=2e-12 for v in report["physical"]["population_normalization"]),"conditional population normalization")
        require(sha(lib)==report["prior"]["library_sha256"],"native library mutated")
        report["status"]="PASS_M12131_CORRECTED_CII_BOUND_ONLY"
        print(report["status"],flush=True)
    except Exception as e:
        report["status"]="FAIL_M12131_CORRECTED_CII"
        report["error"]=f"{type(e).__name__}: {e}"
        save()
        raise
    save()

if __name__=="__main__":main()

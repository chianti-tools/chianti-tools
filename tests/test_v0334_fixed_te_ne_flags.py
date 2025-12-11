from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def _load(name: str, filename: str):
    if str(EXAMPLES) not in sys.path:
        sys.path.insert(0, str(EXAMPLES))
    spec = importlib.util.spec_from_file_location(name, EXAMPLES / filename)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_cel_example_uses_fixed_table6_conditions_by_default(tmp_path: Path):
    cel = _load("pb6_cel", "pb6_mcmc_cel_ionic_abundances.py")
    table6 = tmp_path / "table6.dat"
    table6.write_text(
        "PNG001|Obj A|Te|[N II]|diag|11000|-100|200\n"
        "PNG001|Obj A|Te|[O III]|diag|14000|-120|130\n"
        "PNG001|Obj A|Ne|[S II]|diag|2000|-200|300\n"
        "PNG001|Obj A|Ne|[Cl III]|diag|2500|-250|350\n"
        "PNG001|Obj A|Ne|[Ar IV]|diag|1500|-150|180\n",
        encoding="utf-8",
    )
    args = argparse.Namespace(table6=str(table6), name="Obj A", png="PNG001", propagate_te_ne_errors=False)
    conditions = cel._compute_physical_conditions([], args)
    assert conditions == {
        "te_n2": 11000.0,
        "te_o3": 14000.0,
        "ne_s2": 2000.0,
        "ne_ar4": 1500.0,
        "ne_cl3": 2500.0,
    }


def test_requested_scripts_document_propagate_te_ne_flag_and_data_links():
    for filename in [
        "pb6_mcmc_cel_ionic_abundances.py",
        "pb6_mcmc_abundance_analysis_dm14.py",
        "pb6_mcmc_abundance_classic_dms14.py",
    ]:
        text = (EXAMPLES / filename).read_text(encoding="utf-8")
        assert "--propagate-te-ne-errors" in text
    for filename in [
        "pb6_mcmc_abundance_analysis_dm14.py",
        "pb6_mcmc_abundance_classic_dms14.py",
    ]:
        text = (EXAMPLES / filename).read_text(encoding="utf-8")
        assert "https://doi.org/10.26093/cds/vizier.22570058" in text
        assert "https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58" in text


def test_all_objects_passes_propagation_flag_only_when_requested():
    mod = _load("table13_all_objects", "table13_mcmc_abundance_classic_dms14_all_objects.py")
    base = argparse.Namespace(
        table4="table4.dat",
        table6="table6.dat",
        table11="table11.dat",
        table12="table12.dat",
        table13="table13.dat",
        table7="table7.dat",
        table8="table8.dat",
        nsample=10,
        seed=1,
        sample_distribution="uniform",
        ci=90.0,
        level_num=5,
        diag_solver="cpp_fast",
        pop_solver="cpp_fast",
        initial_density=1800.0,
        line_tolerance=2.0,
        o_ii_source="SSB17",
        n_ii_source="FSL13",
        condition_mode="table10",
        hbeta_err=0.0,
        he_temperature=None,
        he_temperature_err=None,
        he_density=None,
        he_density_err=None,
        heavy_temperature=None,
        heavy_temperature_err=None,
        heavy_density=None,
        heavy_density_err=None,
        no_cache_check=False,
        propagate_te_ne_errors=False,
    )
    argv = mod._single_object_argv(base, "PNG001", "Obj A", 123)
    assert "--propagate-te-ne-errors" not in argv
    base.propagate_te_ne_errors = True
    argv = mod._single_object_argv(base, "PNG001", "Obj A", 123)
    assert "--propagate-te-ne-errors" in argv

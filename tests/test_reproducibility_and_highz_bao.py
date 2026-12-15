"""Regression tests for TEP-C0 Issues #8 (orchestration), #9 (environment), and #49 (DESI Ly-alpha)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "steps"))


def test_requirements_txt_valid():
    req = (PROJECT_ROOT / "requirements.txt").read_text()
    assert "[dev]" not in req
    assert "extra ==" not in req
    assert (PROJECT_ROOT / "requirements-dev.txt").exists()


def test_external_patch_and_dynamic_class_resolver():
    patch_file = PROJECT_ROOT / "external" / "patches" / "class_v3.3.4_tep.patch"
    build_script = PROJECT_ROOT / "scripts" / "build_external.sh"
    assert patch_file.exists() and patch_file.stat().st_size > 1000
    assert build_script.exists()

    from utils.cmb_class_resolver import resolve_tep_class_build
    resolved = resolve_tep_class_build(PROJECT_ROOT)
    assert resolved is not None and resolved.exists()


def test_pipeline_orchestration_complete_and_valid():
    import run_pipeline

    report = run_pipeline.validate_pipeline()
    assert report["valid"], f"Pipeline validation errors: {report['errors']}"
    assert report["n_steps"] == 75
    step_names = {name for name, _, _ in run_pipeline.PIPELINE_STEPS}
    for required in (
        "step_03_04_minimize",
        "step_03_11_sn_luminosity_drift_profile",
        "step_03_14_single_background_joint_fit",
        "step_04_09_ppn_constraints",
        "step_04_10_tep_native_ddr",
        "step_05_10_tephc_spectra_crosscheck",
        "step_06_06_nonlinear_growth_closure",
        "step_06_07_alphaM_growth_validation",
        "refresh_observer_comparison",
    ):
        assert required in step_names


def test_highz_desi_provenance_and_noncircular_ap_test():
    s0107 = json.loads((PROJECT_ROOT / "results" / "step_01_07_download_desi.json").read_text())
    s0407 = json.loads((PROJECT_ROOT / "results" / "step_04_07_highz_ddr.json").read_text())

    assert s0107["validation"]["desi_dr1_downloaded"] is True
    assert s0107["validation"]["has_independent_highz_dl"] is False
    assert s0107["paired_highz_sne"] == 0
    assert len(s0107["provenance"]["desi_dr1_lya_mean"]["sha256"]) == 64

    by_survey = {r["survey"]: r for r in s0107["bao_constraints"]}
    assert by_survey["DESI-DR1"]["arxiv"] == "2404.03001"
    assert by_survey["eBOSS-DR16"]["arxiv"] == "2004.01198"
    assert abs(by_survey["DESI-DR1"]["DM_over_rs"] - by_survey["eBOSS-DR16"]["DM_over_rs"]) > 1.0

    assert s0407["circular_model_dl_used"] is False
    assert s0407["highz_ddr_status"] == "unconstrained_no_highz_dl_observations"
    assert s0407["validation"]["desi_f_ap_within_2sigma_effective_bg"] is True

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
    assert report["n_steps"] == 76
    step_names = {name for name, _, _ in run_pipeline.PIPELINE_STEPS}
    for required in (
        "step_03_04_minimize",
        "step_03_11_sn_luminosity_drift_profile",
        "step_03_14_single_background_joint_fit",
        "step_04_desi_dr2_chronometric_cpl",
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


def test_step04_native_desi_dr2_projection_numerics():
    d = json.loads((PROJECT_ROOT / "results" / "outputs" / "step_04_desi_dr2_chronometric_cpl.json").read_text())
    bao = d["bao_only_chi2_full_covariance"]
    assert abs(bao["LCDM_Om_free"]["chi2"] - 10.271041480213105) < 1e-9
    assert abs(bao["SN_kernel_eps0p89_fixed"]["chi2"] - 54.31654256260566) < 1e-9
    assert abs(bao["SN_kernel_eps_free"]["chi2"] - 16.232298682177685) < 1e-9
    assert abs(bao["Native_joint_best_fit"]["chi2"] - 6.717449730588257) < 1e-9
    joint = d["step_03_14_joint_SN_BAO_CMB"]
    assert abs(joint["Native"]["chi2"] - 1392.8213784376817) < 1e-8
    assert abs(joint["LCDM"]["chi2"] - 1400.876690938253) < 1e-8
    assert abs(joint["Native"]["dchi2_vs_LCDM"] + 8.05531250057129) < 1e-9
    assert abs(joint["Native"]["parts"]["BAO"] - 6.760457721949876) < 1e-9
    assert abs(joint["LCDM"]["parts"]["BAO"] - 10.583426531965753) < 1e-9
    proj = d["native_cpl_projection_DM_DH"]
    assert abs(proj["Omega_m_0.2955"]["w0"] + 0.8952489972392321) < 1e-9
    assert abs(proj["Omega_m_0.2955"]["wa"] - 0.0345705894579772) < 1e-9
    assert abs(proj["Omega_m_0.3150"]["w0"] + 0.8212077354388736) < 1e-9
    assert abs(proj["Omega_m_0.3150"]["wa"] + 0.4333176770147716) < 1e-9
    w = d["native_apparent_w_z_step_03_14"]["w"]
    assert w["0.5"] > -1.0 and w["1.0"] < -1.0 and w["2.0"] > -1.0

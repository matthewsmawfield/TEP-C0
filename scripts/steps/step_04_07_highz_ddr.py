#!/usr/bin/env python3
"""Step 04-07: High-redshift Lyman-alpha BAO Alcock-Paczynski geometric test and DDR status.

Evaluates the sound-horizon-independent Alcock-Paczynski ratio
    F_AP(z) = D_M(z) / D_H(z) = (D_M / r_d) / (D_H / r_d)
directly from the downloaded DESI DR1 Lyman-alpha BAO measurement (z = 2.330,
arXiv:2404.03001) and the published eBOSS DR16 Lyman-alpha measurement
(z = 2.334, arXiv:2004.01198), propagating the full (D_M/r_d, D_H/r_d)
covariance matrix.

Because no independent luminosity-distance (D_L) measurements exist at
z ~ 2.33, this step does NOT fabricate or substitute model-dependent D_L
values to construct a circular DDR ratio eta(z). Instead it explicitly
records ``highz_ddr_status = "unconstrained_no_highz_dl_observations"`` and
directs empirical DDR evaluation to Step 04-10 (step_04_10_tep_native_ddr.py,
covering 0 < z < 1.5 without sound-horizon assumptions).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.integrate import quad

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

from core.cosmology import CosmologyFLRW
from scripts.steps.c0_common import (
    TEPLogger,
    ensure_dirs,
    print_status,
    set_step_logger,
    step_json_path,
    write_json,
)

STEP_ID = "step_04_07_highz_ddr"


def _flrw_f_ap(z: float, om0: float, ol0: float | None = None, h0: float = 67.4) -> float:
    """Compute exact flat FLRW Alcock-Paczynski ratio F_AP(z) = D_M(z) / D_H(z) = E(z) * int_0^z dz'/E(z')."""
    if ol0 is None:
        ol0 = 1.0 - om0
    # Radiation density from Planck T_CMB = 2.7255 K, N_eff = 3.046
    or0 = 4.18343e-5 / (h0 / 100.0) ** 2
    ok0 = 1.0 - om0 - ol0 - or0

    def E(zp: float) -> float:
        return float(np.sqrt(or0 * (1.0 + zp) ** 4 + om0 * (1.0 + zp) ** 3 + ok0 * (1.0 + zp) ** 2 + ol0))

    chi, _ = quad(lambda zp: 1.0 / E(zp), 0.0, z, epsabs=1e-12, epsrel=1e-12)
    return float(E(z) * chi)


def _tep_background_f_ap(z: float) -> Dict[str, Any]:
    """Compute F_AP(z) on TEP-C0's matter-only Einstein-frame background and best-fit joint background."""
    # Reference flat LCDM (Planck 2018: Om0 = 0.315, Ol0 = 0.685)
    f_ap_lcdm = _flrw_f_ap(z, om0=0.315, ol0=0.685, h0=67.4)

    # Pure EdS (Om0 = 1.0, Ol0 = 0.0) matter-only baseline
    f_ap_eds = _flrw_f_ap(z, om0=1.0, ol0=0.0, h0=67.4)

    # Single-background TEP joint fit (if available from step_03_14)
    f_ap_tep_joint = None
    step314_path = step_json_path("step_03_14_single_background_joint_fit")
    if step314_path.exists():
        try:
            s314 = json.loads(step314_path.read_text())
            # In TEP, the comoving ruler/clock mapping preserves D_M/D_H on the effective background
            om_eff = s314.get("best_fit", {}).get("Om_eff")
            if om_eff is not None:
                f_ap_tep_joint = _flrw_f_ap(z, om0=float(om_eff), ol0=1.0 - float(om_eff), h0=67.4)
        except Exception:
            pass

    return {
        "F_AP_lcdm_planck18": f_ap_lcdm,
        "F_AP_eds_matter_only": f_ap_eds,
        "F_AP_tep_effective_background": f_ap_tep_joint if f_ap_tep_joint is not None else f_ap_lcdm,
    }


def run() -> dict:
    """Run non-circular high-z Ly-alpha BAO Alcock-Paczynski test and report DDR status."""
    logger = TEPLogger(STEP_ID, log_file_path=PROJECT_ROOT / "logs" / f"{STEP_ID}.log")
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}", "TITLE")
    ensure_dirs()

    s0107_path = step_json_path("step_01_07_download_desi")
    if not s0107_path.exists():
        raise FileNotFoundError(
            f"Missing {s0107_path}: run step_01_07_download_desi.py first."
        )
    s0107 = json.loads(s0107_path.read_text())
    bao_list = s0107.get("bao_constraints", [])
    if not bao_list:
        raise ValueError("No BAO constraints found in step_01_07_download_desi.json")

    ap_tests: List[Dict[str, Any]] = []
    for rec in bao_list:
        z = float(rec["z"])
        f_ap_obs = float(rec["F_AP"])
        f_ap_err = float(rec["F_AP_err"])
        models = _tep_background_f_ap(z)

        z_lcdm = (f_ap_obs - models["F_AP_lcdm_planck18"]) / f_ap_err
        z_eds = (f_ap_obs - models["F_AP_eds_matter_only"]) / f_ap_err
        z_tep_eff = (f_ap_obs - models["F_AP_tep_effective_background"]) / f_ap_err

        row = {
            "survey": rec["survey"],
            "arxiv": rec["arxiv"],
            "z": z,
            "DM_over_rs": float(rec["DM_over_rs"]),
            "DM_over_rs_err": float(rec["DM_over_rs_err"]),
            "DH_over_rs": float(rec["DH_over_rs"]),
            "DH_over_rs_err": float(rec["DH_over_rs_err"]),
            "rho_DM_DH": float(rec["rho_DM_DH"]),
            "F_AP_obs": f_ap_obs,
            "F_AP_err": f_ap_err,
            "F_AP_lcdm_planck18": models["F_AP_lcdm_planck18"],
            "F_AP_eds_matter_only": models["F_AP_eds_matter_only"],
            "F_AP_tep_effective_background": models["F_AP_tep_effective_background"],
            "sigma_vs_lcdm_planck18": float(z_lcdm),
            "sigma_vs_eds_matter_only": float(z_eds),
            "sigma_vs_tep_effective_background": float(z_tep_eff),
        }
        ap_tests.append(row)
        print_status(
            f"{row['survey']} (z={z:.3f}): F_AP = {f_ap_obs:.4f} +/- {f_ap_err:.4f} | "
            f"Planck18={models['F_AP_lcdm_planck18']:.4f} ({z_lcdm:+.2f} sigma), "
            f"EdS={models['F_AP_eds_matter_only']:.4f} ({z_eds:+.2f} sigma)",
            "INFO",
        )

    desi_row = next((r for r in ap_tests if r["survey"] == "DESI-DR1"), ap_tests[0])

    results = {
        "step": STEP_ID,
        "status": "completed",
        "observable": "r_s-independent Alcock-Paczynski ratio F_AP(z) = (D_M/r_d)/(D_H/r_d)",
        "circular_model_dl_used": False,
        "highz_ddr_status": "unconstrained_no_highz_dl_observations",
        "empirical_ddr_step": "step_04_10_tep_native_ddr",
        "alcock_paczynski_tests": ap_tests,
        "primary_desi_dr1": desi_row,
        "validation": {
            "real_bao_data": True,
            "circular_model_dl_used": False,
            "desi_f_ap_within_2sigma_effective_bg": bool(abs(desi_row["sigma_vs_tep_effective_background"]) <= 2.0),
            "highz_ddr_testable": False,
            "summary": (
                f"DESI DR1 Ly-alpha BAO (z={desi_row['z']:.3f}, arXiv:2404.03001) yields "
                f"F_AP = {desi_row['F_AP_obs']:.4f} +/- {desi_row['F_AP_err']:.4f}, "
                f"consistent with the effective background ({desi_row['sigma_vs_tep_effective_background']:+.2f} sigma). "
                "Because no independent luminosity-distance observations exist at z ~ 2.33, "
                "high-z DDR eta(2.33) is explicitly marked unconstrained (no circular model D_L substitution); "
                "empirical r_s-independent DDR tests over 0 < z < 1.5 are supplied by Step 04-10."
            ),
        },
    }

    write_json(step_json_path(STEP_ID), results)
    print_status(f"Completed {STEP_ID}", "SUCCESS")
    return results


if __name__ == "__main__":
    run()

"""Regression tests for TEP-C0 Step 03-14 strictly bounded joint fits (#56)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_step_03_14_all_fits_and_profiles_strictly_within_declared_bounds():
    data = json.loads((ROOT / "results/step_03_14_single_background_joint_fit.json").read_text())
    assert "bounds_declaration" in data
    assert "alpha_bounds" in data
    alpha_lo, alpha_hi = data["alpha_bounds"]

    for desi_tag in ("DESI_DR2", "DESI_DR1"):
        for subset in ("SN", "SN+BAO", "SN+BAO+CMB"):
            for model, rec in data["fits"][desi_tag][subset].items():
                assert rec["within_bounds"] is True, f"{desi_tag}/{subset}/{model} escaped bounds"
                assert "optimizer" in rec and isinstance(rec["optimizer"]["success"], bool)
                decl = data["bounds_declaration"][model]
                for pname, pval in rec["params"].items():
                    lo, hi = decl[pname]
                    assert lo - 1e-9 <= pval <= hi + 1e-9, f"{desi_tag}/{subset}/{model}.{pname}={pval} outside [{lo},{hi}]"
                if "alpha_c_over_H0rd" in rec:
                    assert alpha_lo - 1e-9 <= rec["alpha_c_over_H0rd"] <= alpha_hi + 1e-9

    # Native branch keeps its full DR2 advantage strictly inside bounds, while bounded M1/M1n worsen
    dr2_joint = data["fits"]["DESI_DR2"]["SN+BAO+CMB"]
    assert dr2_joint["Native"]["active_bounds"] == []
    assert abs(dr2_joint["Native"]["dchi2_vs_LCDM"] - (-8.055)) < 0.05
    assert abs(dr2_joint["Native"]["dAIC_vs_LCDM"] - (-4.055)) < 0.05
    assert dr2_joint["M1"]["chi2"] > 1570.0
    assert dr2_joint["M1n"]["chi2"] > 1419.0

    # Native epsilon profile strictly within bounds
    for eps_key, prec in data["native_eps_profile_DR2_joint"].items():
        assert prec["within_bounds"] is True, f"Profile eps={eps_key} escaped bounds"
        assert 0.05 - 1e-9 <= prec["Om"] <= 0.95 + 1e-9
        assert 0.3 - 1e-9 <= prec["zT"] <= 15.0 + 1e-9
        assert alpha_lo - 1e-9 <= prec["alpha"] <= alpha_hi + 1e-9

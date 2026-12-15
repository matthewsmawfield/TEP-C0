#!/usr/bin/env python3
"""Step 01-07: Download official DESI DR1 Lyman-alpha BAO data and compile high-z BAO constraints.

Downloads the official DESI DR1 Lyman-alpha forest BAO Gaussian mean and
covariance files from the CobayaSampler/bao_data public mirror of DESI
Collaboration (2025, JCAP 01 (2025) 124, arXiv:2404.03001), records exact
URLs and SHA-256 checksums, and pairs them with the published eBOSS DR16
Lyman-alpha BAO measurement (du Mas des Bourboux et al. 2020, ApJ 901, 153,
arXiv:2004.01198).

Note on high-z Distance Duality (DDR):
  No independent supernova luminosity-distance observations exist at z ~ 2.33.
  This step therefore records ``paired_highz_sne = 0`` and
  ``highz_ddr_empirical_possible = False`` rather than substituting a model
  luminosity distance. Downstream Step 04-07 uses these downloaded BAO
  measurements for a genuine r_s-independent Alcock-Paczynski ratio test
  F_AP(z) = (D_M/r_d)/(D_H/r_d); empirical DDR constraints over 0 < z < 1.5
  are supplied by Step 04-10 (step_04_10_tep_native_ddr.py).
"""

from __future__ import annotations

import hashlib
import json
import sys
import urllib.request
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.steps.c0_common import (
    TEPLogger,
    ensure_dirs,
    print_status,
    set_step_logger,
    step_json_path,
    write_json,
)

STEP_ID = "step_01_07_download_desi"

DESI_DR1_LYA_MEAN_URL = (
    "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/"
    "desi_2024_gaussian_bao_Lya_GCcomb_mean.txt"
)
DESI_DR1_LYA_COV_URL = (
    "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/"
    "desi_2024_gaussian_bao_Lya_GCcomb_cov.txt"
)

# Published eBOSS DR16 Lyman-alpha BAO (du Mas des Bourboux et al. 2020, ApJ 901, 153, Table 6)
EBOSS_DR16_LYA = {
    "survey": "eBOSS-DR16",
    "type": "Lyman-alpha auto+cross",
    "z": 2.334,
    "DM_over_rs": 37.5,
    "DM_over_rs_err": 1.1,
    "DH_over_rs": 8.99,
    "DH_over_rs_err": 0.19,
    "rho_DM_DH": -0.45,
    "reference": "du Mas des Bourboux et al. 2020, ApJ 901, 153",
    "arxiv": "2004.01198",
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def download_or_load(url: str, dest: Path) -> Dict[str, Any]:
    """Download file from official URL (or use cached local copy if offline)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    downloaded = False
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "TEP-C0-Pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read()
        dest.write_bytes(raw)
        downloaded = True
    except Exception as exc:
        if not dest.exists():
            raise RuntimeError(f"Failed to download {url} and no local cache at {dest}: {exc}") from exc
        raw = dest.read_bytes()
    return {
        "url": url,
        "local_path": str(dest.relative_to(PROJECT_ROOT)),
        "sha256": _sha256_bytes(raw),
        "bytes": len(raw),
        "downloaded_live": downloaded,
    }


def parse_desi_dr1_lya(mean_path: Path, cov_path: Path) -> Dict[str, Any]:
    """Parse official DESI DR1 Ly-alpha mean and covariance text files."""
    rows: List[tuple[float, float, str]] = []
    for line in mean_path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        rows.append((float(parts[0]), float(parts[1]), parts[2]))

    cov = np.loadtxt(cov_path)
    if cov.shape != (2, 2) or len(rows) != 2:
        raise ValueError(f"Unexpected DESI DR1 Ly-alpha format: {len(rows)} rows, cov shape {cov.shape}")

    qty_map = {qty: (idx, z, val) for idx, (z, val, qty) in enumerate(rows)}
    i_dh, z_dh, dh_val = qty_map["DH_over_rs"]
    i_dm, z_dm, dm_val = qty_map["DM_over_rs"]

    dh_err = float(np.sqrt(cov[i_dh, i_dh]))
    dm_err = float(np.sqrt(cov[i_dm, i_dm]))
    cov_dm_dh = float(cov[i_dm, i_dh])
    rho = float(cov_dm_dh / (dm_err * dh_err))

    return {
        "survey": "DESI-DR1",
        "type": "Lyman-alpha GCcomb",
        "z": float(z_dm),
        "DM_over_rs": float(dm_val),
        "DM_over_rs_err": dm_err,
        "DH_over_rs": float(dh_val),
        "DH_over_rs_err": dh_err,
        "cov_DM_DH": cov_dm_dh,
        "rho_DM_DH": rho,
        "reference": "DESI Collaboration 2025, JCAP 01 (2025) 124",
        "arxiv": "2404.03001",
    }


def _compute_f_ap(dm: float, dm_err: float, dh: float, dh_err: float, rho: float) -> tuple[float, float]:
    """Exact r_s-independent Alcock-Paczynski ratio F_AP = (D_M/r_d) / (D_H/r_d)."""
    f_ap = dm / dh
    rel_var = (dm_err / dm) ** 2 + (dh_err / dh) ** 2 - 2.0 * rho * (dm_err / dm) * (dh_err / dh)
    f_ap_err = f_ap * float(np.sqrt(max(rel_var, 0.0)))
    return float(f_ap), float(f_ap_err)


def run() -> dict:
    """Download DESI DR1 Ly-alpha BAO data and write provenance-verified high-z BAO CSV/JSON."""
    logger = TEPLogger(STEP_ID, log_file_path=PROJECT_ROOT / "logs" / f"{STEP_ID}.log")
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}", "TITLE")
    ensure_dirs()

    raw_dir = PROJECT_ROOT / "data" / "raw" / "desi_dr1_lya"
    mean_file = raw_dir / "desi_2024_gaussian_bao_Lya_GCcomb_mean.txt"
    cov_file = raw_dir / "desi_2024_gaussian_bao_Lya_GCcomb_cov.txt"

    mean_prov = download_or_load(DESI_DR1_LYA_MEAN_URL, mean_file)
    cov_prov = download_or_load(DESI_DR1_LYA_COV_URL, cov_file)
    print_status(
        f"DESI DR1 Ly-alpha mean ({mean_prov['sha256'][:12]}...) and cov ({cov_prov['sha256'][:12]}...) ready",
        "INFO",
    )

    desi_rec = parse_desi_dr1_lya(mean_file, cov_file)
    records = [desi_rec, dict(EBOSS_DR16_LYA)]

    # Compute r_s-independent Alcock-Paczynski ratios and Planck-r_d reference D_A
    r_d_ref = 147.09  # Planck 2018 TT,TE,EE+lowE+lensing
    enriched: List[Dict[str, Any]] = []
    for rec in records:
        f_ap, f_ap_err = _compute_f_ap(
            rec["DM_over_rs"], rec["DM_over_rs_err"],
            rec["DH_over_rs"], rec["DH_over_rs_err"],
            rec["rho_DM_DH"],
        )
        d_a_ref = rec["DM_over_rs"] * r_d_ref / (1.0 + rec["z"])
        d_a_err_ref = rec["DM_over_rs_err"] * r_d_ref / (1.0 + rec["z"])
        out = dict(rec)
        out["F_AP"] = f_ap
        out["F_AP_err"] = f_ap_err
        out["D_A_planck_rd_Mpc"] = float(d_a_ref)
        out["D_A_err_planck_rd_Mpc"] = float(d_a_err_ref)
        enriched.append(out)
        print_status(
            f"{out['survey']} (z={out['z']:.3f}): DM/rd={out['DM_over_rs']:.3f}+/-{out['DM_over_rs_err']:.3f}, "
            f"DH/rd={out['DH_over_rs']:.3f}+/-{out['DH_over_rs_err']:.3f}, "
            f"F_AP={out['F_AP']:.4f}+/-{out['F_AP_err']:.4f}",
            "INFO",
        )

    # Write clean CSV (retaining compatibility with downstream readers)
    csv_path = PROJECT_ROOT / "data" / "raw" / "ddr_constraints_highz.csv"
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# High-redshift Lyman-alpha BAO constraints (DESI DR1 downloaded + eBOSS DR16 published)",
        "# Note: No independent high-z SNe luminosity distances exist at z ~ 2.33; empirical DDR is in Step 04-10.",
        "z,DM_over_rs,DM_over_rs_err,DH_over_rs,DH_over_rs_err,rho_DM_DH,F_AP,F_AP_err,D_A_planck_rd,D_A_err_planck_rd,source,arxiv",
    ]
    for r in enriched:
        lines.append(
            f"{r['z']:.4f},{r['DM_over_rs']:.6f},{r['DM_over_rs_err']:.6f},"
            f"{r['DH_over_rs']:.6f},{r['DH_over_rs_err']:.6f},{r['rho_DM_DH']:.6f},"
            f"{r['F_AP']:.6f},{r['F_AP_err']:.6f},{r['D_A_planck_rd_Mpc']:.4f},"
            f"{r['D_A_err_planck_rd_Mpc']:.4f},{r['survey']},{r['arxiv']}"
        )
    csv_path.write_text("\n".join(lines) + "\n")

    results = {
        "step": STEP_ID,
        "status": "completed",
        "provenance": {
            "desi_dr1_lya_mean": mean_prov,
            "desi_dr1_lya_cov": cov_prov,
            "eboss_dr16_lya_reference": EBOSS_DR16_LYA["reference"],
            "eboss_dr16_lya_arxiv": EBOSS_DR16_LYA["arxiv"],
        },
        "bao_constraints": enriched,
        "paired_highz_sne": 0,
        "paired_constraints": [],
        "highz_ddr_empirical_possible": False,
        "csv_file": str(csv_path.relative_to(PROJECT_ROOT)),
        "validation": {
            "desi_dr1_downloaded": True,
            "real_bao_data": True,
            "has_independent_highz_dl": False,
            "note": (
                "Official DESI DR1 Ly-alpha BAO (arXiv:2404.03001) downloaded with SHA-256 provenance "
                "and combined with published eBOSS DR16 Ly-alpha (arXiv:2004.01198). No independent "
                "luminosity-distance observations exist at z ~ 2.33, so Step 04-07 performs an "
                "r_s-independent Alcock-Paczynski F_AP = D_M/D_H geometric test rather than a "
                "model-dependent DDR substitution."
            ),
        },
    }

    write_json(step_json_path(STEP_ID), results)
    print_status(f"Completed {STEP_ID}", "SUCCESS")
    return results


if __name__ == "__main__":
    run()

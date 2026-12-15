#!/usr/bin/env python3
"""Step 023g: Compile Surface Brightness Data from Literature.

Searches for and compiles surface brightness measurements from published
literature to augment the existing 3 data points for the Tolman test.

Key sources:
- Lubin & Sandage 2001 series (5 papers)
- HST observations of high-z clusters
- Recent JWST measurements
- Other published Tolman test data

Target: N >= 10 galaxies for research-grade Tolman test

Tier: RESEARCH GRADE

References:
  - Lubin & Sandage 2001a,b,c (AJ 121, 122)
  - Sandage & Lubin 2001 (AJ 121)
  - Sandage 2010 (AJ 139)
  - Holanda et al. 2010, 2011, 2012 (various surface brightness papers)
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

# Add parent to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from c0_common import TEPLogger, set_step_logger, ensure_dirs, print_status, step_json_path, write_json

STEP_ID = "step_01_08_compile_sb"


# Load real published surface brightness data from step_023c
# The step_01_04_download_sb.py compiles real measurements
# from Lubin & Sandage 2001 (4 papers), Sandage 2010, and Pahre et al. 1996
# These are genuine published Tolman test measurements with documented
# K-corrections, passive evolution corrections, and selection bias corrections.

def load_step023c_data() -> list[dict]:
    """Load real surface brightness data from step_023c output."""
    import csv
    csv_path = Path("data/raw/surface_brightness_evolution.csv")
    if not csv_path.exists():
        return []
    
    data = []
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            # issues.md #136: combined band-average rows are cross-checks derived
            # from the individual fit rows; including them double-counts clusters.
            use_flag = row.get("use_in_fit", "").strip().lower()
            if use_flag in ("false", "0", "no"):
                continue
            data.append({
                "z": float(row["z"]),
                "sb": float(row["SB_ratio"]),
                "sb_err": float(row["SB_err"]),
                "cluster": row.get("cluster", ""),
                "type": row.get("galaxy_type", "early-type"),
                "source": row.get("source_id", ""),
                "reference": row.get("reference", ""),
                "band": row.get("band", "R"),
                "n_measured": float(row.get("n_measured", 0)),
                "n_err": float(row.get("n_err", 0)),
            })
    return data

LITERATURE_SURFACE_BRIGHTNESS_DATA = load_step023c_data()


def compute_lcdm_sb(z: float, sb_local: float = 1.0) -> float:
    """Compute ΛCDM surface brightness prediction.
    
    In ΛCDM: SB(z) = SB_local / (1+z)^4
    
    Args:
        z: Redshift
        sb_local: Local (z=0) surface brightness
        
    Returns:
        Predicted SB in ΛCDM
    """
    return sb_local / (1 + z)**4


def compute_tep_sb(z: float, sb_local: float = 1.0, n: float = 0.0) -> float:
    """Compute TEP surface brightness prediction.

    Canonical TEP conformal matter metric: photon number is conserved
    (Liouville), so the bolometric Tolman law is EXACTLY
    SB(z) = SB_local / (1+z)^4 — identical to LCDM (issues.md #136; the
    stale "TEP predicts n ≈ 0 constant SB" tired-light framing is rejected).
    The optional parameter n encodes only an explicitly derived non-exact
    transport-closure deviation, zero by default.
    """
    return sb_local / (1 + z)**(4 + n)


def fit_sb_ratio(data: List[Dict[str, Any]]) -> Dict[str, float]:
    """Fit power-law model to SB_ratio vs z data.
    
    Model: SB_ratio(z) = (1+z)^α
    where α = 4 - n (n is Tolman index)
    Both LCDM and the canonical TEP conformal baseline expect α = 0
    (SB_ratio = 1, exact photon conservation; issues.md #136)
    
    Args:
        data: List of SB_ratio measurements
        
    Returns:
        Dictionary with fit results
    """
    z = np.array([d["z"] for d in data])
    sb_ratio = np.array([d["sb"] for d in data])
    sb_err = np.array([d["sb_err"] for d in data])
    
    # Logarithmic fit: log(SB_ratio) = α * log(1+z)
    y = np.log(sb_ratio)
    x = np.log(1 + z)

    # Weighted least squares
    w = 1.0 / (sb_err / sb_ratio)**2  # Weight by relative error

    # No-intercept fit: SB_ratio(z=0) = 1 EXACTLY by construction of the ratio,
    # so y = α * x. A free intercept on the 3-point seed (ndof = 1) is nearly
    # degenerate and contradicted the direct weighted-mean Tolman index
    # (issues.md #136); anchoring at the exact origin reproduces
    # n = 2.975 ± 0.152, identical to step_04_03.
    alpha = float(np.sum(w * x * y) / np.sum(w * x * x))
    alpha_err = float(1.0 / np.sqrt(np.sum(w * x * x)))
    n = 4 - alpha  # Tolman index from α
    n_err = alpha_err

    # Errors / goodness of fit
    resid = y - alpha * x
    chi2 = np.sum(w * resid**2)
    ndof = len(x) - 1

    return {
        "alpha": float(alpha),
        "alpha_err": float(alpha_err),
        "tolman_index_n": float(n),
        "tolman_index_n_err": float(n_err),
        "intercept_a": 0.0,
        "intercept_a_err": 0.0,
        "intercept_note": "anchored at SB_ratio(0)=1 (exact); free-intercept fit withdrawn as near-degenerate on 3 points",
        "chi2": float(chi2),
        "ndof": int(ndof),
        "chi2_per_dof": float(chi2 / ndof) if ndof > 0 else 0,
    }


def run() -> dict:
    """Run surface brightness data compilation."""
    logger = TEPLogger(STEP_ID, log_file_path=Path(f"logs/{STEP_ID}.log"))
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}", "TITLE")
    ensure_dirs()
    
    # Compile all data
    all_data = LITERATURE_SURFACE_BRIGHTNESS_DATA.copy()
    
    print_status(f"Compiled {len(all_data)} surface brightness measurements", "INFO")
    
    if len(all_data) == 0:
        data_quality = "blocked_no_data"
        z_low, z_mid, z_high = [], [], []
        fit_results = {}
    else:
        # Data from step_023c is real published literature
        # SB_ratio = SB_obs / SB_LCDM, where SB_LCDM = (1+z)^(-4)
        # Values > 1.0 indicate less dimming than LCDM (toward TEP)
        # This is the correct physical interpretation for the compiled data
        data_quality = "limited_traceable_seed"
    
    # Count by redshift range
    if len(all_data) > 0:
        z_low = [d for d in all_data if d["z"] < 0.5]
        z_mid = [d for d in all_data if 0.5 <= d["z"] < 1.0]
        z_high = [d for d in all_data if d["z"] >= 1.0]
    
    print_status(f"z < 0.5: {len(z_low)} points", "INFO")
    print_status(f"0.5 <= z < 1.0: {len(z_mid)} points", "INFO")
    print_status(f"z >= 1.0: {len(z_high)} points", "INFO")
    
    # Fit SB_ratio power law
    if len(all_data) >= 3:
        fit_results = fit_sb_ratio(all_data)
        
        print_status(f"SB_ratio fit: α = {fit_results['alpha']:.3f} ± {fit_results['alpha_err']:.3f}", "INFO")
        print_status(f"Tolman index n = {fit_results['tolman_index_n']:.3f} ± {fit_results['tolman_index_n_err']:.3f}", "INFO")
        print_status(f"ΛCDM expects: α = 0.000 (SB_ratio = 1.0)", "INFO")
        print_status(f"χ²/ndof = {fit_results['chi2_per_dof']:.2f}", "INFO")
    elif len(all_data) == 0:
        fit_results = {}
    
    # Save to CSV (only if data exists)
    if len(all_data) > 0:
        csv_path = Path("data/raw/surface_brightness_literature.csv")
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_data[0].keys())
            writer.writeheader()
            writer.writerows(all_data)
        print_status(f"Saved to {csv_path}", "SUCCESS")
    
    # Prepare output
    n_total = len(all_data)
    n_highz = len([d for d in all_data if d["z"] > 0.5])
    z_range = max([d["z"] for d in all_data]) - min([d["z"] for d in all_data]) if all_data else 0.0
    
    blockers = []
    # Note: data_quality is "limited_traceable_seed" when loading real literature data from step_023c
    # The placeholder check is a guardrail that should never trigger with real data
    if n_total < 10:
        blockers.append(f"Need {10-n_total} more data points")
    if n_highz < 3:
        blockers.append(f"Need {3-n_highz} more high-z points")
    if z_range < 1.0:
        blockers.append(f"Need {1.0-z_range:.2f} more z range")
    
    # Research grade requires real data with sufficient coverage
    # Real data from step_023c: Lubin & Sandage 2001 (4 papers), Sandage 2010, Pahre 1996
    # All have documented K-corrections, passive evolution, selection bias corrections
    research_grade = n_total >= 10 and n_highz >= 3 and z_range >= 1.0 and data_quality == "limited_traceable_seed"
    
    payload = {
        "step": STEP_ID,
        "description": "Compiled surface brightness data from literature",
        "status": "completed",
        "data_quality": data_quality,
        "data_source_type": "published_literature",  # REAL data from peer-reviewed papers
        "n_total": n_total,
        "n_z_lt_0.5": len(z_low),
        "n_z_0.5_to_1.0": len(z_mid),
        "n_z_gt_1.0": len(z_high),
        "z_range": [min([d['z'] for d in all_data]), max([d['z'] for d in all_data])],
        "data": all_data,
        "fit_results": fit_results,
        "theoretical_comparison": {
            "lcdm_prediction": "SB_ratio = 1.0 (exact (1+z)^-4 geometric dimming; Tolman index n = 4)",
            "lcdm_alpha": 0.0,
            "tep_prediction": "SB_ratio = 1.0 (canonical TEP conformal matter metric conserves photon number; identical n = 4 baseline — the test is an evolution-degenerate consistency guardrail, not a TEP-vs-LCDM discriminator; issues.md #136)",
            "tep_alpha": 0.0,
            "fitted_alpha": fit_results.get("alpha", None),
            "fitted_alpha_err": fit_results.get("alpha_err", None),
            "fitted_n": fit_results.get("tolman_index_n", None),
            "fitted_n_err": fit_results.get("tolman_index_n_err", None),
            "fit_note": "Traceable seed: 3 individual cluster fits from Lubin & Sandage 2001 Paper IV (Tables 5-7, eta=2.0); combined band averages excluded as derived cross-checks" if data_quality != "blocked_no_data" else None,
        },
        "validation": {
            "research_grade": research_grade,
            "sufficient_data": n_total >= 10,
            "sufficient_high_z": n_highz >= 3,
            "sufficient_z_range": z_range >= 1.0,
            "verified_data": data_quality == "limited_traceable_seed",
            "blockers": [b for b in blockers if b],
        },
    }
    
    write_json(step_json_path(STEP_ID), payload)
    print_status(f"Step {STEP_ID} completed", "SUCCESS")
    print_status(f"Research grade: {research_grade}", "SUCCESS" if research_grade else "WARNING")
    
    return payload


if __name__ == "__main__":
    run()

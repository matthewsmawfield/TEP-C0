#!/usr/bin/env python3
"""
TEP-C0 Step 04 — DESI DR2 BAO: Unified Native Background and its CPL Projection
===============================================================================

Establishes which TEP background branch is the standard-ruler (BAO-facing)
background, and how that branch appears when re-expressed in the flat FLRW
Chevallier-Polarski-Linder (CPL) dark-energy chart w(a) = w_0 + w_a (1 - a).

(a) DESI DR2 BAO-only chi^2 (official Gaussian compression, 13 rows, full
    covariance; the ruler normalisation alpha = c/(H0 r_d) is profiled
    analytically for every model) for:
      - flat LCDM (Omega_m free),
      - flat CPL (Omega_m = 0.305; w_0, w_a free),
      - the supernova-sector line-of-sight kernel
        chi(z) = int (1+z)^-1.5 [1 + eps ln(1+z) exp(-(z/z_T)^2)] dz,
        z_T = 5, with eps = 0.89 fixed and with eps free,
      - the unified Native background of Step 03-14 at its joint
        Pantheon+ + DESI DR2 + Planck theta* best fit.
(b) Projection of the Native best-fit background onto flat CPL by matching
    both D_M(z) and D_H(z) over 0.02 <= z <= 2.33 with a free ruler scale,
    at Omega_m = 0.2955 (Native best fit), 0.305, 0.315.
(c) The apparent w(z) of the Native branch stored by Step 03-14.

Inputs:
  data/raw/desi_bao/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt
  results/step_03_14_single_background_joint_fit.json
Output:
  results/outputs/step_04_desi_dr2_chronometric_cpl.json
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import integrate, optimize

STEP_DIR = Path(__file__).resolve().parent
REPO_ROOT = STEP_DIR.parent.parent
sys.path.insert(0, str(STEP_DIR))
sys.path.insert(0, str(REPO_ROOT))

from c0_common import TEPLogger, print_status, set_step_logger  # noqa: E402
import step_03_14_single_background_joint_fit as s0314  # noqa: E402

STEP_ID = "step_04_desi_dr2_chronometric_cpl"
OUTPUT_PATH = REPO_ROOT / "results" / "outputs" / f"{STEP_ID}.json"
S0314_PATH = REPO_ROOT / "results" / "step_03_14_single_background_joint_fit.json"
DESI_DIR = REPO_ROOT / "data" / "raw" / "desi_bao"

EPS_SN_KERNEL = 0.89
Z_T_SN = 5.0
N_T_SN = 2.0
Z_PROJ = (0.02, 2.33)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ data
def load_desi():
    rows = [ln.split() for ln in (DESI_DIR / "desi_gaussian_bao_ALL_GCcomb_mean.txt").read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]
    z = np.array([float(r[0]) for r in rows])
    y = np.array([float(r[1]) for r in rows])
    q = [r[2] for r in rows]
    cov = np.loadtxt(DESI_DIR / "desi_gaussian_bao_ALL_GCcomb_cov.txt")
    return z, y, q, cov, np.linalg.inv(cov)


def bao_chi2(DMf, DHf, data):
    """BAO chi^2 with the ruler normalisation alpha = c/(H0 r_d) profiled analytically.
    DMf, DHf return dimensionless D_M H0/c and D_H H0/c."""
    z, y, q, _, ic = data
    p = []
    for zi, qi in zip(z, q):
        DM, DH = float(DMf(zi)), float(DHf(zi))
        p.append({"DM_over_rs": DM, "DH_over_rs": DH, "DV_over_rs": (zi * DM**2 * DH) ** (1.0 / 3.0)}[qi])
    p = np.array(p)
    alpha = float(p @ ic @ y) / float(p @ ic @ p)
    r = y - alpha * p
    return float(r @ ic @ r), alpha


def cpl_background(om, w0, wa, zmax=2.5, n=5001):
    zz = np.linspace(0.0, zmax, n)
    zp = 1.0 + zz
    de = zp ** (3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * zz / zp)
    E = np.sqrt(om * zp**3 + (1.0 - om) * de)
    dc = integrate.cumulative_trapezoid(1.0 / E, zz, initial=0.0)
    return zz, dc, E


def sn_kernel_background(eps, zT=Z_T_SN, nT=N_T_SN, zmax=2.5, n=5001):
    zz = np.linspace(0.0, zmax, n)
    integrand = (1.0 + zz) ** -1.5 * (1.0 + eps * np.log1p(zz) * np.exp(-((zz / zT) ** nT)))
    dc = integrate.cumulative_trapezoid(integrand, zz, initial=0.0)
    return zz, dc, 1.0 / integrand


def chi2_from_grid(zz, dc, E, data, log_interp=False):
    if log_interp:
        f = lambda zi, arr: np.interp(np.log1p(zi), np.log1p(zz), arr)
    else:
        f = lambda zi, arr: np.interp(zi, zz, arr)
    return bao_chi2(lambda zi: f(zi, dc), lambda zi: 1.0 / f(zi, E), data)


# ------------------------------------------------------------------ run
def run() -> dict:
    log_dir = REPO_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger(STEP_ID, log_file_path=log_dir / f"{STEP_ID}.log")
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}: DESI DR2 BAO — Native unified background and CPL projection", "TITLE")

    data = load_desi()
    n_bao = len(data[1])
    s0314j = json.loads(S0314_PATH.read_text(encoding="utf-8"))
    joint = s0314j["fits"]["DESI_DR2"]["SN+BAO+CMB"]
    nat = joint["Native"]
    p_nat = [nat["params"][k] for k in ("Om", "eps", "zT")]

    # ---------------- (a) BAO-only chi^2
    bao = {}

    def lcdm_c2(om):
        return chi2_from_grid(*cpl_background(om, -1.0, 0.0), data)[0]

    r = optimize.minimize_scalar(lcdm_c2, bounds=(0.15, 0.6), method="bounded", options={"xatol": 1e-7})
    c2, a = chi2_from_grid(*cpl_background(r.x, -1.0, 0.0), data)
    bao["LCDM_Om_free"] = {"chi2": c2, "n_params": 2, "Omega_m": float(r.x), "alpha_c_over_H0rd": a}

    def cpl_c2(q):
        return chi2_from_grid(*cpl_background(0.305, q[0], q[1]), data)[0]

    best = None
    for x0 in ([-0.8, -0.6], [-1.0, 0.0], [-0.6, -1.2]):
        rr = optimize.minimize(cpl_c2, x0, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-10, "maxiter": 8000})
        if best is None or rr.fun < best.fun:
            best = rr
    c2, a = chi2_from_grid(*cpl_background(0.305, *best.x), data)
    bao["CPL_Om0p305_w0wa_free"] = {"chi2": c2, "n_params": 3, "w0": float(best.x[0]), "wa": float(best.x[1]),
                                    "alpha_c_over_H0rd": a}

    c2, a = chi2_from_grid(*sn_kernel_background(EPS_SN_KERNEL), data)
    bao["SN_kernel_eps0p89_fixed"] = {"chi2": c2, "n_params": 1, "eps": EPS_SN_KERNEL, "z_T": Z_T_SN,
                                      "alpha_c_over_H0rd": a}
    r = optimize.minimize_scalar(lambda e: chi2_from_grid(*sn_kernel_background(e), data)[0],
                                 bounds=(0.0, 5.0), method="bounded", options={"xatol": 1e-7})
    c2, a = chi2_from_grid(*sn_kernel_background(r.x), data)
    bao["SN_kernel_eps_free"] = {"chi2": c2, "n_params": 2, "eps": float(r.x), "z_T": Z_T_SN, "alpha_c_over_H0rd": a}

    zg, dC, e_nat = s0314.background("Native", p_nat)
    c2, a = chi2_from_grid(zg, dC, e_nat, data, log_interp=True)
    bao["Native_joint_best_fit"] = {"chi2": c2, "n_params": 4, "params": nat["params"], "alpha_c_over_H0rd": a,
                                    "note": "Native parameters fixed at the Step 03-14 Pantheon+ + DESI DR2 + Planck "
                                            "theta* joint best fit (Om, eps, z_T counted as fitted parameters); alpha profiled on BAO."}
    for k, v in bao.items():
        v["dof"] = n_bao - v["n_params"]
        v["AIC"] = v["chi2"] + 2 * v["n_params"]
        v["dchi2_vs_LCDM"] = v["chi2"] - bao["LCDM_Om_free"]["chi2"]
        print_status(f"  BAO-only {k:28s} chi2={v['chi2']:8.2f} dof={v['dof']:2d} AIC={v['AIC']:8.2f}", "INFO")

    # ---------------- (b) CPL projection of the Native best-fit background (D_M and D_H)
    zz = np.linspace(Z_PROJ[0], Z_PROJ[1], 120)
    E_t = np.interp(np.log1p(zz), np.log1p(zg), e_nat)
    dM_t = np.interp(np.log1p(zz), np.log1p(zg), dC)
    projections = {}
    for om in (p_nat[0], 0.305, 0.315):
        def model(w0, wa):
            zc, dc, E = cpl_background(om, w0, wa, zmax=2.4, n=4001)
            return np.interp(zz, zc, E), np.interp(zz, zc, dc)

        def loss(q):
            w0, wa, s = q
            if s <= 0:
                return 1e9
            E, dc = model(w0, wa)
            return float(np.mean(np.log(s * dc / dM_t) ** 2) + np.mean(np.log(E / (s * E_t)) ** 2))

        rr = optimize.minimize(loss, [-0.9, -0.3, 1.0], method="Nelder-Mead",
                               options={"maxiter": 8000, "xatol": 1e-7, "fatol": 1e-14})
        w0, wa, s = [float(x) for x in rr.x]
        E, dc = model(w0, wa)
        rDM = np.log(s * dc / dM_t)
        rDH = np.log(E / (s * E_t))
        zc = None
        if abs(wa) > 1e-9:
            oma = (-1.0 - w0) / wa
            if 0.0 < oma < 1.0:
                zc = oma / (1.0 - oma)
        key = f"Omega_m_{om:.4f}"
        projections[key] = {
            "Omega_m": om, "w0": w0, "wa": wa, "ruler_scale": s,
            "rms_percent_DM_DH": 100.0 * math.sqrt(rr.fun / 2.0),
            "max_abs_percent_DM": 100.0 * float(np.max(np.abs(rDM))),
            "max_abs_percent_DH": 100.0 * float(np.max(np.abs(rDH))),
            "cpl_w_equals_minus1_crossing_z": zc,
            "quadrant_w0_gt_m1_wa_lt_0": bool(w0 > -1.0 and wa < 0.0),
            "optimizer_converged": bool(rr.success),
        }
        print_status(f"  Native -> CPL at Om={om:.4f}: w0={w0:+.3f}, wa={wa:+.3f} "
                     f"(D_M+D_H rms {projections[key]['rms_percent_DM_DH']:.3f}%)", "INFO")

    # ---------------- (c) stored apparent w(z) of the Native branch
    w_app = s0314j["apparent_w_DR2_joint"]["Native"]

    payload = {
        "step": STEP_ID,
        "title": "DESI DR2 BAO: unified Native background, SN-sector kernel, and CPL projection",
        "status": "completed",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": {
            "desi_dr2_mean_sha256": _sha256(DESI_DIR / "desi_gaussian_bao_ALL_GCcomb_mean.txt"),
            "desi_dr2_cov_sha256": _sha256(DESI_DIR / "desi_gaussian_bao_ALL_GCcomb_cov.txt"),
            "n_desi_dr2_bao_rows": n_bao,
            "step_03_14_json": str(S0314_PATH.relative_to(REPO_ROOT)),
        },
        "bao_only_chi2_full_covariance": bao,
        "step_03_14_joint_SN_BAO_CMB": {
            "Native": {"params": nat["params"], "chi2": nat["chi2"], "parts": nat["parts"],
                       "dchi2_vs_LCDM": nat["dchi2_vs_LCDM"], "dAIC_vs_LCDM": nat["dAIC_vs_LCDM"]},
            "LCDM": {"params": joint["LCDM"]["params"], "chi2": joint["LCDM"]["chi2"], "parts": joint["LCDM"]["parts"]},
        },
        "native_cpl_projection_DM_DH": projections,
        "native_apparent_w_z_step_03_14": w_app,
        "interpretation": (
            "The DESI-facing TEP background is the unified Native branch of Step 03-14. Its CPL projection lies in "
            "the w0 > -1, wa < 0 quadrant for Omega_m >= 0.305 and its apparent w(z) crosses -1 near z ~ 1, the "
            "same sign pattern as the DESI DR2 evolving-dark-energy preference, with smaller amplitude. The "
            "eps ~ 0.89 line-of-sight kernel is the supernova-sector distance law and is not a standard-ruler BAO "
            "background."
        ),
    }
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print_status(f"Wrote {OUTPUT_PATH}", "SUCCESS")
    return payload


def main() -> None:
    run()


if __name__ == "__main__":
    main()

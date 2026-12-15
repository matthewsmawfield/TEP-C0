#!/usr/bin/env python3
"""
Step 03.14b: Parametric-bootstrap calibration of the Native-vs-LCDM
likelihood-ratio improvement (issues.md #12).

The Step 03-14 joint fit (Pantheon+ x DESI DR2 BAO x Planck theta*) gives
dchi2 = -8.055 for the Native model relative to LCDM with two extra shape
parameters (eps, z_T). The previously quoted "SNR = 2.84 sigma" was just
sqrt(8.055), which is invalid for a 2-parameter nested comparison. The
usual Wilks chi2(df=2) reference (p = 0.0178, ~2.10 sigma) is itself only
an approximation because z_T is unidentified when eps = 0, so the
regularity conditions fail. This step measures the null distribution of
dchi2 directly:

  1. Synthetic SN+BAO+CMB datasets are generated under the ARCHIVED LCDM
     joint best fit (the null), using the full Pantheon+ stat+sys
     covariance Cholesky, the DESI DR2 covariance, and the Planck theta*
     Gaussian error.
  2. Both LCDM and Native are refit on every realization with the same
     strictly bounded optimizer family as production (differential
     evolution + bounded polish), with a documented reduced DE budget.
     A reduced budget can only under-minimize on the null, which
     shrinks the null dchi2 and therefore makes the resulting p-value
     CONSERVATIVE.
  3. p_boot uses the plus-one rule. The Gaussian-equivalent sigma is
     reported alongside the Wilks df=2 reference and dAIC.

Output: results/step_03_14b_native_lrt_bootstrap.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize
from scipy.stats import chi2 as chi2_dist, norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import scripts.steps.step_03_14_single_background_joint_fit as S

N_BOOT = int(sys.argv[1]) if len(sys.argv) > 1 else 200
SEED = 31415
DE_KW_LCDM = dict(maxiter=100, popsize=10, tol=1e-8, polish=False)
DE_KW_NATIVE = dict(maxiter=150, popsize=10, tol=1e-8, polish=False)
OBSERVED_DCHI2 = 8.05531250057129      # archived step_03_14 joint DR2 value


def fast_fit(model, sn, bao, use, theta_obs, de_kw, seed):
    """Mirror of S.fit with a configurable DE budget and a simulated theta*."""
    spec = S.SPECS[model]
    need_alpha = ("BAO" in use) or ("CMB" in use)
    bounds = list(spec["bounds"]) + ([S.ALPHA_B] if need_alpha else [])
    n_par = len(spec["names"])

    def f(v):
        if not S._within_bounds(v, bounds, tol=1e-12):
            return 1e12
        p = v[:n_par]
        a = v[-1] if need_alpha else 30.0
        try:
            z, dC, e = S.background(model, p)
        except (ValueError, FloatingPointError):
            return 1e12
        tot = 0.0
        if "SN" in use:
            tot += S.chi2_sn(sn, z, dC)
        if "BAO" in use:
            tot += S.chi2_bao(bao, z, dC, e, a)
        if "CMB" in use:
            tot += ((S.theta100(dC, a) - theta_obs) / S.THETA100_ERR) ** 2
        return tot if np.isfinite(tot) else 1e12

    de = differential_evolution(f, bounds, seed=seed, **de_kw)
    x, fun, _meth, _res = S._bounded_polish(f, de.x, bounds, fast=True)
    if fun > float(de.fun):
        x = np.clip(de.x, [b[0] for b in bounds], [b[1] for b in bounds])
        fun = float(de.fun)
    return float(fun), np.asarray(x, dtype=float)


def simulate(sn, bao, z, dC, e_eff, alpha, rng):
    """One synthetic joint dataset under the LCDM best-fit background."""
    # SN: model magnitude shape + correlated noise; the absolute-magnitude
    # offset is profiled out exactly as in production, so any constant works.
    mu_shape = 5 * np.log10((1 + sn["zhel"]) * S.interp(sn["z"], z, dC))
    xi = rng.standard_normal(sn["n"])
    mb_sim = mu_shape + (sn["L"] @ xi)
    sn_sim = dict(sn)
    sn_sim["mb"] = mb_sim
    # BAO: correlated Gaussian around the LCDM theory vector
    theo = S.bao_theory(bao, z, dC, e_eff, alpha)
    cov = np.loadtxt(ROOT / "data" / "raw" / "desi_bao"
                     / "desi_gaussian_bao_ALL_GCcomb_cov.txt")
    Lb = np.linalg.cholesky(cov)
    val_sim = theo + Lb @ rng.standard_normal(bao["n"])
    bao_sim = dict(bao)
    bao_sim["val"] = val_sim
    # CMB theta*
    theta_sim = float(S.theta100(dC, alpha) + S.THETA100_ERR * rng.standard_normal())
    return sn_sim, bao_sim, theta_sim


def main():
    t0 = time.time()
    sn = S.load_pantheon()
    bao = S.load_desi("DR2")
    arch = json.loads((ROOT / "results" / "step_03_14_single_background_joint_fit.json").read_text())
    j = arch["fits"]["DESI_DR2"]["SN+BAO+CMB"]
    om0 = j["LCDM"]["params"]["Om"]
    alpha0 = j["LCDM"]["alpha_c_over_H0rd"]
    chi2_lcdm_obs = j["LCDM"]["chi2"]
    chi2_native_obs = j["Native"]["chi2"]

    z, dC, e_eff = S.background("LCDM", [om0])
    use = ("SN", "BAO", "CMB")
    rng = np.random.default_rng(SEED)

    null_dchi2 = np.full(N_BOOT, np.nan)
    eps_hits_lo = 0
    fails = 0
    for b in range(N_BOOT):
        try:
            sn_s, bao_s, th_s = simulate(sn, bao, z, dC, e_eff, alpha0, rng)
            chi_l, _x_l = fast_fit("LCDM", sn_s, bao_s, use, th_s,
                                   DE_KW_LCDM, seed=SEED + 10 * b + 1)
            chi_n, x_n = fast_fit("Native", sn_s, bao_s, use, th_s,
                                  DE_KW_NATIVE, seed=SEED + 10 * b + 2)
            null_dchi2[b] = chi_l - chi_n
            if abs(x_n[1] - S.SPECS["Native"]["bounds"][1][0]) < 1e-4:
                eps_hits_lo += 1
        except Exception as exc:  # noqa: BLE001 - recorded, not swallowed
            fails += 1
            print(f"[boot {b}] FAILED: {exc}", flush=True)
        if (b + 1) % 20 == 0:
            print(f"[boot {b + 1}/{N_BOOT}] elapsed {time.time() - t0:.0f}s", flush=True)

    ok = np.isfinite(null_dchi2)
    vals = null_dchi2[ok]
    n_ok = int(ok.sum())
    p_boot = (1.0 + float(np.sum(vals >= OBSERVED_DCHI2))) / (n_ok + 1.0)
    sigma_boot = float(-norm.ppf(p_boot)) if p_boot < 1 else float("inf")

    wilks_p = float(chi2_dist.sf(OBSERVED_DCHI2, df=2))
    wilks_sigma = float(-norm.ppf(wilks_p))

    out = dict(
        step="step_03_14b_native_lrt_bootstrap",
        issue="issues.md #12",
        observed=dict(
            dchi2=float(OBSERVED_DCHI2),
            chi2_LCDM=float(chi2_lcdm_obs),
            chi2_Native=float(chi2_native_obs),
            delta_k=2,
            dAIC=-4.05531250057129,
            invalid_sqrt_conversion_sigma=float(np.sqrt(OBSERVED_DCHI2)),
        ),
        bootstrap=dict(
            n_requested=N_BOOT,
            n_ok=n_ok,
            n_failed=fails,
            seed=SEED,
            null="data simulated under archived LCDM joint best fit; "
                  "both models refit per realization",
            optimizer=(
                "same bounded DE + bounded polish family as production with "
                f"reduced budget LCDM {DE_KW_LCDM} Native {DE_KW_NATIVE}; "
                "under-minimization on the null shrinks null dchi2, so the "
                "reported p-value is conservative"
            ),
            null_dchi2=vals.tolist(),
            null_dchi2_median=float(np.median(vals)),
            null_dchi2_mean=float(np.mean(vals)),
            null_dchi2_max=float(np.max(vals)),
            null_dchi2_q95=float(np.quantile(vals, 0.95)),
            null_dchi2_q99=float(np.quantile(vals, 0.99)),
            n_null_exceeding_observed=int(np.sum(vals >= OBSERVED_DCHI2)),
            p_boot=p_boot,
            gaussian_equivalent_sigma=sigma_boot,
            native_eps_lower_bound_hits=eps_hits_lo,
        ),
        wilks_reference=dict(
            df=2,
            p_value=wilks_p,
            gaussian_equivalent_sigma=wilks_sigma,
            caveat="z_T unidentified at eps=0; regular Wilks conditions fail, "
                   "so the bootstrap calibration is primary",
        ),
        conclusion="",
        runtime_s=time.time() - t0,
    )
    out["conclusion"] = (
        f"Native-vs-LCDM dchi2 = {OBSERVED_DCHI2:.2f} (2 extra shape params). "
        f"Parametric bootstrap under LCDM: p = {p_boot:.4f} "
        f"({sigma_boot:.2f} sigma Gaussian-equivalent), "
        f"Wilks chi2(df=2) reference p = {wilks_p:.4f} ({wilks_sigma:.2f} sigma). "
        "The invalid sqrt(dchi2) = 2.84 sigma conversion is withdrawn."
    )

    path = ROOT / "results" / "step_03_14b_native_lrt_bootstrap.json"
    path.write_text(json.dumps(out, indent=1))
    print(out["conclusion"], flush=True)
    print("wrote", path, flush=True)


if __name__ == "__main__":
    main()

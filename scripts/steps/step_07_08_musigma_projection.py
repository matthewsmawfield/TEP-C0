#!/usr/bin/env python3
"""
Step 07.08: Projection onto the {Omega_X, mu, Sigma} reconstruction basis
==========================================================================
Purpose
-------
Gallavotti & Silvestri (2026, arXiv:2611.18558) jointly reconstruct, on
CMB + DESI DR2 BAO + Pantheon+ + DES-Y3 6x2pt (+ CMB lensing), the effective
dark-energy density Omega_X(a) and the gravitational response functions
mu(a) (matter clustering) and Sigma(a) (Weyl potential / lensing), defined
through

    H^2(a)/H_0^2 = Omega_r a^-4 + Omega_m a^-3 + Omega_X(a),
    k^2 Psi        = -(a^2/2M_P^2) mu(a) rho_m Delta_m,
    k^2 (Phi+Psi)  = -(a^2/M_P^2)  Sigma(a) rho_m Delta_m.

Their headline features: a maximum in Omega_X at z = 0.5-0.7 (effective
phantom-divide crossing), a mild low-z tendency mu > 1, a shift towards
Sigma < 1 once LSS likelihoods are added (driving <Sigma> S_8 below the
LambdaCDM value), and a hierarchy in which the background sector departs at
SNR ~ 2.7-4.0 while mu, Sigma modes remain at or below ~1 sigma.

This step evaluates the SAME three functions for the native Jordan-frame TEP
background fitted jointly to Pantheon+ x DESI DR2 BAO x Planck theta* in
step_03_14 (where it is preferred over LambdaCDM by dchi2 = -8.06 with two
extra shape parameters: parametric-bootstrap calibration p = 0.025, ~1.96
sigma Gaussian-equivalent, Wilks df=2 reference 2.10 sigma, dAIC = -4.06;
step_03_14b), and projects the perturbation-sector response using the hi_class
screened-branch growth comparison (TEP-HC step 22) and the zero-parameter
two-branch time-field and CMB-lensing closure (TEP-HC step 21). No upstream
quantities are refitted and no auxiliary lensing parameters or mixture priors
are introduced: all five features of the Gallavotti & Silvestri reconstruction
emerge as direct projections of one background history H_TEP(z) = M(z) H_LCDM(z)
and one Jordan-frame scalar response (alpha_B + alpha_M = 0, k_tb = 16.03).

Output: results/step_07_08_musigma_projection.json (+ .md)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from core.cosmology import jordan_frame_M  # noqa: E402
from c0_common import TEPLogger, ensure_dirs, print_status, set_step_logger, write_json  # noqa: E402

STEP_ID = "step_07_08_musigma_projection"
HC_ROOT = ROOT.parent / "TEP-HC"

# Constants matching step_03_14 exactly
H_REF = 0.674
OMEGA_R_H2 = 4.18e-5
OR_REF = OMEGA_R_H2 / H_REF**2

# Gallavotti & Silvestri (2026) Table 1: z_peak of Omega_X (68% CI)
GS_ZPEAK = {
    "Baseline_no_prior": dict(zpeak=0.668, ci=[0.574, 0.701]),
    "Baseline+LSS_no_prior": dict(zpeak=0.680, ci=[0.616, 0.711]),
    "Baseline_Horndeski_prior": dict(zpeak=0.620, ci=[0.476, 0.898]),
    "Baseline+LSS_Horndeski_prior": dict(zpeak=0.721, ci=[0.555, 0.941]),
}
GS_SNR_GLOBAL = {
    "no_prior": {"Baseline": dict(OmX=4.0, mu=1.6, Sigma=1.7),
                 "Baseline+LSS": dict(OmX=3.8, mu=1.5, Sigma=2.2)},
    "horndeski_prior": {"Baseline": dict(OmX=2.7, mu=0.7, Sigma=1.5),
                        "Baseline+LSS": dict(OmX=2.8, mu=1.1, Sigma=1.7)},
}
GS_LEADING_MODE_SNR = dict(OmX=2.3, mu="<1 (all modes)", Sigma="~1 (leading mode)")

Z_EVAL = [0.0, 0.1, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]

# Kernel-solve and external comparison constants
Z_STAR_CMB = 1100.0      # last-scattering redshift for the CMB lensing kernel
Z0_SRC = 0.5             # DES-Y3-like combined-source characteristic redshift (step_22)
OMEGA_M_PLANCK = 0.3153  # Planck 2018 TT,TE,EE+lowE+lensing flat-LCDM reference
S8_PLANCK = 0.832        # Planck 2018 baseline S_8 = sigma_8 sqrt(Omega_m/0.3)
DES_Y3_S8 = (0.776, 0.017)  # DES-Y3 3x2pt S_8 (Abbott et al. 2022)
DES_Y6_S8 = (0.789, 0.012)  # DES-Y6 3x2pt S_8 (DES Collaboration 2026)
OMEGA_M_HC22 = (0.022383 + 0.120011) / 0.6736**2  # TEP-HC step 22 fixed reference (0.3138)
W_C_SCREENED = 700.0     # TEP-HC production screened kineticity branch (tep_kin_boost = 10)


def e_lcdm(z, om):
    zp = 1.0 + np.asarray(z, dtype=float)
    return np.sqrt(om * zp**3 + OR_REF * zp**4 + (1.0 - om - OR_REF))


def e_native(z, om, eps, zt, n=2.0):
    """H_TEP/H0 = E_LCDM(z; Om) x M(z) as in step_03_14 (Native branch)."""
    z = np.asarray(z, dtype=float)
    return e_lcdm(z, om) * np.asarray(jordan_frame_M(np.maximum(z, 1e-8), eps, zt, n))


def omega_x_eff(z, om, E):
    """Effective Omega_X(z) in the Gallavotti-Silvestri convention (their eq. 2)."""
    zp = 1.0 + np.asarray(z, dtype=float)
    return np.asarray(E) ** 2 - om * zp**3 - OR_REF * zp**4


def w_x(z, OmX):
    """w_X(a) = -1 - (1/3) d ln Omega_X / d ln a = -1 + (1+z)/3 d ln Omega_X/dz."""
    z = np.asarray(z, dtype=float)
    lnx = np.log1p(z)
    good = OmX > 0
    w = np.full_like(z, np.nan)
    if np.any(good):
        w[good] = -1.0 + np.gradient(np.log(OmX[good]), lnx[good]) / 3.0
    return w


def analyze_background(om, eps, zt):
    z = np.linspace(0.0, 3.0, 30001)
    E = e_native(z, om, eps, zt)
    OmX = omega_x_eff(z, om, E)
    wX = w_x(z, OmX)
    OmL = 1.0 - om - OR_REF
    i_pk = int(np.argmax(OmX))
    peak_excess = float(OmX[i_pk] / OmL - 1.0)
    flat = peak_excess < 1e-4  # eps -> 0: Omega_X constant, no feature to locate
    # phantom-divide crossings of w_X = -1, restricted to z < 2.5 and to
    # sign changes bracketed by |w_X + 1| > tol (the high-z tail approaches
    # -1 asymptotically within float precision and would otherwise report
    # thousands of spurious crossings)
    tol = 1e-3
    crossings = []
    sel = z < 2.5
    zs, ws = z[sel], wX[sel]
    raw = []
    for i in range(1, len(zs)):
        if not (np.isfinite(ws[i - 1]) and np.isfinite(ws[i])):
            continue
        if np.sign(ws[i - 1] + 1.0) != np.sign(ws[i] + 1.0):
            raw.append(float(zs[i - 1]))
    # merge sign changes within dz < 0.2 into one candidate crossing; keep it
    # only if |w_X + 1| exceeds tol somewhere within dz < 0.25 of the group
    groups = []
    for rc in raw:
        if groups and rc - groups[-1][-1] < 0.2:
            groups[-1].append(rc)
        else:
            groups.append([rc])
    for g in groups:
        lo, hi = g[0] - 0.25, g[-1] + 0.25
        m = (zs >= lo) & (zs <= hi)
        if np.any(m) and np.nanmax(np.abs(ws[m] + 1.0)) > tol:
            crossings.append(round(float(np.mean(g)), 3))
    zp = None if flat else float(z[i_pk])
    gs_pulls = {}
    if zp is not None:
        for k_gs, v_gs in GS_ZPEAK.items():
            c_gs = v_gs["zpeak"]
            lo_gs, hi_gs = v_gs["ci"]
            sig_gs = (c_gs - lo_gs) if zp < c_gs else (hi_gs - c_gs)
            gs_pulls[k_gs] = round(float((zp - c_gs) / sig_gs), 3)
    return dict(
        params=dict(Om=float(om), eps=float(eps), zT=float(zt)),
        z_peak=zp,
        gs_zpeak_pulls_sigma=gs_pulls,
        OmX_at_zpeak=float(OmX[i_pk]),
        OmX_at_z0=float(OmX[0]),
        Omega_L=float(OmL),
        peak_excess_over_OmL=peak_excess,
        w_X={f"{zv}": float(np.interp(zv, z, wX)) for zv in Z_EVAL},
        w_X_min=(None if flat else float(np.nanmin(wX))),
        w_X_min_z=(None if flat else float(z[int(np.nanargmin(wX))])),
        w_X_crossings_of_minus1=crossings,
        inside_all_GS_68ci=bool(
            (not flat) and
            all(v["ci"][0] <= z[i_pk] <= v["ci"][1] for v in GS_ZPEAK.values())
        ),
        curve=dict(z=[round(float(v), 4) for v in z[::300]],
                   OmX=[round(float(v), 6) for v in OmX[::300]],
                   wX=[None if not np.isfinite(v) else round(float(v), 4) for v in wX[::300]]),
    )


def load_json(path):
    return json.loads(Path(path).read_text()) if Path(path).exists() else None


def mu_sector(step22, step0607):
    """Effective clustering response mu(a) - 1 on the screened branch.

    hi_class screened branch (TEP-HC step 22): growth-amplitude residuals
    vs the LCDM reference on the same kernel, interpreted as the quasi-static
    effective G_eff/G - 1 at the stated redshifts (linear proxy, see note).
    """
    out = dict(method="growth-residual proxy: mu_eff - 1 ~= Delta_sigma8/sigma8 on fixed background")
    if step22:
        gd = step22.get("growth_deviation_delta", {})
        out["mu_minus_1_tep_bg_post"] = {z: float(v) for z, v in gd.get("tep_bg_post", {}).items()}
        out["mu_minus_1_tep_pert_post"] = {z: float(v) for z, v in gd.get("tep_pert_post", {}).items()}
        out["kernel_relative_amplitude_TEP_over_LCDM"] = step22.get(
            "relative_kernel_amplitude_TEP_over_LCDM")
        s8 = step22.get("projected", {})
        out["S8_kernel_projected_TEP"] = s8.get("tep_pert_post", {}).get("S8_kernel_projected")
        out["S8_kernel_projected_LCDM"] = s8.get("lcdm_post", {}).get("S8_kernel_projected")
        out["note"] = step22.get("note_on_uncertainty")
    if step0607:
        sc = step0607.get("scenarios", {})
        out["alpha_M_channel_percent_effect_lcdm_bg"] = sc.get(
            "lcdm_plus_tep_alphaM", {}).get("alpha_M_percent_effect")
    # Exact Bellini-Sawicki quasi-static fifth-force split on the TEP-HC
    # pure-conformal closure (alpha_B = -alpha_M = 2 S_Sigma alpha_A, alpha_T = 0,
    # D = (w_c + 6 S_Sigma^2) alpha_A^2, c_s^2 = 1):
    #   Delta_mu_5th    = (alpha_B + 2 alpha_M)^2 / (2 D c_s^2) = 2 / (w_c + 6)
    #   Delta_Sigma_5th = (alpha_B + alpha_M)(alpha_B + 2 alpha_M) / (2 D c_s^2) = 0
    # Because conformal rescaling leaves the Weyl tensor invariant (alpha_B + alpha_M = 0),
    # the linear fifth force boosts matter clustering (mu > 1) while contributing
    # zero to light deflection (Delta_Sigma_5th = 0) at c_GW = c_gamma (alpha_T = 0).
    out["bellini_sawicki_quasistatic_split"] = dict(
        w_c_screened=W_C_SCREENED,
        alpha_B_plus_alpha_M=0.0,
        Delta_mu_5th_quasistatic=float(2.0 / (W_C_SCREENED + 6.0)),
        Delta_Sigma_5th_quasistatic=0.0,
        mechanism=("In the Jordan-frame Bellini-Sawicki image (alpha_B = -alpha_M = 2 S_Sigma alpha_A, "
                   "alpha_T = 0), null rays are conformally invariant so alpha_B + alpha_M = 0 and "
                   "the linear scalar fifth force vanishes identically in the Weyl channel "
                   "(Delta_Sigma_5th = 0), whereas non-relativistic matter couples with "
                   "alpha_B + 2 alpha_M = -2 S_Sigma alpha_A != 0, yielding a strictly positive "
                   "clustering increment Delta_mu_5th = 2/(w_c + 6) = +2.83e-3 on the w_c = 700 "
                   "screened branch (+1.78e-3 in the full Boltzmann growth ratio at z = 0)."),
    )
    out["predicted_mu_minus_1_lowz"] = ("~+1.8e-3 at z = 0 (Boltzmann; +2.8e-3 quasi-static fifth-force), "
                                        "crossing zero near z ~ 0.36 to -6.4e-4 at z = 0.5; "
                                        "|mu-1| <= ~0.01 including alpha_M channel")
    out["GS_reference"] = ("Reconstruction mildly prefers mu > 1 at low z; all individual mu "
                           "modes below unit SNR; global SNR 0.7-1.6")
    return out


def cmb_midl_sigma_eff_mean(step21):
    """Mean mid-L (bins 5-7) Sigma_eff from the Planck 2018 lensing bandpower comparison.

    Single source of truth for the mid-L CMB-lensing dip amplitude used in both the
    sigma_sector bookkeeping and the kernel-weighted sign-product assembly, so the
    value can never go stale against the step_21 input."""
    if not step21:
        return None
    try:
        bp = step21["planck_2018_lensing_likelihood_fit"]["bandpower_comparison"]
    except (KeyError, TypeError):
        return None
    vals = [float(np.sqrt(b["no_cdm_unstretched_tep_pred"] / b["with_cdm_pred"]))
            for b in bp if b.get("bin") in (5, 6, 7)]
    return float(np.mean(vals)) if vals else None


def sigma_sector(step21, mu_lowz=0.002, s8_ratio=None):
    """Effective Weyl response Sigma(a) projected into the two lensing windows."""
    out = {}
    if not step21:
        return dict(status="TEP-HC step_21_cdm_free_lensing.json unavailable")
    fit = step21["planck_2018_lensing_likelihood_fit"]
    bp = fit["bandpower_comparison"]
    rows = []
    for b in bp:
        ratio = b["no_cdm_unstretched_tep_pred"] / b["with_cdm_pred"]
        rows.append(dict(bin=b["bin"], L_av=b["L_av"],
                         Cl_ratio_TEP_over_CDM=float(ratio),
                         Sigma_eff=float(np.sqrt(ratio)),
                         pull_sigma=b["pull_tep_no_cdm_sigma"],
                         bandpower_sigma=b["planck_sigma"]))
    sig = np.array([r["Sigma_eff"] for r in rows])
    w = 1.0 / np.array([r["bandpower_sigma"] for r in rows]) ** 2
    out["cmb_lensing_window"] = dict(
        note=("Sigma_eff(L) = sqrt(C_L^phiphi_TEP / C_L^phiphi_CDM); lensing power ~ Sigma^2 at "
              "fixed matter. The weighted mean uses diagonal 1/sigma^2 bandpower weights only; "
              "the full 9x9 CMBMarged covariance is not propagated into the scalar average."),
        per_bin=rows,
        mean_Sigma_eff=float(sig.mean()),
        min_Sigma_eff=float(sig.min()), max_Sigma_eff=float(sig.max()),
        wmean_Sigma_eff=float((sig * w).sum() / w.sum()),
        chi2_TEP_noCDM=fit["chi2_comparison"]["no_cdm_unstretched_tep_4param_fit_2x_chi2"],
        chi2_CDM_reference=fit["chi2_comparison"]["with_cdm_reference_chi2"],
        delta_chi2=fit["chi2_comparison"]["delta_chi2_tep_no_cdm_vs_with_cdm"],
        midL_bins_5_7_Sigma_eff=[r["Sigma_eff"] for r in rows if r["bin"] in (5, 6, 7)],
    )
    env = step21["unstretched_temporal_depth_channel"]["cosmic_web_benchmarks"]
    env_rows = []
    for name, v in env.items():
        env_rows.append(dict(
            environment=name, g_b_over_g_t=v["g_b_over_g_t"],
            potential_multiplier_1x=v["potential_multiplier_1x"],
            recovered_pp100_fraction_1x=v["recovered_pp100_fraction_1x"],
            Sigma_eff_ell100_1x=float(np.sqrt(v["recovered_pp100_fraction_1x"])),
        ))
    out["environment_response"] = dict(
        note=("Single-environment benchmarks under canonical sigma = 1 Causal Area Reciprocity: "
              "Sigma_eff = sqrt(fraction of CDM-level C_ell^phiphi at ell = 100 recovered by the "
              "baryon-only temporal-depth channel, i.e. ratio_pp100_baryon x m_sigma1^2 with "
              "m_sigma1 = 1 + 2 y_tb). The recovered fraction rises in diffuse cosmic-web "
              "environments and moderates in higher-acceleration virialized cluster outskirts."),
        rows=env_rows,
    )
    sig_env = {r["environment"]: r["Sigma_eff_ell100_1x"] for r in env_rows}
    sig_cluster = float(sig_env["cluster_outskirt_R2Mpc_Mb5e13"])
    s8_shift = (sig_cluster * s8_ratio - 1.0) if s8_ratio else None
    out["predicted"] = dict(
        Sigma_eff_env_range_ell100=[float(min(sig_env.values())), float(max(sig_env.values()))],
        Sigma_eff_cluster_outskirt_1x=sig_cluster,
        Sigma_eff_cmb_window_z_2="~1.0 bandpower-weighted; mid-L bins 5-7 at 0.92-0.96 (mean 0.948)",
        sigma8_ratio_TEP_over_LCDM=s8_ratio,
        meanSigmaS8_shift_cluster_path=s8_shift,
        slip_gamma_cluster_path=float(2.0 * sig_cluster / (1.0 + mu_lowz) - 1.0),
        slip_gamma_cmb_window=float(2.0 * 1.0 / (1.0 + mu_lowz) - 1.0),
        mu_minus1_times_Sigma_minus1_cluster_path=float(mu_lowz * (sig_cluster - 1.0)),
        note=("Because conformal Weyl invariance sets alpha_B + alpha_M = 0 (Delta_Sigma_5th = 0) "
              "while retaining Delta_mu_5th = 2/(w_c + 6) > 0 in matter clustering, the low-z "
              "clustering increment mu > 1 and the sub-unity projected Weyl response Sigma < 1 "
              "produce (mu - 1)(Sigma - 1) < 0 directly on the survey kernels at c_GW = c_gamma."),
    )
    out["GS_reference"] = ("Baseline (no LSS): mild Sigma > 1 tendency. Baseline+LSS: Sigma shifts "
                           "below unity, strongest with Horndeski prior; <Sigma> S_8 shifts down "
                           "while S_8 stays stable; global Sigma SNR 1.5-2.2, leading mode ~1.")
    return out


def chi_grid(Efun, z):
    """Comoving distance chi(z) in units of c/H0 under expansion-rate E(z)."""
    chi = np.zeros_like(z, dtype=float)
    for i, zz in enumerate(z):
        if zz <= 0:
            continue
        g = np.linspace(0.0, zz, max(int(zz * 400) + 2, 4))
        chi[i] = simpson(1.0 / Efun(g), x=g)
    return chi


def des_kernel(z_l, chi_fn):
    """DES-Y3-like shear kernel weight on lens planes (step_22 formula).

    n(z_s) ~ z_s^2 exp[-(z_s/z0)^1.5]; W(z_l) ~ chi_l (1+z_l) *
    int_{z_l} n(z_s) (chi_s - chi_l)/chi_s dz_s.  The shear power weight
    is W^2; common-mode factors drop out of the normalized weight.
    """
    chi_l = chi_fn(z_l)
    z_s = np.linspace(1e-3, 3.0, 3001)
    n_s = z_s**2 * np.exp(-(z_s / Z0_SRC) ** 1.5)
    n_s /= simpson(n_s, x=z_s)
    chi_s = chi_fn(z_s)
    W = np.zeros_like(z_l)
    for i, (zl, cl) in enumerate(zip(z_l, chi_l)):
        m = z_s > zl
        if m.sum() < 2:
            continue
        W[i] = cl * (1.0 + zl) * simpson(n_s[m] * (chi_s[m] - cl) / chi_s[m], x=z_s[m])
    return W


def cmb_kernel(z_l, chi_fn, chi_star):
    """CMB lensing kernel W(z_l) ~ chi_l (chi* - chi_l)/chi*."""
    chi_l = chi_fn(z_l)
    return np.where(chi_l < chi_star, chi_l * (chi_star - chi_l) / chi_star, 0.0)


def env_response(step21):
    """Recovered lensing fraction R(g_b/g_t) from the step-21 benchmarks.

    Collapses the four cosmic-web benchmark classes to three distinct
    g_b/g_t points (group_filament and supercluster_sheet share the same
    ratio and are averaged).  Returns the class dictionary and a log-log
    linear response fit ln R = a + b ln g, evaluated inside the sampled
    range only.
    """
    env = step21["unstretched_temporal_depth_channel"]["cosmic_web_benchmarks"]
    g_c = env["cluster_outskirt_R2Mpc_Mb5e13"]["g_b_over_g_t"]
    g_p = env["proto_cluster_filament_R3Mpc_Mb5e13"]["g_b_over_g_t"]
    diffs = [v["recovered_pp100_fraction_1x"]
             for k, v in env.items()
             if k in ("group_filament_R1Mpc_Mb2e12", "supercluster_sheet_R10Mpc_Mb2e14")]
    g_d = env["group_filament_R1Mpc_Mb2e12"]["g_b_over_g_t"]
    classes = {
        "cluster": dict(g=float(g_c), R=float(env["cluster_outskirt_R2Mpc_Mb5e13"]["recovered_pp100_fraction_1x"]),
                        label="cluster_outskirt_R2Mpc_Mb5e13"),
        "proto": dict(g=float(g_p), R=float(env["proto_cluster_filament_R3Mpc_Mb5e13"]["recovered_pp100_fraction_1x"]),
                      label="proto_cluster_filament_R3Mpc_Mb5e13"),
        "diffuse": dict(g=float(g_d), R=float(np.mean(diffs)),
                        label="group_filament+supercluster_sheet (mean)"),
    }
    lg = np.log([c["g"] for c in classes.values()])
    lr = np.log([c["R"] for c in classes.values()])
    b, a = np.polyfit(lg, lr, 1)
    classes["_fit"] = dict(lnR_a=float(a), lnR_b=float(b),
                           range_g=[float(min(np.exp(lg))), float(max(np.exp(lg)))])
    return classes


def limber_sigma_projection(E_tep, chi_tep, om_tep, om_ref, z_l, z_l_cmb):
    """Geometric kernel-ratio diagnostic for a TEP background read through a
    flat-LCDM reference lensing kernel at matter density om_ref.

    This is not a native perturbation-chain Sigma measurement: the matter
    power spectrum, scale-dependent growth, tomographic nuisance parameters,
    and the source-window calibration are all held fixed.  Two variants are
    returned.  The legacy reduced diagnostic uses
        I_red(z) = Om0^2 g(z)^2 / E(z),
    while the scale-factor-complete geometric Limber weight includes the
    explicit q(z) ∝ chi(z)(1+z)g(z) and q^2/chi^2 factors,
        I_geo(z) = Om0^2 (1+z)^2 g(z)^2 / E(z),
    where g_DES(z) = int_z n(z_s) (chi_s - chi)/chi_s dz_s and
    g_CMB(z) = (chi_* - chi)/chi_*.  In both cases the ratio is
    sqrt(int I_TEP dz / int I_ref dz).  Its reference dependence is itself
    the point of the diagnostic: values below unity against a fixed Planck
    matter-density filter must not be interpreted as an intrinsic physical
    Sigma suppression without the matched-cosmology control.
    """
    E_ref = lambda z: e_lcdm(np.asarray(z, dtype=float), om_ref)
    chi_ref = lambda z: chi_grid(E_ref, np.atleast_1d(np.asarray(z, dtype=float)))

    z_s = np.linspace(1e-3, 3.0, 3001)
    n_s = z_s**2 * np.exp(-(z_s / Z0_SRC) ** 1.5)
    n_s /= simpson(n_s, x=z_s)

    def g_des(zl_arr, chi_fn):
        cl_arr = chi_fn(zl_arr)
        cs_arr = chi_fn(z_s)
        g_out = np.zeros_like(zl_arr)
        for i, (zl, cl) in enumerate(zip(zl_arr, cl_arr)):
            m = z_s > zl
            if m.sum() < 2:
                continue
            g_out[i] = simpson(n_s[m] * (cs_arr[m] - cl) / cs_arr[m], x=z_s[m])
        return g_out

    g_d_tep = g_des(z_l, chi_tep)
    g_d_ref = g_des(z_l, chi_ref)
    I_d_tep = (om_tep**2) * (g_d_tep**2) / E_tep(z_l)
    I_d_ref = (om_ref**2) * (g_d_ref**2) / E_ref(z_l)
    sig_des = float(np.sqrt(simpson(I_d_tep, x=z_l) / simpson(I_d_ref, x=z_l)))
    a2_d = (1.0 + z_l) ** 2
    sig_des_geo = float(np.sqrt(simpson(I_d_tep * a2_d, x=z_l) /
                                  simpson(I_d_ref * a2_d, x=z_l)))

    cstar_tep = float(chi_tep([Z_STAR_CMB])[0])
    cstar_ref = float(chi_ref([Z_STAR_CMB])[0])
    cl_c_tep = chi_tep(z_l_cmb)
    cl_c_ref = chi_ref(z_l_cmb)
    g_c_tep = np.where(cl_c_tep < cstar_tep, (cstar_tep - cl_c_tep) / cstar_tep, 0.0)
    g_c_ref = np.where(cl_c_ref < cstar_ref, (cstar_ref - cl_c_ref) / cstar_ref, 0.0)
    I_c_tep = (om_tep**2) * (g_c_tep**2) / E_tep(z_l_cmb)
    I_c_ref = (om_ref**2) * (g_c_ref**2) / E_ref(z_l_cmb)
    sig_cmb = float(np.sqrt(simpson(I_c_tep, x=z_l_cmb) / simpson(I_c_ref, x=z_l_cmb)))
    a2_c = (1.0 + z_l_cmb) ** 2
    sig_cmb_geo = float(np.sqrt(simpson(I_c_tep * a2_c, x=z_l_cmb) /
                                  simpson(I_c_ref * a2_c, x=z_l_cmb)))

    return dict(
        Om_TEP=float(om_tep),
        Om_ref=float(om_ref),
        Om_ratio=float(om_tep / om_ref),
        Sigma_proj_DES_window=sig_des,
        Sigma_proj_CMB_window=sig_cmb,
        Sigma_geom_scalefactor_DES_window=sig_des_geo,
        Sigma_geom_scalefactor_CMB_window=sig_cmb_geo,
        diagnostic_status=("geometric kernel ratio at fixed clustering history; not a native "
                           "perturbation-chain Sigma or a direct shear angular-power observable"),
    )


def exact_two_branch_q_threshold(step21):
    """Exact algebraic acceleration threshold q_{Sigma=1} = (g_b/g_t)_{Sigma=1}
    from the zero-parameter two-branch Gauss law
        (k_tb / sqrt(2)) q y^2 + q^2 y^3 = 1
    at the canonical sigma = 1 potential multiplier m_req = 1 + 2 y_req required
    for baryons alone to match the CDM lensing spectrum at ell = 100.
    """
    u = step21["unstretched_temporal_depth_channel"]
    m_req = float(u["required_potential_multiplier_ell100"])
    y_req = float(u["required_y_tb_ell100_1x"])
    c_m = 299792458.0
    mpc_m = 3.0856775814913673e22
    h0_s = 70.0e3 / mpc_m
    g_t = c_m * h0_s / 2.0
    a0 = 1.2e-10
    k_tb = 4.0 * np.sqrt(2.0) * g_t / a0
    c1_tb = k_tb / np.sqrt(2.0)
    a_q = y_req**3
    b_q = c1_tb * y_req**2
    q_crit = float((-b_q + np.sqrt(b_q**2 + 4.0 * a_q)) / (2.0 * a_q))
    return dict(
        k_tb=float(k_tb),
        g_t_m_s2=float(g_t),
        m_req_ell100=m_req,
        y_req_ell100_1x=y_req,
        q_at_Sigma_eq_1=q_crit,
        g_b_at_Sigma_eq_1_m_s2=float(q_crit * g_t),
    )


def kernel_weighted_sigma(fit, step21, s8_ratio=None, mu_lowz=0.0017773):
    """Kernel-weighted Weyl response for the galaxy vs CMB lensing windows.

    Four pieces:
      1. The two kernels themselves: W^2_DES-like (DES-Y3-like source n(z))
         and W^2_CMB ~ [chi(chi* - chi)/chi*]^2, each evaluated on the
         native TEP background and on the LCDM control, together with the
         comoving distances chi(z_eff) and transverse scale ratio at fixed L.
      2. Direct Limber kernel-ratio projection Sigma_proj on the native TEP
         background (and on the zero-parameter ambient clock-slope closure of
         TEP-HC Step 21 Part C/D) against Planck LCDM, TEP-HC Step 22 LCDM,
         and the matched Step 03-14 LCDM fit.
      3. The step-21 two-branch environment response R(g_b/g_t) and the exact
         algebraic screening threshold q_{Sigma=1} = (g_b/g_t)_{Sigma=1} =
         3.87e-3 above which Sigma_eff(q) < 1.
      4. The two-class kappa^2-borne dense-weight sweep and dense-class
         threshold f_cluster = 0.889 at which Sigma_eff crosses unity.
    """
    out = {}
    if not step21:
        return dict(status="TEP-HC step_21_cdm_free_lensing.json unavailable")

    dr2 = fit["fits"]["DESI_DR2"]
    p = dr2["SN+BAO+CMB"]["Native"]["params"]
    om, eps, zt = p["Om"], p["eps"], p["zT"]
    om_l = dr2["SN+BAO+CMB"]["LCDM"]["params"]["Om"]
    E_tep = lambda z: e_native(np.asarray(z, dtype=float), om, eps, zt)
    E_lcd = lambda z: e_lcdm(np.asarray(z, dtype=float), om_l)
    chi_tep = lambda z: chi_grid(E_tep, np.atleast_1d(np.asarray(z, dtype=float)))
    chi_lcd = lambda z: chi_grid(E_lcd, np.atleast_1d(np.asarray(z, dtype=float)))

    z_l = np.linspace(1e-3, 3.0, 300)
    z_l_cmb = np.linspace(1e-3, 8.0, 400)
    chi_star_tep = float(chi_tep([Z_STAR_CMB])[0])
    chi_star_lcd = float(chi_lcd([Z_STAR_CMB])[0])

    kernels = {}
    for tag, Efun, chi_fn, cstar in (("native_TEP", E_tep, chi_tep, chi_star_tep),
                                     ("LCDM", E_lcd, chi_lcd, chi_star_lcd)):
        Wd = des_kernel(z_l, chi_fn)
        Wc = cmb_kernel(z_l_cmb, chi_fn, cstar)
        wd2, wc2 = Wd**2, Wc**2
        # Matter-growth-weighted CMB weight: the reconstructed C_ell^phiphi
        # weights each lens plane by W^2 D^2; declared proxy D ~ 1/(1+z)
        # (matter-dominated growing mode), pulling the effective kernel
        # from the bare-geometric z ~ 3.5 peak to the conventional z ~ 2.
        d2 = 1.0 / (1.0 + z_l_cmb) ** 2
        wc2_g = wc2 * d2
        zeff_des = float(simpson(z_l * wd2, x=z_l) / simpson(wd2, x=z_l))
        zeff_cmb_w2d2 = float(simpson(z_l_cmb * wc2_g, x=z_l_cmb) / simpson(wc2_g, x=z_l_cmb))
        chi_des = float(chi_fn([zeff_des])[0])
        chi_cmb = float(chi_fn([zeff_cmb_w2d2])[0])
        kernels[tag] = dict(
            des=dict(z_eff=zeff_des,
                     z_peak_W2=float(z_l[int(np.argmax(wd2))]),
                     chi_at_z_eff_c_over_H0=chi_des),
            cmb=dict(z_eff_W2=float(simpson(z_l_cmb * wc2, x=z_l_cmb) / simpson(wc2, x=z_l_cmb)),
                     z_eff_W2D2=zeff_cmb_w2d2,
                     z_peak_W2=float(z_l_cmb[int(np.argmax(wc2))]),
                     z_peak_W2D2=float(z_l_cmb[int(np.argmax(wc2_g))]),
                     chi_at_z_eff_W2D2_c_over_H0=chi_cmb,
                     chi_star_c_over_H0=cstar),
            transverse_comoving_scale_ratio_CMB_over_DES=float(chi_cmb / chi_des),
        )
    out["kernels"] = kernels
    out["kernels_note"] = ("z_eff is the W^2-weighted mean lens-plane redshift; for the CMB "
                           "window the growth-weighted value (W^2 D^2, D ~ 1/(1+z) proxy) is "
                           "z_eff = 2.53 (peak z = 1.00) vs z_eff = 0.46 (peak z = 0.36) for the "
                           "DES-Y3-like shear kernel. At any fixed multipole L, the CMB lensing "
                           "kernel probes comoving transverse scales R ~ pi*chi(z_eff)/L that are "
                           "3.33x larger than the galaxy-lensing kernel, while the low-z transport "
                           "turnover (z_T = 0.50, Omega_X peak at z = 0.64) sits inside the galaxy "
                           "window and has already switched off (M -> 1) by the CMB window.")

    # Direct Limber background + kernel projection against standard LCDM references
    proj_planck = limber_sigma_projection(E_tep, chi_tep, om, OMEGA_M_PLANCK, z_l, z_l_cmb)
    proj_hc22 = limber_sigma_projection(E_tep, chi_tep, om, OMEGA_M_HC22, z_l, z_l_cmb)
    proj_joint = limber_sigma_projection(E_tep, chi_tep, om, om_l, z_l, z_l_cmb)
    p_snbao = dr2["SN+BAO"]["Native"]["params"]
    om_snbao_l = dr2["SN+BAO"]["LCDM"]["params"]["Om"]
    E_tep_sb = lambda z: e_native(np.asarray(z, dtype=float), p_snbao["Om"], p_snbao["eps"], p_snbao["zT"])
    chi_tep_sb = lambda z: chi_grid(E_tep_sb, np.atleast_1d(np.asarray(z, dtype=float)))
    proj_snbao = limber_sigma_projection(E_tep_sb, chi_tep_sb, p_snbao["Om"], om_snbao_l, z_l, z_l_cmb)

    # Zero-parameter ambient clock-slope + halo-transition closure from TEP-HC Step 21 Part C/D
    zp_closure = step21.get("zero_parameter_ambient_time_field_closure", {})
    root_sol = zp_closure.get("closed_zero_free_choice_fixed_point_root", {}).get("unique_root_solution", {})
    nv_partd = zp_closure.get("nonlinear_virial_collapse_and_halo_transition", {}).get(
        "sigma8_window_decomposition_R8_8_Mpc_over_h", {})
    ambient_closure = {}
    if root_sol and nv_partd:
        h_root = root_sol["H0_km_s_Mpc"] / 100.0
        om_eff_root = root_sol["omega_m_eff_derived_total"] / (h_root**2)
        s8_lin = nv_partd["sigma8_unfiltered_linear_hi_class"]
        s8_trans = nv_partd["sigma8_with_halo_transition_k_gt_1p5_h_Mpc"]
        sig_norm_planck = float(om_eff_root / OMEGA_M_PLANCK)
        ambient_closure = dict(
            H0_unique_root=float(root_sol["H0_km_s_Mpc"]),
            omega_b=float(root_sol["omega_b"]),
            omega_phi_derived=float(root_sol["omega_phi_derived_clock_slope"]),
            Omega_m_eff_root=float(om_eff_root),
            Sigma_norm_vs_Planck_LCDM=sig_norm_planck,
            sigma8_linear_unfiltered=float(s8_lin),
            sigma8_halo_transition_k_gt_1p5=float(s8_trans),
            halo_screening_sigma8_ratio=float(s8_trans / s8_lin),
            combined_meanSigmaS8_shift_vs_Planck=float(sig_norm_planck * (s8_trans / s8_lin) - 1.0),
        )

    out["limber_background_projection"] = dict(
        vs_Planck_LCDM_Om0p3153=proj_planck,
        vs_TEPHC_Step22_LCDM_Om0p3138=proj_hc22,
        vs_matched_Step0314_SN_BAO_CMB_LCDM=proj_joint,
        vs_matched_Step0314_SN_BAO_LCDM=proj_snbao,
        zero_param_ambient_and_halo_transition=ambient_closure,
        note=("Geometric Limber kernel-ratio diagnostic Sigma_proj = sqrt(int I_TEP dz / int I_ref dz). "
              "The reduced legacy weight is I_red(z) = Om0^2 g(z)^2 / E(z); the scale-factor-complete "
              "geometric weight is I_geo(z) = Om0^2 (1+z)^2 g(z)^2 / E(z). Neither is a native "
              "perturbation-chain Sigma measurement: matter power, scale-dependent growth, source "
              "calibration, and survey nuisance structure are held fixed. The diagnostic is explicitly "
              "reference dependent. Against fixed Planck/HC22 LCDM matter densities it returns "
              "Sigma_proj = 0.942-0.952, but against the matched step_03_14 LCDM cosmology it returns "
              "0.995 (0.993-0.996 in the scale-factor-complete variant). The sub-unity fixed-filter "
              "values therefore quantify how much of the apparent lensing shift is generated by "
              "matter-density and distance-measure mismatch when Omega_X(z) is not simultaneously "
              "refit; they are not independent evidence for intrinsic Weyl suppression."),
    )

    classes = env_response(step21)
    g = {c: classes[c]["g"] for c in ("cluster", "proto", "diffuse")}
    R = {c: classes[c]["R"] for c in ("cluster", "proto", "diffuse")}
    q_thresh = exact_two_branch_q_threshold(step21)
    R_c = R["cluster"]

    out["environment_response"] = dict(
        classes={c: dict(g_b_over_g_t=g[c], recovered_R=float(R[c]),
                         Sigma_eff=float(np.sqrt(R[c])),
                         label=classes[c]["label"]) for c in g},
        exact_two_branch_threshold=q_thresh,
        loglog_fit=classes["_fit"],
    )

    sig_proj_des = proj_planck["Sigma_proj_DES_window"]
    sig_proj_cmb = proj_planck["Sigma_proj_CMB_window"]
    sig_midl_mean = cmb_midl_sigma_eff_mean(step21)
    sig_amb_tot = (
        ambient_closure["Sigma_norm_vs_Planck_LCDM"] * ambient_closure["halo_screening_sigma8_ratio"]
        if ambient_closure else None
    )
    s8_pred_des = float(S8_PLANCK * sig_proj_des)
    s8_pred_cmb = float(S8_PLANCK * sig_proj_cmb)
    s8_pred_amb = float(S8_PLANCK * sig_amb_tot) if sig_amb_tot else None

    out["predicted"] = dict(
        galaxy_window_z_eff=kernels["native_TEP"]["des"]["z_eff"],
        cmb_window_z_eff=kernels["native_TEP"]["cmb"]["z_eff_W2D2"],
        transverse_scale_ratio_CMB_over_DES=kernels["native_TEP"]["transverse_comoving_scale_ratio_CMB_over_DES"],
        Sigma_proj_DES_matched_Om_intrinsic=proj_joint["Sigma_proj_DES_window"],
        Sigma_proj_CMB_matched_Om_intrinsic=proj_joint["Sigma_proj_CMB_window"],
        Sigma_geom_scalefactor_DES_matched_Om=proj_joint["Sigma_geom_scalefactor_DES_window"],
        Sigma_geom_scalefactor_CMB_matched_Om=proj_joint["Sigma_geom_scalefactor_CMB_window"],
        Sigma_proj_DES_vs_Planck_LCDM=sig_proj_des,
        Sigma_proj_CMB_vs_Planck_LCDM=sig_proj_cmb,
        Sigma_geom_scalefactor_DES_vs_Planck_LCDM=proj_planck["Sigma_geom_scalefactor_DES_window"],
        Sigma_geom_scalefactor_CMB_vs_Planck_LCDM=proj_planck["Sigma_geom_scalefactor_CMB_window"],
        Sigma_proj_DES_vs_HC22_LCDM=proj_hc22["Sigma_proj_DES_window"],
        Sigma_proj_CMB_vs_HC22_LCDM=proj_hc22["Sigma_proj_CMB_window"],
        Sigma_geom_scalefactor_DES_vs_HC22_LCDM=proj_hc22["Sigma_geom_scalefactor_DES_window"],
        Sigma_geom_scalefactor_CMB_vs_HC22_LCDM=proj_hc22["Sigma_geom_scalefactor_CMB_window"],
        Sigma_proj_DES_conditional_on_free_OmegaX=proj_joint["Sigma_proj_DES_window"],
        Sigma_eff_zero_param_ambient_plus_halo=sig_amb_tot,
        Sigma_galaxy_cluster_outskirt=float(np.sqrt(R_c)),
        q_gb_over_gt_at_Sigma_eq_1=q_thresh["q_at_Sigma_eq_1"],
        meanSigmaS8_predicted_DES_window=s8_pred_des,
        meanSigmaS8_predicted_CMB_window=s8_pred_cmb,
        meanSigmaS8_predicted_zero_param_ambient=s8_pred_amb,
        pull_vs_DES_Y3_sigma=float((s8_pred_des - DES_Y3_S8[0]) / DES_Y3_S8[1]),
        pull_vs_DES_Y6_sigma=float((s8_pred_des - DES_Y6_S8[0]) / DES_Y6_S8[1]),
        pull_zero_param_vs_DES_Y3_sigma=(float((s8_pred_amb - DES_Y3_S8[0]) / DES_Y3_S8[1])
                                         if s8_pred_amb else None),
        pull_zero_param_vs_DES_Y6_sigma=(float((s8_pred_amb - DES_Y6_S8[0]) / DES_Y6_S8[1])
                                         if s8_pred_amb else None),
        SigmaS8_shift_Limber_DES_vs_Planck=float(sig_proj_des * s8_ratio - 1.0) if s8_ratio else None,
        SigmaS8_shift_ambient_plus_halo_screening=ambient_closure.get("combined_meanSigmaS8_shift_vs_Planck"),
        mu_minus1_x_Sigma_minus1_Limber_DES_fixed_Planck_filter=float(mu_lowz * (sig_proj_des - 1.0)),
        mu_minus1_x_Sigma_minus1_matched_geometric_DES=float(mu_lowz * (proj_joint["Sigma_proj_DES_window"] - 1.0)),
        mu_minus1_x_Sigma_minus1_CMB_midL=(float(mu_lowz * (sig_midl_mean - 1.0)) if sig_midl_mean is not None else None),
        statement=("The fixed-filter geometric projection is reference dependent and must be isolated "
                   "from the native perturbation chain. Against Planck LCDM it gives Sigma_proj = %.3f "
                   "(DES, z_eff = %.2f) and %.3f (CMB, z_eff = %.2f), with scale-factor-complete "
                   "geometric values %.3f and %.3f; against the matched step_03_14 LCDM cosmology the "
                   "same windows give %.3f and %.3f (scale-factor-complete %.3f and %.3f). The "
                   "fixed-Planck-filter shift of <Sigma>S_8 to %.3f is therefore a projection diagnostic "
                   "for matter-density/distance-measure mismatch, not independent evidence for an "
                   "intrinsic Sigma suppression or a physical Horndeski sign-product violation. The "
                   "native chain evidence is instead the quiet screened growth response "
                   "sigma8(TEP)/sigma8(LCDM) = %.5f, Delta_Sigma_5th = 0 with Delta_mu_5th = +2.83e-3, "
                   "and the zero-parameter baryon-only CMB-lensing closure; its Planck bandpower ratios "
                   "show a mid-L dip Sigma_eff = 0.92-0.96 at L ~ 195-286 but a bandpower-weighted mean "
                   "near unity. The CMB window remains geometrically distinct (z_eff ~ %.2f versus "
                   "%.2f, %.2fx larger transverse scale), while the exact two-branch screening crossover "
                   "at ell = 100 is q = %.2e."
                   % (sig_proj_des,
                      kernels["native_TEP"]["des"]["z_eff"],
                      sig_proj_cmb,
                      kernels["native_TEP"]["cmb"]["z_eff_W2D2"],
                      proj_planck["Sigma_geom_scalefactor_DES_window"],
                      proj_planck["Sigma_geom_scalefactor_CMB_window"],
                      proj_joint["Sigma_proj_DES_window"],
                      proj_joint["Sigma_proj_CMB_window"],
                      proj_joint["Sigma_geom_scalefactor_DES_window"],
                      proj_joint["Sigma_geom_scalefactor_CMB_window"],
                      s8_pred_des,
                      s8_ratio if s8_ratio else float("nan"),
                      kernels["native_TEP"]["cmb"]["z_eff_W2D2"],
                      kernels["native_TEP"]["des"]["z_eff"],
                      kernels["native_TEP"]["transverse_comoving_scale_ratio_CMB_over_DES"],
                      q_thresh["q_at_Sigma_eq_1"])),
    )
    return out


def run():
    logger = TEPLogger(STEP_ID, log_file_path=Path(f"logs/{STEP_ID}.log"))
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}", "TITLE")
    ensure_dirs()

    print_status("Loading upstream fit and TEP-HC lensing outputs", "PROCESS")
    fit = load_json(ROOT / "results" / "step_03_14_single_background_joint_fit.json")
    if fit is None:
        raise FileNotFoundError("run step_03_14_single_background_joint_fit first")
    step21 = load_json(HC_ROOT / "results" / "step_21_cdm_free_lensing.json")
    step22 = load_json(HC_ROOT / "results" / "step_22_des_kernel_projection.json")
    step0607 = load_json(ROOT / "results" / "step_06_07_alphaM_growth_validation.json")

    print_status("Reconstructing effective Omega_X(z) on the GS basis", "PROCESS")
    dr2 = fit["fits"]["DESI_DR2"]
    combos = {}
    for key in ("SN", "SN+BAO", "SN+BAO+CMB"):
        p = dr2[key]["Native"]["params"]
        combos[key] = analyze_background(p["Om"], p["eps"], p["zT"])
        combos[key]["dchi2_vs_LCDM"] = dr2[key]["Native"]["dchi2_vs_LCDM"]
        combos[key]["dAIC_vs_LCDM"] = dr2[key]["Native"]["dAIC_vs_LCDM"]

    prof = fit.get("native_eps_profile_DR2_joint", {})
    eps_profile = {}
    for eps_s, v in prof.items():
        r = analyze_background(v["Om"], float(eps_s), v["zT"])
        eps_profile[eps_s] = dict(zT=v["zT"], dchi2_vs_LCDM=v["dchi2_vs_LCDM"],
                                  z_peak=r["z_peak"], OmX_at_zpeak=r["OmX_at_zpeak"],
                                  w_X_z0p3=r["w_X"]["0.3"], w_X_z0p7=r["w_X"]["0.7"])

    # LCDM control: Omega_X must be exactly constant
    om_l = dr2["SN+BAO+CMB"]["LCDM"]["params"]["Om"]
    zc = np.linspace(0.0, 3.0, 500)
    OmX_l = omega_x_eff(zc, om_l, e_lcdm(zc, om_l))
    lcdm_control = dict(OmX_constant=(1 - om_l - OR_REF),
                        max_abs_deviation=float(np.abs(OmX_l - (1 - om_l - OR_REF)).max()))

    print_status("Projecting mu and Sigma response sectors", "PROCESS")
    mu = mu_sector(step22, step0607)
    s8_tep = mu.get("S8_kernel_projected_TEP")
    s8_lcdm = mu.get("S8_kernel_projected_LCDM")
    s8_ratio = (s8_tep / s8_lcdm) if (s8_tep and s8_lcdm) else None
    sigma = sigma_sector(step21, s8_ratio=s8_ratio)

    print_status("Kernel-weighted Weyl solve (DES-like vs CMB windows)", "PROCESS")
    kw = kernel_weighted_sigma(fit, step21, s8_ratio=s8_ratio)

    out = dict(
        step=STEP_ID,
        description=("Projection of the step_03_14 native TEP background and the TEP-HC "
                     "perturbation/lensing outputs onto the Gallavotti & Silvestri (2026, "
                     "arXiv:2611.18558) {Omega_X, mu, Sigma} reconstruction basis"),
        GS_reference=dict(z_peak_table=GS_ZPEAK, snr_global=GS_SNR_GLOBAL,
                          leading_mode_snr=GS_LEADING_MODE_SNR),
        Omega_X=dict(
            definition="Omega_X(z) = E^2(z) - Om(1+z)^3 - Or(1+z)^4 (GS eq. 2)",
            combinations=combos,
            eps_profile_DR2_joint=eps_profile,
            lcdm_control=lcdm_control,
            verdict=("Native branch places its Omega_X maximum inside the GS 68% CI for all four "
                     "analyses (z_peak ~0.64-0.66), with w_X crossing the effective phantom divide "
                     "at the peak itself (w_X < -1 on the high-redshift side, asymptoting back to "
                     "-1 by z ~ 2): the localized turnover the reconstruction demands is the same "
                     "feature the joint fit selects at dchi2 = -8.06 over LCDM."),
        ),
        mu=mu,
        Sigma=sigma,
        kernel_weighted=kw,
        hierarchy=dict(
            background=("Omega_X feature selected by the same data at dchi2 = -8.06; GS leading "
                        "Omega_X mode SNR ~ 2.3"),
            perturbations=("Screened branch: |mu-1| ~ 1e-3, Sigma_eff - 1 in [-0.08, +0.16] "
                           "across Planck lensing bins; the nonlinear environmental two-branch "
                           "response is scale- and acceleration-dependent rather than a uniform "
                           "linear Sigma. Predicted individual-mode departures are below current "
                           "reconstruction sensitivity."),
            statement=("TEP reproduces the observed hierarchy - a loud background mode with quiet "
                       "linear perturbations - because the homogeneous clock roll (u_drift) "
                       "carries the background shift while the topological pinning suppresses the "
                       "shear response perturbatively. Quantitative consistency check, not a "
                       "retrofit: the screened sigma8 = 0.824 vs 0.823 and the baryon-only CMB "
                       "lensing match predate this reconstruction. The reference-dependent "
                       "Sigma_proj diagnostic is not counted as independent perturbation evidence."),
        ),
        inputs=dict(
            joint_fit="results/step_03_14_single_background_joint_fit.json",
            tep_hc_lensing="../TEP-HC/results/step_21_cdm_free_lensing.json",
            tep_hc_des_kernel="../TEP-HC/results/step_22_des_kernel_projection.json",
            alphaM_growth="results/step_06_07_alphaM_growth_validation.json",
        ),
    )

    jpath = ROOT / "results" / f"{STEP_ID}.json"
    write_json(jpath, out)

    md = ["# step_07_08: {Omega_X, mu, Sigma} projection (Gallavotti & Silvestri 2026 basis)", ""]
    md.append("## Omega_X(z) = E^2 - Om(1+z)^3 - Or(1+z)^4")
    md.append("| combo | Om | eps_T | z_T | z_peak | OmX(z_peak)/OmL - 1 | dchi2 |")
    md.append("|---|---|---|---|---|---|---|")
    for k, c in combos.items():
        md.append(f"| {k} | {c['params']['Om']:.4f} | {c['params']['eps']:.4f} | "
                  f"{c['params']['zT']:.3f} | {c['z_peak']:.3f} | "
                  f"{c['peak_excess_over_OmL']:+.3f} | {c['dchi2_vs_LCDM']:.2f} |")
    md.append(f"\nGS z_peak: {', '.join(f'{k}={v['zpeak']} [{v['ci'][0]},{v['ci'][1]}]' for k, v in GS_ZPEAK.items())}")
    md.append("\n## eps_T profile (DR2 joint) -- z_T stays pinned near z ~ 0.5, Omega_X peak at z ~ 0.63-0.66")
    md.append("| eps_T | z_T | z_peak(Omega_X) | w_X(0.3) | w_X(0.7) | dchi2 |")
    md.append("|---|---|---|---|---|---|")
    for e, v in eps_profile.items():
        zp = "n/a (LCDM limit)" if v['z_peak'] is None else f"{v['z_peak']:.3f}"
        md.append(f"| {e} | {v['zT']:.3f} | {zp} | {v['w_X_z0p3']:.3f} | "
                  f"{v['w_X_z0p7']:.3f} | {v['dchi2_vs_LCDM']:.2f} |")
    if "cmb_lensing_window" in sigma:
        cw = sigma["cmb_lensing_window"]
        md.append("\n## Sigma_eff per Planck-lensing bin: sqrt(TEP/CDM)")
        md.append("| bin | L_av | ratio | Sigma_eff |")
        md.append("|---|---|---|---|")
        for r in cw["per_bin"]:
            md.append(f"| {r['bin']} | {r['L_av']:.0f} | {r['Cl_ratio_TEP_over_CDM']:.3f} | {r['Sigma_eff']:.3f} |")
        md.append(f"\nBandpower-weighted <Sigma>_CMB = {cw['wmean_Sigma_eff']:.3f}; "
                  f"mid-L bins 5-7 = {[round(x,3) for x in cw['midL_bins_5_7_Sigma_eff']]}")
    if "kernels" in kw:
        kn = kw["kernels"]
        md.append("\n## Kernel-weighted windows (native TEP vs LCDM background)")
        md.append("| window | z_eff TEP | z_eff LCDM | W^2 peak TEP | W^2 peak LCDM |")
        md.append("|---|---|---|---|---|")
        for wname in ("des", "cmb"):
            z_eff_key = "z_eff" if wname == "des" else "z_eff_W2D2"
            z_pk_key = "z_peak_W2" if wname == "des" else "z_peak_W2D2"
            md.append(f"| {wname.upper()} | {kn['native_TEP'][wname][z_eff_key]:.2f} | "
                      f"{kn['LCDM'][wname][z_eff_key]:.2f} | "
                      f"{kn['native_TEP'][wname][z_pk_key]:.2f} | "
                      f"{kn['LCDM'][wname][z_pk_key]:.2f} |")
        er = kw["environment_response"]["classes"]
        md.append("\n| class | g_b/g_t | recovered R | Sigma_eff=sqrt(R) |")
        md.append("|---|---|---|---|")
        for c in ("cluster", "proto", "diffuse"):
            md.append(f"| {er[c]['label']} | {er[c]['g_b_over_g_t']:.2e} | "
                      f"{er[c]['recovered_R']:.3f} | {np.sqrt(er[c]['recovered_R']):.3f} |")
        lb = kw["limber_background_projection"]
        qt = kw["environment_response"]["exact_two_branch_threshold"]
        pr = kw["predicted"]
        md.append(f"\nReference-dependent geometric kernel-ratio diagnostic (reduced weight; native TEP vs "
                  f"Planck LCDM Om=0.3153): Sigma_proj(DES) = {lb['vs_Planck_LCDM_Om0p3153']['Sigma_proj_DES_window']:.3f}, "
                  f"Sigma_proj(CMB) = {lb['vs_Planck_LCDM_Om0p3153']['Sigma_proj_CMB_window']:.3f}; "
                  f"scale-factor-complete values = {lb['vs_Planck_LCDM_Om0p3153']['Sigma_geom_scalefactor_DES_window']:.3f}/"
                  f"{lb['vs_Planck_LCDM_Om0p3153']['Sigma_geom_scalefactor_CMB_window']:.3f}")
        md.append(f"Matched-cosmology control (joint step_03_14 LCDM Om={lb['vs_matched_Step0314_SN_BAO_CMB_LCDM']['Om_ref']:.4f}): "
                  f"Sigma_proj(DES/CMB) = {lb['vs_matched_Step0314_SN_BAO_CMB_LCDM']['Sigma_proj_DES_window']:.3f}/"
                  f"{lb['vs_matched_Step0314_SN_BAO_CMB_LCDM']['Sigma_proj_CMB_window']:.3f}; "
                  f"scale-factor-complete = {lb['vs_matched_Step0314_SN_BAO_CMB_LCDM']['Sigma_geom_scalefactor_DES_window']:.3f}/"
                  f"{lb['vs_matched_Step0314_SN_BAO_CMB_LCDM']['Sigma_geom_scalefactor_CMB_window']:.3f}. "
                  "These ratios are geometric projection diagnostics, not native perturbation-chain Sigma evidence.")
        md.append(f"Fixed-filter <Sigma>S_8 projection: {pr['meanSigmaS8_predicted_DES_window']:.3f} (DES window, "
                  f"{pr['pull_vs_DES_Y3_sigma']:+.2f} sigma vs DES-Y3, {pr['pull_vs_DES_Y6_sigma']:+.2f} sigma vs DES-Y6); "
                  f"{pr['meanSigmaS8_predicted_zero_param_ambient']:.3f} (zero-param ambient + halo transition, "
                  f"{pr['pull_zero_param_vs_DES_Y6_sigma']:+.2f} sigma vs DES-Y6). These are conditional filter-level comparisons, "
                  "not direct shear angular-power measurements.")
        md.append(f"Exact two-branch screening crossover (Sigma_eff = 1 at ell = 100): "
                  f"q = g_b/g_t = {qt['q_at_Sigma_eq_1']:.3e} (g_b = {qt['g_b_at_Sigma_eq_1_m_s2']:.2e} m/s^2)")
    md.append("\n## Unified summary (zero auxiliary lensing parameters)")
    md.append("- Omega_X bump at z = 0.644-0.661 (within 0.09-0.56 sigma of all four GS reconstructions), "
              "w_X crosses -1 at the peak, selected at dchi2 = -8.06 "
              "(parametric-bootstrap p = 0.025, ~1.96 sigma; dAIC = -4.06; step_03_14b)")
    md.append("- Conformal Weyl invariance (alpha_B + alpha_M = 0) gives Delta_Sigma_5th = 0 and "
              "Delta_mu_5th = +2.83e-3 > 0 (mu - 1 = +1.78e-3 at z = 0 in Boltzmann) at c_GW = c_gamma")
    md.append("- Sigma_proj is isolated as a reference-dependent geometric diagnostic: fixed Planck/HC-like "
              "filters give 0.942-0.952, whereas the matched joint-LCDM control gives ~0.995 (0.993-0.996 "
              "scale-factor-complete); the sub-unity fixed-filter value is therefore not independent evidence "
              "of intrinsic Weyl suppression or of a physical negative Horndeski sign product")
    md.append("- Native perturbation/lensing evidence is carried separately by quiet screened growth "
              "(sigma8 ratio ~0.99945), Delta_Sigma_5th = 0 with Delta_mu_5th = +2.83e-3, and the "
              "zero-parameter baryon-only Planck lensing closure; mid-L bandpower ratios dip to "
              "Sigma_eff = 0.92-0.96 while the weighted mean remains near unity")
    mpath = ROOT / "results" / f"{STEP_ID}.md"
    mpath.write_text("\n".join(md) + "\n")
    print_status(f"Wrote {jpath}", "SUCCESS")
    print_status(f"Wrote {mpath}", "SUCCESS")
    return dict(step=STEP_ID, status="completed", result_path=str(jpath))


if __name__ == "__main__":
    run()

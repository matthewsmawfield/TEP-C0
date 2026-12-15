# step_07_08: {Omega_X, mu, Sigma} projection (Gallavotti & Silvestri 2026 basis)

## Omega_X(z) = E^2 - Om(1+z)^3 - Or(1+z)^4
| combo | Om | eps_T | z_T | z_peak | OmX(z_peak)/OmL - 1 | dchi2 |
|---|---|---|---|---|---|---|
| SN | 0.2595 | 0.0340 | 0.515 | 0.661 | +0.131 | -0.60 |
| SN+BAO | 0.2920 | 0.0212 | 0.508 | 0.656 | +0.088 | -7.22 |
| SN+BAO+CMB | 0.2955 | 0.0194 | 0.499 | 0.644 | +0.080 | -8.06 |

GS z_peak: Baseline_no_prior=0.668 [0.574,0.701], Baseline+LSS_no_prior=0.68 [0.616,0.711], Baseline_Horndeski_prior=0.62 [0.476,0.898], Baseline+LSS_Horndeski_prior=0.721 [0.555,0.941]

## eps_T profile (DR2 joint) -- z_T stays pinned near z ~ 0.5, Omega_X peak at z ~ 0.63-0.66
| eps_T | z_T | z_peak(Omega_X) | w_X(0.3) | w_X(0.7) | dchi2 |
|---|---|---|---|---|---|
| 0.0 | 5.183 | n/a (LCDM limit) | -1.000 | -1.000 | 0.00 |
| 0.005 | 0.488 | 0.629 | -0.962 | -1.012 | -3.64 |
| 0.01 | 0.492 | 0.635 | -0.925 | -1.022 | -6.18 |
| 0.015 | 0.496 | 0.640 | -0.888 | -1.031 | -7.65 |
| 0.02 | 0.499 | 0.645 | -0.851 | -1.037 | -8.05 |
| 0.025 | 0.502 | 0.649 | -0.815 | -1.043 | -7.40 |
| 0.03 | 0.505 | 0.652 | -0.780 | -1.048 | -5.72 |
| 0.04 | 0.510 | 0.658 | -0.709 | -1.055 | 0.69 |

## Sigma_eff per Planck-lensing bin: sqrt(TEP/CDM)
| bin | L_av | ratio | Sigma_eff |
|---|---|---|---|
| 1 | 28 | 1.237 | 1.112 |
| 2 | 64 | 1.037 | 1.018 |
| 3 | 106 | 1.054 | 1.027 |
| 4 | 151 | 1.043 | 1.021 |
| 5 | 195 | 0.928 | 0.963 |
| 6 | 240 | 0.846 | 0.920 |
| 7 | 286 | 0.922 | 0.960 |
| 8 | 331 | 1.128 | 1.062 |
| 9 | 377 | 1.338 | 1.157 |

Bandpower-weighted <Sigma>_CMB = 1.019; mid-L bins 5-7 = [0.963, 0.92, 0.96]

## Kernel-weighted windows (native TEP vs LCDM background)
| window | z_eff TEP | z_eff LCDM | W^2 peak TEP | W^2 peak LCDM |
|---|---|---|---|---|
| DES | 0.46 | 0.46 | 0.36 | 0.37 |
| CMB | 2.53 | 2.53 | 1.00 | 1.00 |

| class | g_b/g_t | recovered R | Sigma_eff=sqrt(R) |
|---|---|---|---|
| cluster_outskirt_R2Mpc_Mb5e13 | 5.12e-03 | 2.310 | 1.520 |
| proto_cluster_filament_R3Mpc_Mb5e13 | 2.28e-03 | 4.548 | 2.133 |
| group_filament+supercluster_sheet (mean) | 8.20e-04 | 11.277 | 3.358 |

Reference-dependent geometric kernel-ratio diagnostic (reduced weight; native TEP vs Planck LCDM Om=0.3153): Sigma_proj(DES) = 0.942, Sigma_proj(CMB) = 0.949; scale-factor-complete values = 0.942/0.955
Matched-cosmology control (joint step_03_14 LCDM Om=0.2974): Sigma_proj(DES/CMB) = 0.995/0.995; scale-factor-complete = 0.993/0.996. These ratios are geometric projection diagnostics, not native perturbation-chain Sigma evidence.
Fixed-filter <Sigma>S_8 projection: 0.784 (DES window, +0.47 sigma vs DES-Y3, -0.42 sigma vs DES-Y6); 0.791 (zero-param ambient + halo transition, +0.13 sigma vs DES-Y6). These are conditional filter-level comparisons, not direct shear angular-power measurements.
Exact two-branch screening crossover (Sigma_eff = 1 at ell = 100): q = g_b/g_t = 1.545e-02 (g_b = 5.25e-12 m/s^2)

## Unified summary (zero auxiliary lensing parameters)
- Omega_X bump at z = 0.644-0.661 (within 0.09-0.56 sigma of all four GS reconstructions), w_X crosses -1 at the peak, selected at dchi2 = -8.06 (parametric-bootstrap p = 0.025, ~1.96 sigma; dAIC = -4.06; step_03_14b)
- Conformal Weyl invariance (alpha_B + alpha_M = 0) gives Delta_Sigma_5th = 0 and Delta_mu_5th = +2.83e-3 > 0 (mu - 1 = +1.78e-3 at z = 0 in Boltzmann) at c_GW = c_gamma
- Sigma_proj is isolated as a reference-dependent geometric diagnostic: fixed Planck/HC-like filters give 0.942-0.952, whereas the matched joint-LCDM control gives ~0.995 (0.993-0.996 scale-factor-complete); the sub-unity fixed-filter value is therefore not independent evidence of intrinsic Weyl suppression or of a physical negative Horndeski sign product
- Native perturbation/lensing evidence is carried separately by quiet screened growth (sigma8 ratio ~0.99945), Delta_Sigma_5th = 0 with Delta_mu_5th = +2.83e-3, and the zero-parameter baryon-only Planck lensing closure; mid-L bandpower ratios dip to Sigma_eff = 0.92-0.96 while the weighted mean remains near unity

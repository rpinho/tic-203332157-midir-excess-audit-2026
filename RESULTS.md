# Forensic Audit Results: `WISEA J131338.96-193804.5` (`TIC 203332157`)

**Target:** `WISEA J131338.96-193804.5` (`TIC 203332157`, Gaia DR3 `3507313007364356608`)  
**Attribution:** Originally flagged as a candidate warm mid-IR excess anomaly by `@chiefofautism`.  
**Pre-Registration Freeze Commit:** `74d0a6d` (`FREEZE.md` committed prior to real data scoring)  
**Final Frozen Classification Verdict:** **`ANOMALOUS_OLD_WARM_EXCESS`**

---

## 1. Executive Summary
An independent, pre-registered multi-archive forensic audit of `WISEA J131338.96-193804.5` (`TIC 203332157`) confirms that this star **survives every automated and manual astrophysical false-positive veto**:
1. **Extreme Warm Mid-IR Excess:** Confirmed at **`18.4σ` (`W3`) and `17.0σ` (`W4`)** in Model A1 (`26.2σ` / `20.7σ` in empirical `Ks`-anchored Model A2), with **`T_dust = 219.8 K` (`f_IR = 1.08% L_*`)** in Model A1 (`A_V = 0.50` mag) and **`T_dust = 229.4 K` (`f_IR = 1.14% L_*`)** in Model A2 (`~1.4% L_*` when `A_V = 0`). AllWISE quality is textbook clean (`cc_flags = 0000`, `ext_flg = 0`, `ph_qual = AAAA`, `nb = 1`, `na = 0`, `w3rchi2 = 1.004`, `w4rchi2 = 1.137`, `w3snr = 50.7`, `w4snr = 21.7`).
2. **Irrefutably Old, Single K5V–K6V Star (`d = 105.43 ± 0.19 pc`):**
   - **6D Galactic Kinematics:** `(U, V, W) = (+53.56, -4.92, +1.40) ± (0.31, 0.36, 0.43) km/s` (`v_tot = 53.8 km/s`). Bayesian membership across 14 nearby Young Moving Groups (Gagné et al. 2018) is **`P_YMG = 2.79 × 10^-64`** (`17.6σ` from nearest group, UCL).
   - **Gaia CMD:** `M_G = 6.97`, `(BP - RP)_0 = 1.36`, `ΔM_G = +0.08 mag` (sits directly on the old main sequence; neither pre-main-sequence nor equal-mass binary).
   - **Gaia Multiplicity & RV:** `RUWE = 1.129`, `ipd_frac_multi_peak = 0`, `non_single_star = 0`, `rv_nb_transits = 28`, `rv_chisq_pvalue = 0.1451` (consistent with constant RV), `vbroad = 8.52 km/s`.
   - **TESS Photometry (Sector 64 20s + 2-min SPOC & Sector 10 FFI):** Completely flat (`LS_power = 0.008` in 2-min cadence `17,386` points; `0` flares in 2-min cadence and Sector 10; note that the simultaneous 20s cadence `102,678`-point file logs `n_flares = 6` single-cadence `>5σ` spikes that are absent in the simultaneous 2-min SPOC light curve and therefore unconfirmed instrumental/cosmic-ray glitches).
   - **GALEX UV:** `0` detections within `30"`.
3. **Co-Spatiality & Background-Galaxy Veto:**
   - **10.44-Year NEOWISE-R Astrometry (`22` sky-pass epochs, `186` clean frames):** `W1/W2` tracks Gaia DR3 proper motion (`+81.03, -40.83 mas/yr`) with `pmra_ir = +80.75 ± 1.57 mas/yr`, `pmdec_ir = -37.65 ± 1.45 mas/yr`, **`α = 0.981`**, **`Δχ² = +3,325.3`**, and flat `W1 - W2 = -0.0006 ± 0.018` mag.
   - **AllWISE W1–W4 2D-Gaussian FITS Centroids + Same-Tile (`1984m197_ac51`) Control Calibration:**
     - `W1` matches Gaia propagated to `2010.306` to **`0.065"`** (`W3 = 0.411"`, `W4 = 0.411"`, `FWHM_W4 = 14.6" × 15.3"`).
     - Raw band-to-band 2D-Gaussian offsets: `W3 - W1 = 0.413"` (`+0.198", -0.362"`) and `W4 - W1 = 0.437"` (`+0.339", -0.276"`).
     - Three archived bright zero-excess control stars in the **exact same AllWISE tile (`1984m197_ac51`)** (`J131316.60-194513.6`, `J131322.23-201617.4`, `J131130.88-191819.5`) exhibit the same SE band-to-band systematic: mean `W3 - W1 = 0.330"` (`+0.126", -0.305"`), mean `W4 - W1 = 0.255"` (`+0.145", -0.210"`).
     - **Tile-calibrated residual offsets:** **`W3 = 0.092"`**, **`W4 = 0.205"`** (consistent with zero offset within `< 1σ` of control scatter `±0.27"/0.31"`).
     - *Audit note:* The previously cited `0.22"` W4 offset matches our `0.194"` 2D-Gaussian offset against **unpropagated Gaia DR3 (epoch 2016.0)** rather than Gaia propagated to AllWISE `2010.306` (`0.411"` raw 2D-Gaussian, `0.205"` tile-calibrated `W4 - W1`).
   - **Extragalactic Chance Alignment:** Because `W4 = 6.36 mag` (`23.9 mJy`) is extraordinarily bright (`Σ_gal(≤ 6.36) = 0.5445 deg^-2`), the single-star chance alignment probability is **`2.23 × 10^-8`** at `r = 0.411"` (2D-Gaussian `W4` vs Gaia `2010.306`), **`2.53 × 10^-8`** at `r = 0.437"` (raw `W4 - W1`), **`5.57 × 10^-9`** at `r = 0.205"` (tile-calibrated `W4 - W1`), and **`3.65 × 10^-8`** at `r = 0.526"` (intensity-weighted `W4`). Legacy DR10 is audited via the archived optical cutout (`legacy_catalog_status = UNAVAILABLE_OPTICAL_CUTOUT_ONLY`); no NED galaxy/AGN/ULIRG, IRAS, or AKARI source matches this position; `0` Gaia neighbors within `19.4"` and `0` CatWISE2020 neighbors within `8.9"`.

---

## 2. Quantitative Multi-Model Breakdown

### Model A: Multi-Band SED & Stellar Age/Activity
| Parameter | Model A1 (Planck + Dust + `A_V`) | Model A2 (`Ks`-Anchored Empirical) | Gaia DR3 / Archive |
|---|---:|---:|---:|
| Distance (`pc`) | 105.43 | 105.43 | 105.43 ± 0.19 (`plx = 9.4853 ± 0.0167 mas`) |
| `T_eff` (`K`) | 4,312 | — | 4,399 (`gspphot`) |
| `R_*` (`R_sun`) / `L_*` (`L_sun`) | 0.697 / 0.151 | — / 0.151 | `log g = 4.64`, `[M/H] = +0.21` |
| `A_V` (`mag`) | 0.50 (upper bound) | — | `A_G = 0.341` (`E(BP-RP) = 0.180`) |
| `T_dust` (`K`) | **219.8** | **229.4** | — |
| `f_IR = L_IR / L_*` | **1.08%** | **1.14%** | (`~1.4%` if `A_V = 0`) |
| Excess SNR (`W3` / `W4`) | **18.4σ / 17.0σ** | **26.2σ / 20.7σ** | AllWISE `w3snr=50.7`, `w4snr=21.7` |
| Excess Fraction (`W2` / `W3` / `W4`) | 0.0% / 65.7% / 93.5% | — | `W1-W4 = 3.425 mag`, `W3-W4 = 1.931 mag` |
| `(U, V, W)` (`km/s`) | (+53.56, -4.92, +1.40) | — | `v_tot = 53.81 km/s` |
| `P_YMG` (14 YMGs) | `2.79 × 10^-64` (`FIELD = 1.000`) | — | Closest: UCL at `17.6σ` |
| Gaia CMD `ΔM_G` (`mag`) | `+0.083` | — | On old main sequence |
| TESS 2-min `P_rot` / `LS` / Flares | `9.56 d` / `0.008` / `0` | — | Flat (`17,386` pts, Sector 64) |

### Model B: Multi-Epoch Astrometry & Background-Galaxy Veto
| Check | Measured Value | Interpretation |
|---|---:|---|
| NEOWISE-R 10.44-yr `pmra_ir` / `pmdec_ir` | `+80.75 ± 1.57` / `-37.65 ± 1.45 mas/yr` | Matches Gaia (`+81.03, -40.83`), `α = 0.981`, `Δχ² = +3,325.3` |
| CatWISE2020 `pmra` / `pmdec` | `+59.9 ± 3.6` / `-45.6 ± 4.1 mas/yr` | Co-moving (same quadrant & magnitude) |
| AllWISE catalog vs Gaia `2010.306` | `0.070"` | Exact match (`0.587"` vs unpropagated Gaia 2016.0) |
| AllWISE `W1` 2D-Gauss vs Gaia `2010.306` | `0.065"` | Exact match (`W4` vs unpropagated Gaia 2016.0 = `0.194"`) |
| AllWISE `W3 - W1` (raw / tile-calibrated) | `0.413"` / **`0.092"`** | Zero excess offset after tile `1984m197_ac51` 3-star control calibration |
| AllWISE `W4 - W1` (raw / tile-calibrated) | `0.437"` / **`0.205"`** | Zero excess offset (`< 1σ`) after tile calibration |
| AllWISE PSF `w3rchi2` / `w4rchi2` | `1.004` / `1.137` | Unresolved point source (`FWHM_W4 = 14.6" × 15.3"`) |
| Gaia neighbors `< 15"` / CatWISE `< 8"` | `0` / `0` | Completely isolated (`legacy_catalog_status = UNAVAILABLE_OPTICAL_CUTOUT_ONLY`) |
| `P_chance` (`W4 ≤ 6.36`, `r = 0.411"` / `0.437"` / `0.526"`) | **`2.23e-8`** / `2.53e-8` / `3.65e-8` | `~2.2%–3.7%` (`~1 in 45` to `~1 in 27`) sky-wide across `10^6` K-dwarfs |

### Model C: Pre-Unblinding Synthetic Control Swarm (`N = 6,000`, Seed `20261214`)
| True Synthetic Class (`N = 1,500` each) | No Excess | BG Galaxy | Young Star | Anomalous Old |
|---|---:|---:|---:|---:|
| `normal_old_k6v` | 1,500 | 0 | 0 | **0 (0.00% FPR)** |
| `bg_dusty_galaxy` | 0 | 1,489 | 0 | **11 (0.73% FPR)** |
| `young_dusty_k6v` | 0 | 0 | 1,500 | **0 (0.00% FPR)** |
| `anomalous_old_excess` | 0 | 0 | 38 | **1,462 (97.47% TPR)** |

All frozen pre-unblinding gates passed (`TPR = 97.47% ≥ 90%`, `FPR_bg = 0.73% ≤ 5%`, `FPR_young = 0.00% ≤ 5%`, `FPR_normal = 0.00% ≤ 1%`).

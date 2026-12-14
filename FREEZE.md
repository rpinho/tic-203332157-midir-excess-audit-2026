# Pre-Registered Forensic Analysis Freeze (`FREEZE.md`)

**Target:** `WISEA J131338.96-193804.5` (`TIC 203332157`)  
**Freeze Status:** FROZEN PRIOR TO REAL DATA SCORING / UNBLINDING  
**Compute Host:** Apple M4 (arm64)

## 1. Scientific Hypothesis & Competing Explanations
We test whether `WISEA J131338.96-193804.5` (`TIC 203332157`) is:
1. `ANOMALOUS_OLD_WARM_EXCESS`: A genuinely unexplained warm mid-IR excess (`T_dust ~ 150-500 K`, `f_IR >= 0.003`) around a confirmed old (`> 1 Gyr`), single K-dwarf, with no background galaxy/blend explanation.
2. `YOUNG_STAR_DEBRIS_DISK`: A genuine co-spatial warm debris/protoplanetary disk around a **young** star (`< 300 Myr`, e.g. Sco-Cen / TWA / YMG member, fast TESS rotator, elevated CMD, or UV/X-ray active).
3. `BACKGROUND_GALAXY_OR_BLEND`: A chance-aligned background dusty galaxy (`z ~ 0.5-2` or local ULIRG/DOG), optical/IR blend, or extended WISE source.
4. `NO_SIGNIFICANT_EXCESS_OR_ARTIFACT`: A false-positive WISE `W3/W4` artifact (`cc_flags != 0000`, `snr < 5`, or spurious photometry).

## 2. Frozen Three-Model Forensic Architecture

### Model A: Multi-Band SED + Stellar Age/Activity Audit (`src/sed_age.py`)
- **SED Estimator A1 (Full Optical+NIR+MIR Planck+Dust Fit):** Fit `(T_eff, R_*, A_V)` on optical (`G, BP, RP`, `g, r, i, z`) + 2MASS (`J, H, Ks`) + `W1`, then fit single-temperature blackbody excess `(T_dust, f_IR)` on residual `W2, W3, W4` fluxes.
- **SED Estimator A2 (Ks-Anchored Empirical K-Dwarf Excess):** Predict photospheric `W3, W4` directly from 2MASS `Ks` using Pecaut & Mamajek (2013) empirical K6V colors (`Ks - W3 = 0.08`, `Ks - W4 = 0.12`) to verify excess is robust to blackbody molecular-band systematics.
- **Excess Significance:** `snr_W3_ex = (F_W3 - F_W3_phot) / sigma_W3`, `snr_W4_ex = (F_W4 - F_W4_phot) / sigma_W4`. Require `max(snr_W3_ex, snr_W4_ex) >= 5.0` and `f_IR >= 0.003` (`0.3% L_*`) for a significant warm-IR excess.
- **6D Galactic Kinematics (`UVW` + `XYZ`):** Exact Johnson & Soderblom (1987) transformation from Gaia DR3 `(ra, dec, plx, pmra, pmdec, rv)` with `1,000`-draw Monte Carlo uncertainty propagation. Compute 6D Mahalanobis distance `D_6D` and Bayesian membership probability `P_YMG` across 14 Gagné et al. (2018) nearby young associations (US, UCL, LCC, TWA, Beta Pic, Tuc-Hor, Columba, Carina, Argus, AB Dor, Octans, Eps Cha, Eta Cha, 32 Ori) vs thin/thick disk field prior.
- **TESS Gyrochronology & Activity:** Lomb-Scargle periodogram (`0.1 - 15 d`) on detrended TESS light curves; measure `P_rot`, `LS_power`, `FAP`, `R_var` (95th-5th percentile amplitude), and `> 5 sigma` flare count.
- **Youth Score Criteria:** Flag as `YOUNG` if ANY of:
  - `P_YMG >= 0.50` (strong kinematic YMG member), OR
  - `P_rot < 10.0 d` with `LS_power >= 0.15` and `R_var >= 0.003` (consistent with spotted young K-dwarf, provided not a Gaia `RUWE > 1.4` close binary), OR
  - `Delta M_G <= -0.50 mag` above empirical K-dwarf MS (PMS elevation, when `RUWE < 1.4`), OR
  - Strong GALEX UV excess (`NUV - J < 7.5` for K5-K7V) + X-ray `log(L_X/L_bol) > -4.0`.

### Model B: 10-Year Multi-Epoch Co-Movement & Background-Galaxy Veto (`src/astrometry_veto.py`)
- **NEOWISE-R 10-Year Astrometry:** Bin 2014-2024 NEOWISE-R single-exposure `W1/W2` positions by 6-month sky pass (`>= 5` exposures/epoch); fit linear proper motion `mu_IR` and compare against Gaia DR3 `mu_Gaia` via co-movement ratio `alpha = (mu_IR . mu_Gaia) / |mu_Gaia|^2` and `Delta chi^2 = chi^2(mu=0) - chi^2(mu=mu_Gaia)`.
- **CatWISE2020 Cross-Check:** Compare CatWISE2020 `(pmra, pmdec)` directly with Gaia DR3 `(pmra, pmdec)`.
- **AllWISE (2010.5) vs Gaia Propagated (2010.5) Astrometric Offset:** Propagate Gaia DR3 (epoch 2016.0) back to AllWISE mean epoch (~2010.5) using Gaia proper motion. Measure exact angular separation `theta_AW_2010` and `theta_W4_2010` (if W4 FITS centroid is measured).
- **Deep Optical Neighbor / Galaxy Veto:** Search Gaia DR3, Pan-STARRS DR1/DR2, and Legacy Survey DR10 (`tractor`) within `15"` (critical zone `< 6"` = WISE W3/W4 PSF HWHM). Flag as `BACKGROUND_GALAXY_OR_BLEND` if:
  - An extended (`type != PSF`) Legacy DR10 galaxy or red optical/IR neighbor lies within `6"` AND accounts for or pulls the WISE `W3/W4` flux, OR
  - `theta_AW_2010 > 1.5"` (or `> 3.5 sigma_astrom`), OR
  - AllWISE `ext_flg >= 2` or `cc_flags` indicates diffraction spike/halo/ghost (`D, H, O, P`) in `W3` or `W4`, OR
  - `W1/W2` fails co-movement (`alpha < 0.3` and `Delta chi^2 < -9.0`, when `|mu_Gaia| > 15 mas/yr`).
- **Chance-Alignment Probability (`P_chance`):** Compute `P_chance = 1 - exp(-pi * theta^2 * Sigma_W4(<= W4_obs))` using empirical extragalactic W4 number counts.

### Model C: Synthetic Control Swarm (`src/synthetic_swarm.py`)
- Generate `N = 6,000` synthetic targets (`1,500` each of `normal_old_k6v`, `bg_dusty_galaxy`, `young_dusty_k6v`, `anomalous_old_excess`) with fixed RNG seed `20261214`.
- **Pre-Unblinding Gate:** Pipeline MUST achieve:
  - `TPR >= 0.90` on `anomalous_old_excess`
  - `FPR <= 0.05` on `bg_dusty_galaxy` misclassified as `anomalous_old_excess`
  - `FPR <= 0.05` on `young_dusty_k6v` misclassified as `anomalous_old_excess`
  - `FPR <= 0.01` on `normal_old_k6v` misclassified as `anomalous_old_excess`
- Only AFTER this gate passes and `FREEZE.md` + code are committed to git will the real data for `WISEA J131338.96-193804.5` (`TIC 203332157`) be scored.

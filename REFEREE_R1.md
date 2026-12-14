# Independent Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

**Target:** `WISEA J131338.96-193804.5` (`TIC 203332157`, Gaia DR3 `3507313007364356608`)  
**Repository:** `/Volumes/Scratch/home/dev/open-science/agy_swarm_1213/alien_tic_203332157_audit/`  
**Reviewed Commit:** `5c32c8e0002e28a4836fc224db428c8d5646d489` (Freeze commit: `74d0a6d2aa25b3928f6689161e4e832aad58d42d`)  
**Referee Mode:** Strict Independent Blind `CLEAN_ROOM` Audit (Round 1)  
**Verification Hosts:** M4 (`16 GB` RAM, Python 3.12.13, SciPy 1.18.1, NumPy 2.5.4, Pandas 3.0.6) & M5 (SHA-256 + lightweight independent recomputations)

---

## 1. Executive Summary

The core astrophysical findings of this pre-registered forensic audit are **mathematically sound and independently verified from the raw public archive files**: `WISEA J131338.96-193804.5` (`TIC 203332157`) is a genuinely old, single K5V–K6V main-sequence star (`d = 105.43 ± 0.19 pc`, `P_YMG = 2.79 × 10^-64`, `ΔM_G = +0.083 mag`, `RUWE = 1.129`, flat TESS Sector 64 & 10 light curves) with a textbook-clean, high-significance warm mid-IR excess (`T_dust = 219.8–229.4 K`, `f_IR = 1.08%–1.14% L_*`, `~1.34%–1.44%` at `A_V = 0`; `18.4σ / 17.0σ` in Model A1, `26.2σ / 20.7σ` in Model A2), `10.44`-year NEOWISE-R `W1/W2` co-movement (`α = 0.9815`, `Δχ² = +3,325.32`), and a single-star extragalactic `W4` chance-alignment probability of `2.44 × 10^-8` (`r = 0.43"`) to `3.65 × 10^-8` (`r = 0.526"`), corresponding to `~1 in 41` (`~2.4%`) to `~1 in 27` (`~3.7%`) across `10^6` searched stars.

However, the repository **cannot be accepted as-is** because of **3 MAJOR** and **4 MINOR** reproducibility, provenance, and attribution gaps identified during clean-room execution:
1. `python -m src.run_audit` **OOM-crashes (`exit 143`)** on both M4 (`16 GB` RAM) and M5 when running `scipy.signal.lombscargle` on the `102,678`-point 20-second TESS light curve under SciPy 1.18.1.
2. Key numbers cited in `RESULTS.md`, `README.md`, `LAUNCH_FACTS.md`, and `GRIEF.md` — specifically the **same-tile (`1984m197_ac51`) 3-star control calibration** (`0.40"`, `0.44"` SE → tile-calibrated `0.05"`, `0.31"`), the **2D-Gaussian FITS centroiding**, and the **Gaia DR3 RVS columns (`rv_nb_transits = 28`, `rv_chisq_pvalue = 0.1451`, `vbroad = 8.52 km/s`)** — are **absent from `src/`, `data/raw/`, `data/metadata/manifest.json`, and `results/audit_results.json`**, meaning they were produced off-pipeline and are not reproducible from the repository.
3. Credit to **`@chiefofautism`** is missing across all documentation, and `LAUNCH_FACTS.md` omits an explicit statement of the `W1/W2 ≠ W3/W4` co-movement limitation and the `~1-in-40` hidden background DOG alternative (which `GRIEF.md` handles well).

---

## 2. Independent Verification Ledger

| Check | Result | Independent Verification Evidence |
|---|---|---|
| **Manifest SHA-256 (`18` files)** | **PASS** | `18/18` raw files in `data/metadata/manifest.json` match byte count and SHA-256 bit-for-bit. *(Note: 1 extra untracked XML error file `data/raw/legacy_dr10_30arcsec.csv` exists on disk — see MINOR-1.)* |
| **Pre-Registration Freeze** | **PASS** | `git log` confirms `FREEZE.md`, `ASSUMPTIONS.md`, `src/`, `tests/`, and `results/synthetic_swarm_6000.json` were committed at `74d0a6d` before unblinding (`3265d49`). |
| **Permanent `pytest` Suite** | **PASS** | `7/7` tests passed on M4 in `21.60s` (`401` SciPy `precenter` deprecation warnings). |
| **Model C (`N = 6,000`, seed `20261214`)** | **PASS** | Clean-room rerun on M4 produced **byte-for-byte exact match** (`SYNTHETIC_SWARM_EXACT_MATCH`) to `results/synthetic_swarm_6000.json`: `TPR = 97.47%`, `FPR_bg = 0.73%`, `FPR_young = 0.00%`, `FPR_normal = 0.00%`. |
| **Clean-Room `python -m src.run_audit`** | **FAIL (MAJOR-1)** | Terminated with **`exit 143` (OOM/SIGTERM)** on both M4 (`peak memory footprint 3.52 GB` before kill) and M5 (`13.6 GB` RSS / `19.9 GB` peak footprint) inside `lombscargle` on the 20s TESS light curve (`102,678 × 4,000`). |
| **SED Model A1 & A2 (from raw CSVs)** | **PASS** | Independent script recovered exact values: A1 (`A_V ≤ 0.5`): `T_eff = 4312.1 K`, `R_* = 0.697 R_sun`, `A_V = 0.500`, `L_* = 0.1514 L_sun`, `T_dust = 219.81 K`, `f_IR = 1.079%`, `SNR(W3/W4) = 18.40σ / 17.01σ`. A1 (`A_V = 0`): `T_dust = 218.00 K`, `f_IR = 1.342%`. A2 (`Ks`-anchored): `T_dust = 229.42 K`, `f_IR = 1.144%` (`1.437%` at `A_V = 0`), `SNR(W3/W4) = 26.23σ / 20.67σ`. |
| **6D `(U,V,W)` & `P_YMG` Youth Veto** | **PASS** | Independent recomputation from raw Gaia DR3: `d = 105.4263 ± 0.1856 pc`, `(X,Y,Z) = (+49.70, -59.06, +71.80) pc`, `(U,V,W) = (+53.56, -4.92, +1.40) km/s` (`v_tot = 53.81 km/s`), `P_YMG = 2.786 × 10^-64` (closest: `UCL` at `17.595σ`), `M_G = 6.9715`, `ΔM_G = +0.0831 mag`. |
| **10.44-yr NEOWISE-R Co-Movement** | **PASS** | Independent recomputation from `neowiser_10yr.csv`: `186/263` clean rows, `22` epochs, `baseline = 10.4360 yr`, `pmra_ir = +80.749 ± 1.566`, `pmdec_ir = -37.649 ± 1.451 mas/yr`, `α = 0.9815`, `Δχ² = +3,325.32`, `W1 - W2 = -0.00059 ± 0.01765 mag`. |
| **AllWISE FITS Centroids & Tile Controls** | **PARTIAL (MAJOR-2)** | Independent 2D-Gaussian fit on `allwise_w1..w4_cutout.fits` confirms target-side offsets: `W1 = 0.070"` vs Gaia `2010.306`, `W3 - W1 = 0.448"` (`+0.219", -0.391"`), `W4 - W1 = 0.477"` (`+0.354", -0.320"`), `FWHM_W4 = 14.4" × 15.1"`, `W4` vs unpropagated Gaia `2016.0` = `0.206"`. **However**, neither the 2D-Gaussian fitter nor the 3 same-tile (`1984m197_ac51`) control stars (`0.40"`, `0.44"` → calibrated `0.05"`, `0.31"`) exist in `src/`, `data/raw/`, or `audit_results.json` (which only has intensity-weighted centroids `W1 = 0.259"`, `W3 = 0.538"`, `W4 = 0.526"`). |
| **Background-Galaxy `P_chance`** | **PASS** | `Σ_gal(W4 ≤ 6.360) = 0.5445 deg^-2`. At `r = 0.43"`: `P_single = 2.441 × 10^-8`, `10^6`-star expectation `0.0244` (`1 in 41.0`). At `r = 0.526"` (pipeline intensity-weighted `W4`): `P_single = 3.654 × 10^-8`, `10^6`-star expectation `0.0365` (`1 in 27.4`). |
| **Overclaiming & Attribution Audit** | **PARTIAL (MAJOR-3)** | No "aliens" or "Dyson sphere confirmed" overclaims anywhere. `GRIEF.md` is commendably rigorous on `W1/W2 ≠ W3/W4`, `~1-in-40` hidden DOG, and natural extreme debris disk prior. **However**, `@chiefofautism` is not credited anywhere, and `LAUNCH_FACTS.md` needs the explicit `~1-in-40` hidden DOG and `W1/W2 ≠ W3/W4` caveats. |

---

## 3. Detailed Findings

### FATAL Findings
*None.* No mathematical error, data fabrication, or scientific invalidity was found in the core audit.

### MAJOR Findings (Must Fix Before `ACCEPT`)

1. **[MAJOR-1] Clean-Room `python -m src.run_audit` OOM-Crashes (`exit 143`) on Both M4 and M5**
   - **Location:** `src/sed_age.py:436` (`analyze_tess_lightcurve`).
   - **Root Cause:** Passing the `102,678`-point 20-second cadence TESS SPOC light curve (`tess_spoc_tess2023096110322-s0064-0000000203332157-0257-a_fast.fits`) with `n_freqs = 4000` into `scipy.signal.lombscargle` under SciPy 1.18.1 allocates full `(N_pts, N_freqs)` 2D trig arrays (`> 13–19 GB` peak RAM), triggering SIGTERM/OOM kill on both M4 (`16 GB`) and M5. Even the 2-minute cadence file (`17,386` points, `n_freqs = 2000`) consumed `2.11 GB` RSS.
   - **Required Fix:** Evaluate `lombscargle` in frequency chunks (e.g., `200` frequencies per chunk) and/or bin `> 20,000`-point light curves to 2-minute cadence before the `0.15–15 d` periodogram, and drop deprecated `precenter=True` (since `y_c` is already mean-subtracted). Re-verify that a fresh-clone rerun of `python -m src.run_audit` finishes cleanly with `< 0.35 GB` peak RAM and matches `results/audit_results.json` byte-for-byte.

2. **[MAJOR-2] Off-Pipeline Unarchived Numbers Cited in `RESULTS.md`, `README.md`, `LAUNCH_FACTS.md`, `GRIEF.md`, and `STATUS.md`**
   - **Evidence:**
     - **Same-tile control calibration (`1984m197_ac51`) & 2D-Gaussian FITS centroids:** `RESULTS.md` and `LAUNCH_FACTS.md` report 2D-Gaussian centroids (`W1 = 0.067"`, `W3 - W1 = 0.427"`, `W4 - W1 = 0.432"`, `FWHM_W4 = 14.6" × 15.4"`) and 3 same-tile control stars (`0.40"`, `0.44"` SE → tile-calibrated `W3 = 0.05"`, `W4 = 0.31"`). None of this code or raw control data exists in `src/`, `data/raw/`, `data/metadata/manifest.json`, or `results/audit_results.json`.
     - **Gaia DR3 RVS columns:** `rv_nb_transits = 28`, `rv_chisq_pvalue = 0.1451`, and `vbroad = 8.52 km/s` are cited across all markdown summaries, but `src/fetch_data.py` does not query these columns, `data/raw/gaia_dr3_60arcsec.csv` does not contain them, and `results/audit_results.json` does not record them.
   - **Required Fix:** Bring both into the reproducible pipeline: (a) add `rv_nb_transits, rv_chisq_pvalue, vbroad` to the Gaia DR3 TAP query in `src/fetch_data.py` and propagate them into `results/audit_results.json`; (b) add the 2D-Gaussian FITS centroid fitter + same-tile `1984m197_ac51` control-star cutouts/analysis into `src/fetch_data.py`, `src/fits_utils.py`, `src/run_audit.py`, `data/metadata/manifest.json`, and `results/audit_results.json` (and add a unit test in `tests/test_pipeline.py`). Reconcile the `P_chance` radius (`0.43"` vs `0.526"`) so `RESULTS.md`, `LAUNCH_FACTS.md`, and `audit_results.json` report consistent numbers.

3. **[MAJOR-3] Missing `@chiefofautism` Attribution & Explicit Hidden-DOG Caveat in `LAUNCH_FACTS.md`**
   - **Evidence:** `@chiefofautism` is not credited anywhere in `README.md`, `RESULTS.md`, `GRIEF.md`, or `LAUNCH_FACTS.md`. Furthermore, `LAUNCH_FACTS.md` cites `~2.4% sky-wide with 10^6 trial factor` without explicitly stating that (i) `W1/W2` NEOWISE-R co-movement does **not** prove `W3/W4` co-movement, and (ii) an optically hidden `< 0.5"` background DOG behind the saturated star remains a `~1-in-40` uneliminated alternative (alongside a natural old-star extreme warm debris disk).
   - **Required Fix:** Credit `@chiefofautism` in `README.md` and `LAUNCH_FACTS.md`, and add an explicit caveat bullet in `LAUNCH_FACTS.md` mirroring `GRIEF.md` §1 & §4.

### MINOR Findings (Recommended Fixes)

1. **[MINOR-1] Untracked Failed XML File `data/raw/legacy_dr10_30arcsec.csv` Masked as `N_ext<6" = 0`:**
   - `data/raw/legacy_dr10_30arcsec.csv` (617 bytes, absent from `manifest.json`) is a VOTABLE XML error (`CannotGetJdbcConnectionException`). `_safe_csv()` silently returns an empty DataFrame, causing `audit_results.json` and Figure 1 Panel C to report `n_extended_legacy_within_6 = 0` without noting that the Tractor catalog failed to download. Remove the stale XML file, fetch a valid Legacy DR10 Tractor table (and log it in `manifest.json`), or explicitly mark `legacy_catalog_status: "UNAVAILABLE_OPTICAL_CUTOUT_ONLY"` in `audit_results.json` and Figure 1.
2. **[MINOR-2] `gaia_source_id` Precision Loss & `cc_flags` Coercion in `results/audit_results.json`:**
   - `audit_results.json` records `"gaia_source_id": "3.5073130073643566e+18"` (corrupting the last 3 digits of `3507313007364356608`) and `"cc_flags": "0"` instead of `"0000"`. Fix `_safe_csv()` or `pd.read_csv()` calls in `src/run_audit.py` to pass `dtype={"source_id": str}` and `dtype={"cc_flags": str}`.
3. **[MINOR-3] Figure 1 Panel A Unreddened Model Curve & Y-Axis Clipping (`src/run_audit.py:411,434`):**
   - `stellar_fnu_jy(lam_grid, sed["teff_k"], sed["r_rsun"], t_info["dist_pc"], sed["av_mag"])` omits `al_av`, plotting the unreddened (`A_V = 0`) photosphere over the reddened (`A_V = 0.50`) optical points, and `ylim=(1e-15, 2e-10)` clips the SED peak. Pass interpolated `A_lambda/A_V` on `lam_grid` and increase `ylim` top to `5e-10`.
4. **[MINOR-4] TESS 20s vs 2-min Flare Count Transparency:**
   - `RESULTS.md` and `LAUNCH_FACTS.md` report `0 flares in 2-min cadence`, whereas `audit_results.json` (`tess_best`, 20s cadence) records `n_flares = 6` (unconfirmed single-cadence spikes absent in the simultaneous 2-min SPOC light curve). Add a brief parenthetical note in `RESULTS.md` explaining the 20s vs 2-min discrepancy.

---

## 4. Verdict

**`VERDICT: MINOR_REVISION`**

The underlying science and frozen classification (`ANOMALOUS_OLD_WARM_EXCESS`, with honest `~1-in-40` hidden-DOG and natural extreme-debris-disk caveats) are solid and independently verified. Resolving **MAJOR-1** (chunked/memory-safe `lombscargle` so fresh-clone `src.run_audit` completes cleanly), **MAJOR-2** (bringing the 2D-Gaussian FITS fitter, same-tile `1984m197_ac51` control-star calibration, and Gaia RVS columns into the reproducible pipeline & manifest), **MAJOR-3** (`@chiefofautism` credit + explicit hidden-DOG caveat in `LAUNCH_FACTS.md`), and **MINOR-1..4** will bring this repository to publication-grade `ACCEPT` in Round 2.

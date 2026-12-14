# Forensic Audit Status Ledger (`STATUS.md`)

**Last Updated (UTC):** 2026-12-14T12:35:00Z  
**Target:** `WISEA J131338.96-193804.5` (`TIC 203332157`, Gaia DR3 `3507313007364356608`)  
**Repository:** `tic-203332157-midir-excess-audit-2026`  
**Compute Host:** Apple M4 (arm64)

## Milestones
- [x] `ASSUMPTIONS.md` & `FREEZE.md` written and committed to git (`74d0a6d`) **before** scoring real target data.
- [x] **Model C Synthetic Control Swarm (`N = 6,000`, seed `20261214`):** `gates_passed = true` (`TPR = 97.47%`, `FPR_bg = 0.73%`, `FPR_young = 0.00%`, `FPR_normal = 0.00%`).
- [x] **Multi-Archive Public Data Fetched & Checksummed (`data/metadata/manifest.json`, 28 raw files, 0 extra files):** Gaia DR3 (with `rv_nb_transits`, `rv_chisq_pvalue`, `vbroad`), AllWISE, 2MASS, CatWISE2020, 10.44-yr NEOWISE-R (`263` exposures), TIC v8.2, Pan-STARRS DR2 (`89` rows), GALEX (`0` detections), MAST TESS SPOC Sector 64 (`20s` + `2-min`) & Sector 10 FFI, Legacy DR10 optical cutout, AllWISE `W1–W4` FITS cutouts, and 3 same-tile (`1984m197_ac51`) zero-excess control stars + their `W1/W3/W4` FITS cutouts.
- [x] **Unblinded Forensic Audit Executed (`results/audit_results.json`, `fig1_tic203332157_audit.png`):**
  - Verdict: **`ANOMALOUS_OLD_WARM_EXCESS`**
  - `T_dust = 219.8 K` (`f_IR = 1.08% L_*`, Model A1) / `229.4 K` (`f_IR = 1.14% L_*`, Model A2); `W3 = 8.291` (`SNR 50.7`, `w3rchi2 = 1.004`), `W4 = 6.360` (`SNR 21.7`, `w4rchi2 = 1.137`), `cc_flags = "0000"`, `ext_flg = 0`.
  - Old single K5V–K6V confirmed: `d = 105.43 pc`, `(U, V, W) = (+53.56, -4.92, +1.40) km/s`, `P_YMG = 2.79e-64`, `ΔM_G = +0.08 mag`, `RUWE = 1.129`, `rv_nb_transits = 28`, `rv_chisq_pvalue = 0.1451`, `vbroad = 8.52 km/s`, flat TESS LC (`LS = 0.008`, `0` flares in 2-min cadence; `6` unconfirmed single-cadence spikes in 20s cadence).
  - Co-spatiality confirmed: NEOWISE-R `α = 0.981` (`Δχ² = +3,325.3`); AllWISE 2D-Gaussian `W1 = 0.065"`, `W3 = 0.411"`, `W4 = 0.411"`, raw `W3 - W1 = 0.413"` SE & `W4 - W1 = 0.437"` SE matching 3 archived tile `1984m197_ac51` control stars (`0.330"`, `0.255"` SE) -> **tile-calibrated offsets `W3 = 0.092"`, `W4 = 0.205"`**.
  - Single-star `P_chance(W4 ≤ 6.36) = 2.23 × 10^-8` (`r = 0.411"` 2D-Gauss `W4`), `2.53 × 10^-8` (`r = 0.437"` raw `W4 - W1`), `3.65 × 10^-8` (`r = 0.526"` intensity-weighted `W4`), i.e., `~2.2%–3.7%` (`~1 in 40`) sky-wide with `10^6` trial factor.
- [x] **Blind Referee R1 Fixes Completed (3 MAJOR + 4 MINOR):** Chunked/2-min-binned memory-safe Lomb-Scargle (`0.29 GB` peak memory footprint, `0` warnings), archived 2D-Gaussian + same-tile control calibration + Gaia RVS columns in pipeline & manifest, `@chiefofautism` attribution + explicit `W1/W2 ≠ W3/W4` / hidden-DOG caveat in `LAUNCH_FACTS.md`, `dtype=str` IDs/flags, Legacy catalog status handling, Fig 1 Panel A reddening & ylim, and TESS 20s vs 2-min flare note.
- [x] Permanent `pytest` suite (`10/10` passing in `4.19s`, `0` warnings) & fresh-clone clean-room verification (`FRESH_CLONE_EXACT_MATCH` — byte-for-byte identical `results/audit_results.json`, `< 0.35 GB` peak footprint).

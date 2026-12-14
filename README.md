# Forensic Audit of `WISEA J131338.96-193804.5` (`TIC 203332157`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25192322.svg)](https://doi.org/10.5281/zenodo.25192322)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Independent, pre-registered multi-archive forensic audit testing whether the `~220 K`, `~1.1%–1.4% L_*` mid-IR excess around the `105.4 pc` K5V–K6V star `WISEA J131338.96-193804.5` (`TIC 203332157`, Gaia DR3 `3507313007364356608`) is a genuine unexplained warm-IR anomaly / rare old-star extreme debris disk, or a background dusty galaxy, young star, binary, or WISE artifact.

**Attribution:** Credit to **`@chiefofautism`** for originally flagging `WISEA J131338.96-193804.5` (`TIC 203332157`) as a candidate warm mid-IR excess anomaly and bringing it to public attention for independent verification.

![Forensic Audit of TIC 203332157](fig1_tic203332157_audit.png)

## Key Result
- **Frozen Verdict:** **`ANOMALOUS_OLD_WARM_EXCESS`** (survives all automated and manual vetoes).
- **Warm-IR Excess:** `T_dust = 219.8 K` (`f_IR = 1.08% L_*`, Model A1) / `229.4 K` (`f_IR = 1.14% L_*`, Model A2; `~1.34%–1.44%` at `A_V = 0`); AllWISE `W3 = 8.291` (`SNR 50.7`, `w3rchi2 = 1.004`), `W4 = 6.360` (`SNR 21.7`, `w4rchi2 = 1.137`), `cc_flags = 0000`, `ext_flg = 0`.
- **Confirmed Old Single Star:** `d = 105.43 ± 0.19 pc`, `(U, V, W) = (+53.56, -4.92, +1.40) km/s`, `P_YMG = 2.8 × 10^-64`, `ΔM_G = +0.08 mag`, `RUWE = 1.129`, `rv_chisq_pvalue = 0.1451` (28 Gaia RVS transits, `vbroad = 8.52 km/s`), flat TESS Sector 64 & 10 light curves (`LS = 0.008`, `0` flares in 2-min cadence), `0` GALEX detections.
- **Co-Spatiality:** Tile-calibrated (`1984m197_ac51`, 3 zero-excess control stars) AllWISE 2D-Gaussian `W3 - W1` and `W4 - W1` offsets are **`0.092"`** and **`0.205"`** (raw `0.413"` and `0.437"` SE vs control mean `0.330"` and `0.255"` SE; `< 1σ` residual); 10.44-year NEOWISE-R `W1/W2` co-moves with Gaia (`α = 0.981, Δχ² = +3,325.3`).
- **Remaining Open Hypothesis (see `GRIEF.md`):** `W1/W2` co-movement does **not** prove `W3/W4` co-movement. An optically hidden (`< 0.5"` behind the saturated `G = 12.5` star) `W4 = 6.36` (`24 mJy`) background dusty galaxy remains a `~1-in-40` sky-wide alternative (`P_chance = 2.23 × 10^-8` at `r = 0.411"` 2D-Gaussian `W4` vs Gaia `2010.3`, `2.53 × 10^-8` at `r = 0.437"` raw `W4 - W1`, `3.65 × 10^-8` at `r = 0.526"` intensity-weighted `W4`, i.e., `~2.2%–3.7%` across `10^6` searched stars). Because the star has moved `1.51"` since 2010.3, a single JWST/MIRI, VLT/VISIR, or ALMA observation will definitively settle co-movement.

## Reproduction
```bash
pytest -v
python -m src.synthetic_swarm   # Model C: 6,000-target calibration
python -m src.fetch_data        # Fetch public archive data + SHA-256 manifest
python -m src.run_audit         # Run Models A & B + generate fig1_tic203332157_audit.png
```

## Files
- `FREEZE.md` — Pre-registered 3-model forensic protocol (committed at `74d0a6d` before unblinding).
- `ASSUMPTIONS.md` — Explicit assumptions with proofs/counterexamples.
- `RESULTS.md` — Full quantitative breakdown across Models A, B, and C.
- `GRIEF.md` — Adversarial referee critique and decisive follow-up test.
- `LAUNCH_FACTS.md` — Compact verified facts sheet.
- `REFEREE_R1.md` — Independent blind clean-room referee report (Round 1, `MAJOR REVISION`).
- `REFEREE_R2.md` — Independent blind clean-room referee report (Round 2, `VERDICT: ACCEPT`).
- `STATUS.md` — Audit & verification status summary.
- `fig1_tic203332157_audit.png` — 4-panel SED, 10-yr NEOWISE-R, Legacy DR10, and TESS summary figure.
- `data/metadata/manifest.json` — Exact URLs, queries, and SHA-256 checksums of all 28 raw archive files (including the 3 same-tile `1984m197_ac51` control stars).

## Authorship, AI-Assistance Disclosure & License

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Credit:** Original candidate identification by `@chiefofautism`.
- **AI-Assistance Disclosure:** Directed and reviewed by Ricardo Pinho; pipeline implementation, statistical modeling, synthetic calibration, and independent blind clean-room refereeing were performed with AI assistance. All measurements are reproduced directly from public ESA Gaia DR3, IRSA (AllWISE, 2MASS, CatWISE2020, NEOWISE-R), MAST (TESS SPOC, TIC v8.2, Pan-STARRS DR2, GALEX), and Legacy Survey DR10 archives, verified against SHA-256 checksums (`28/28` raw files), and locked by 10 automated `pytest` regression tests. Not externally peer-reviewed.
- **License:** [CC BY 4.0](LICENSE)

## Citation

If you use this code, protocol, or forensic audit, please cite the Zenodo archive (see [`CITATION.cff`](CITATION.cff)):

```bibtex
@software{pinho_2026_tic_203332157,
  author       = {Pinho, Ricardo},
  title        = {{Independent Pre-Registered Forensic Audit of WISEA J131338.96-193804.5 (TIC 203332157): Confirmed 220-229 K ~1.1% L* Mid-IR Excess on an Old Single 105 pc K5V-K6V Star}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25192322},
  url          = {https://doi.org/10.5281/zenodo.25192322}
}
```

- **Version DOI (v1.0.0):** [10.5281/zenodo.25192322](https://doi.org/10.5281/zenodo.25192322)
- **Concept DOI (all versions):** [10.5281/zenodo.25192321](https://doi.org/10.5281/zenodo.25192321)

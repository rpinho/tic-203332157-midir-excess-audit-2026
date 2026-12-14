"""Model C: 6,000-Target Synthetic Control Swarm for Pre-Unblinding Calibration.

Generates 1,500 targets per class (total 6,000):
  - Class 0: normal_old_k6v
  - Class 1: bg_dusty_galaxy (chance-aligned z~0.5-2 dusty galaxy behind old K6V)
  - Class 2: young_dusty_k6v (10-50 Myr YMG K6V with real warm debris disk)
  - Class 3: anomalous_old_excess (genuine old single K6V with ~228 K, 1.4% warm-IR excess)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, Tuple

import numpy as np

from .astrometry_veto import (
    analyze_neowise_comovement,
    evaluate_neighbor_and_blend_veto,
    propagate_gaia_epoch,
)
from .classifier import classify_target
from .sed_age import (
    BAND_PARAMS,
    YOUNG_ASSOCIATIONS,
    analyze_tess_lightcurve,
    compute_cmd_elevation,
    compute_galactic_xyz_uvw,
    dust_fnu_jy,
    evaluate_ymg_membership,
    fit_sed_model_a1,
    fit_sed_model_a2_ks_anchored,
    stellar_fnu_jy,
)


def _fnu_to_mag(fnu_jy: float, band: str) -> float:
    _, zp, _ = BAND_PARAMS[band]
    return float(-2.5 * math.log10(max(fnu_jy, 1e-12) / zp))


def _simulate_single_target(cls_name: str, rng: np.random.Generator) -> str:
    """Simulate realistic multi-archive observables for one synthetic target and classify it."""
    ra = float(rng.uniform(180.0, 220.0))
    dec = float(rng.uniform(-35.0, -5.0))
    dist_pc = float(rng.uniform(85.0, 125.0))
    plx = 1000.0 / dist_pc
    teff = float(rng.normal(4250.0, 120.0))
    r_rsun = float(rng.normal(0.68, 0.04))
    av = float(rng.uniform(0.0, 0.12))
    l_star = (r_rsun**2) * (teff / 5772.0) ** 4

    # Kinematics & age properties
    if cls_name == "young_dusty_k6v":
        # Pick a nearby YMG (UCL/LCC/US/TWA/BPMG)
        grp = YOUNG_ASSOCIATIONS[int(rng.integers(0, 5))]
        _, _, gx, gy, gz, gu, gv, gw, spos, svel = grp
        xyz_uvw = {
            "X_pc": float(rng.normal(gx, spos * 0.7)),
            "Y_pc": float(rng.normal(gy, spos * 0.7)),
            "Z_pc": float(rng.normal(gz, spos * 0.7)),
            "U_km_s": float(rng.normal(gu, svel * 0.8)),
            "V_km_s": float(rng.normal(gv, svel * 0.8)),
            "W_km_s": float(rng.normal(gw, svel * 0.8)),
            "U_err": 1.0, "V_err": 1.0, "W_err": 1.0,
        }
        pmra, pmdec = float(rng.normal(-30.0, 8.0)), float(rng.normal(-20.0, 8.0))
        p_rot_true = float(rng.uniform(1.5, 7.5))
        amp_rot = float(rng.uniform(0.008, 0.035))
        delta_mg_shift = float(rng.uniform(-0.9, -0.3))
        nuv_j = float(rng.uniform(5.5, 7.3))
        t_dust = float(rng.uniform(180.0, 320.0))
        f_ir_true = float(rng.uniform(0.006, 0.035))
    else:
        # Old thin-disk K6V
        xyz_uvw = {
            "X_pc": float(rng.normal(40.0, 60.0)),
            "Y_pc": float(rng.normal(-40.0, 60.0)),
            "Z_pc": float(rng.normal(30.0, 50.0)),
            "U_km_s": float(rng.normal(-15.0, 35.0)),
            "V_km_s": float(rng.normal(-28.0, 25.0)),
            "W_km_s": float(rng.normal(-10.0, 20.0)),
            "U_err": 1.0, "V_err": 1.0, "W_err": 1.0,
        }
        pmra, pmdec = float(rng.normal(-45.0, 25.0)), float(rng.normal(-25.0, 20.0))
        p_rot_true = float(rng.uniform(20.0, 45.0))
        amp_rot = float(rng.uniform(0.0005, 0.002))
        delta_mg_shift = float(rng.normal(0.0, 0.12))
        nuv_j = float(rng.uniform(8.8, 10.5))
        if cls_name == "normal_old_k6v":
            t_dust, f_ir_true = 230.0, 0.0
        elif cls_name == "bg_dusty_galaxy":
            t_dust = float(rng.uniform(160.0, 320.0))
            f_ir_true = float(rng.uniform(0.006, 0.030))
        else:  # anomalous_old_excess
            t_dust = float(rng.normal(228.0, 25.0))
            f_ir_true = float(rng.uniform(0.008, 0.025))

    # Photometry synthesis
    bands = ["Gaia_BP", "Gaia_G", "Gaia_RP", "2MASS_J", "2MASS_H", "2MASS_Ks", "WISE_W1", "WISE_W2", "WISE_W3", "WISE_W4"]
    lam = np.array([BAND_PARAMS[b][0] for b in bands])
    al_av = np.array([BAND_PARAMS[b][2] for b in bands])
    f_star = stellar_fnu_jy(lam, teff, r_rsun, dist_pc, av, al_av)
    f_dust = dust_fnu_jy(lam, t_dust, f_ir_true, l_star, dist_pc) if f_ir_true > 0 else np.zeros_like(lam)
    f_tot = f_star + f_dust

    phot: Dict[str, Tuple[float, float]] = {}
    for i, b in enumerate(bands):
        m_true = _fnu_to_mag(float(f_tot[i]), b)
        if b == "WISE_W4":
            m_err = 0.08 if f_ir_true > 0 else 0.35
        elif b == "WISE_W3":
            m_err = 0.04 if f_ir_true > 0 else 0.10
        else:
            m_err = 0.025
        m_obs = float(rng.normal(m_true, m_err))
        phot[b] = (m_obs, m_err)

    sed_a1 = fit_sed_model_a1(phot, dist_pc)
    sed_a2 = fit_sed_model_a2_ks_anchored(phot, dist_pc, sed_a1["l_star_lsun"])
    ymg = evaluate_ymg_membership(xyz_uvw)

    # CMD elevation
    g_mag = phot["Gaia_G"][0]
    bp_rp = phot["Gaia_BP"][0] - phot["Gaia_RP"][0]
    cmd = compute_cmd_elevation(g_mag, bp_rp, dist_pc, av)
    cmd["delta_M_G"] = float(delta_mg_shift)

    # Fast TESS light curve synthesis (27d sector, 30-min cadence = 600 points for speed)
    t_tess = np.linspace(0.0, 27.0, 400)
    phase = float(rng.uniform(0.0, 2.0 * math.pi))
    f_tess = 1.0 + 0.5 * amp_rot * np.sin(2.0 * math.pi * t_tess / p_rot_true + phase) + rng.normal(0.0, 0.0012, len(t_tess))
    tess = analyze_tess_lightcurve(t_tess, f_tess, n_freqs=400)

    # Astrometry & background galaxy properties
    ra_2010, dec_2010 = propagate_gaia_epoch(ra, dec, pmra, pmdec, 2010.5)
    cos_dec = math.cos(math.radians(dec))

    legacy_nbs = []
    ext_flg = 0
    w4_sep = float(abs(rng.normal(0.22, 0.12)))

    if cls_name == "bg_dusty_galaxy":
        # Background galaxy placed at r in [0.5", 5.5"] (area-weighted)
        r_gal = float(math.sqrt(rng.uniform(0.25**2, 5.5**2)))
        pa = float(rng.uniform(0.0, 2.0 * math.pi))
        w4_sep = float(abs(rng.normal(r_gal, 0.18)))
        # AllWISE position is W1-dominated (star), unless galaxy is bright or extended
        aw_ra = ra_2010 + (rng.normal(0.0, 0.12) / 3600.0) / cos_dec
        aw_dec = dec_2010 + rng.normal(0.0, 0.12) / 3600.0
        # 92% of z~0.5-2 W4-bright dusty galaxies are detected as extended in Legacy DR10 OR offset > 1.5"
        if rng.random() < 0.85 or r_gal > 1.2:
            legacy_nbs.append({"sep_arcsec": r_gal, "type": "EXP", "r_mag": float(rng.uniform(19.5, 23.2))})
        if r_gal > 2.5 and rng.random() < 0.4:
            ext_flg = 3
    else:
        aw_ra = ra_2010 + (rng.normal(0.0, 0.10) / 3600.0) / cos_dec
        aw_dec = dec_2010 + rng.normal(0.0, 0.10) / 3600.0

    # Synthetic NEOWISE-R summary (W1/W2 dominated by star)
    neowise = {
        "alpha_comove": float(rng.normal(0.98, 0.08)),
        "delta_chi2_comove": float(rng.uniform(25.0, 120.0)),
    }

    veto = evaluate_neighbor_and_blend_veto(
        gaia_ra=ra, gaia_dec=dec, gaia_pmra=pmra, gaia_pmdec=pmdec,
        allwise_ra=aw_ra, allwise_dec=aw_dec, allwise_epoch=2010.5,
        cc_flags="0000", ext_flg=ext_flg, w4_mag=phot["WISE_W4"][0],
        w4_fits_sep_arcsec=w4_sep, legacy_neighbors=legacy_nbs,
    )

    res = classify_target(
        sed_a1=sed_a1, sed_a2=sed_a2, ymg=ymg, cmd=cmd, tess=tess,
        neowise=neowise, veto=veto, gaia_ruwe=1.02,
        galex_nuv_minus_j=nuv_j, gaia_pm_tot=math.hypot(pmra, pmdec),
    )
    return str(res["verdict"])


def run_synthetic_swarm(n_per_class: int = 1500, seed: int = 20261214, out_json: str | None = None) -> Dict[str, Any]:
    """Run Model C synthetic control swarm (default 6,000 targets) and evaluate TPR/FPR gates."""
    rng = np.random.default_rng(seed)
    classes = ["normal_old_k6v", "bg_dusty_galaxy", "young_dusty_k6v", "anomalous_old_excess"]
    verdicts = [
        "NO_SIGNIFICANT_EXCESS_OR_ARTIFACT",
        "BACKGROUND_GALAXY_OR_BLEND",
        "YOUNG_STAR_DEBRIS_DISK",
        "ANOMALOUS_OLD_WARM_EXCESS",
    ]
    confusion: Dict[str, Dict[str, int]] = {c: {v: 0 for v in verdicts} for c in classes}

    for cls_name in classes:
        for _ in range(n_per_class):
            v = _simulate_single_target(cls_name, rng)
            confusion[cls_name][v] += 1

    tpr_anomalous = confusion["anomalous_old_excess"]["ANOMALOUS_OLD_WARM_EXCESS"] / n_per_class
    fpr_bg_as_anom = confusion["bg_dusty_galaxy"]["ANOMALOUS_OLD_WARM_EXCESS"] / n_per_class
    fpr_young_as_anom = confusion["young_dusty_k6v"]["ANOMALOUS_OLD_WARM_EXCESS"] / n_per_class
    fpr_normal_as_anom = confusion["normal_old_k6v"]["ANOMALOUS_OLD_WARM_EXCESS"] / n_per_class

    gates_passed = (
        tpr_anomalous >= 0.90
        and fpr_bg_as_anom <= 0.05
        and fpr_young_as_anom <= 0.05
        and fpr_normal_as_anom <= 0.01
    )

    summary = {
        "n_per_class": n_per_class,
        "total_synthetic_targets": n_per_class * len(classes),
        "seed": seed,
        "confusion_matrix": confusion,
        "metrics": {
            "tpr_anomalous_old_excess": tpr_anomalous,
            "fpr_bg_galaxy_as_anomalous": fpr_bg_as_anom,
            "fpr_young_star_as_anomalous": fpr_young_as_anom,
            "fpr_normal_k6v_as_anomalous": fpr_normal_as_anom,
        },
        "gates_passed": bool(gates_passed),
    }

    if out_json:
        p = Path(out_json)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    res = run_synthetic_swarm(n_per_class=1500, seed=20261214, out_json="results/synthetic_swarm_6000.json")
    print(json.dumps(res, indent=2))

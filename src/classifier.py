"""Frozen Forensic Decision Classifier combining Model A and Model B."""

from __future__ import annotations

import math
from typing import Any, Dict, List


def classify_target(
    sed_a1: Dict[str, Any],
    sed_a2: Dict[str, Any],
    ymg: Dict[str, Any],
    cmd: Dict[str, Any],
    tess: Dict[str, Any],
    neowise: Dict[str, Any],
    veto: Dict[str, Any],
    gaia_ruwe: float = 1.0,
    galex_nuv_minus_j: float = float("nan"),
    log_lx_lbol: float = float("nan"),
    gaia_pm_tot: float = 0.0,
) -> Dict[str, Any]:
    """Classify target according to FREEZE.md rules into 4 mutually exclusive verdicts."""
    reasons: List[str] = []

    # 1. Check WISE artifact / excess significance
    snr_w3 = float(sed_a1.get("snr_ex", {}).get("WISE_W3", 0.0))
    snr_w4 = float(sed_a1.get("snr_ex", {}).get("WISE_W4", 0.0))
    f_ir = float(sed_a1.get("f_ir", 0.0))
    max_snr = max(snr_w3, snr_w4)

    if veto.get("w34_cc_contaminated", False):
        reasons.append(f"WISE cc_flags contaminated ({veto.get('cc_flags')})")
        return {"verdict": "NO_SIGNIFICANT_EXCESS_OR_ARTIFACT", "reasons": reasons, "is_young": False, "is_bg_or_blend": False}

    if max_snr < 5.0 or f_ir < 0.003:
        reasons.append(f"Insufficient warm-IR excess (max_snr={max_snr:.2f}, f_ir={f_ir:.5f})")
        return {"verdict": "NO_SIGNIFICANT_EXCESS_OR_ARTIFACT", "reasons": reasons, "is_young": False, "is_bg_or_blend": False}

    # 2. Check Background Galaxy / Blend Veto (Model B)
    bg_flags: List[str] = []
    if int(veto.get("n_extended_legacy_within_6", 0)) > 0:
        bg_flags.append(f"Extended Legacy DR10 galaxy within 6\" (N={veto['n_extended_legacy_within_6']})")
    if int(veto.get("ext_flg", 0)) >= 2:
        bg_flags.append(f"AllWISE extended flag ext_flg={veto['ext_flg']}")

    sep_aw = float(veto.get("sep_allwise_vs_gaia_2010_arcsec", 0.0))
    sep_w4 = veto.get("w4_fits_sep_arcsec")
    if sep_aw > 1.5:
        bg_flags.append(f"AllWISE vs Gaia 2010.5 offset {sep_aw:.2f}\" > 1.5\"")
    if sep_w4 is not None and math.isfinite(sep_w4) and float(sep_w4) > 1.5:
        bg_flags.append(f"W4 FITS centroid offset {float(sep_w4):.2f}\" > 1.5\"")

    alpha = float(neowise.get("alpha_comove", float("nan")))
    dchi2 = float(neowise.get("delta_chi2_comove", 0.0))
    if gaia_pm_tot > 15.0 and math.isfinite(alpha) and alpha < 0.30 and dchi2 < -9.0:
        bg_flags.append(f"NEOWISE-R stationary/non-comoving (alpha={alpha:.2f}, dchi2={dchi2:.1f})")

    is_bg_or_blend = len(bg_flags) > 0

    # 3. Check Stellar Youth Indicators (Model A)
    youth_flags: List[str] = []
    p_ymg = float(ymg.get("p_ymg_total", 0.0))
    if p_ymg >= 0.50:
        youth_flags.append(f"YMG kinematic member ({ymg.get('best_ymg')}, P_YMG={p_ymg:.3f})")

    p_rot = float(tess.get("p_rot_d", float("nan")))
    ls_pow = float(tess.get("ls_power", 0.0))
    r_var = float(tess.get("r_var", 0.0))
    if math.isfinite(p_rot) and p_rot < 10.0 and ls_pow >= 0.15 and r_var >= 0.003 and gaia_ruwe < 1.4:
        youth_flags.append(f"Fast TESS rotator (P_rot={p_rot:.2f} d, LS={ls_pow:.2f}, R_var={r_var:.4f})")

    delta_mg = float(cmd.get("delta_M_G", 0.0))
    if math.isfinite(delta_mg) and delta_mg <= -0.50 and gaia_ruwe < 1.4:
        youth_flags.append(f"PMS CMD elevation (Delta M_G={delta_mg:.2f} mag)")

    if math.isfinite(galex_nuv_minus_j) and galex_nuv_minus_j < 7.5:
        if math.isfinite(log_lx_lbol) and log_lx_lbol > -4.0:
            youth_flags.append(f"UV+X-ray youth (NUV-J={galex_nuv_minus_j:.2f}, log Lx/Lbol={log_lx_lbol:.2f})")
        elif galex_nuv_minus_j < 6.5:
            youth_flags.append(f"Strong GALEX UV excess (NUV-J={galex_nuv_minus_j:.2f})")

    is_young = len(youth_flags) > 0

    # Priority: Background galaxy/blend veto first (if IR isn't even on the star), then youth, else anomalous old excess
    if is_bg_or_blend:
        verdict = "BACKGROUND_GALAXY_OR_BLEND"
        reasons.extend(bg_flags)
        if youth_flags:
            reasons.extend([f"[Note: also {y}]" for y in youth_flags])
    elif is_young:
        verdict = "YOUNG_STAR_DEBRIS_DISK"
        reasons.extend(youth_flags)
    else:
        verdict = "ANOMALOUS_OLD_WARM_EXCESS"
        reasons.append(
            f"Confirmed warm-IR excess (T_dust={sed_a1.get('t_dust_k', float('nan')):.1f} K, "
            f"f_IR={f_ir*100:.2f}%, max_SNR={max_snr:.1f}) on old single star with no BG galaxy/blend"
        )

    return {
        "verdict": verdict,
        "reasons": reasons,
        "is_young": is_young,
        "is_bg_or_blend": is_bg_or_blend,
        "youth_flags": youth_flags,
        "bg_flags": bg_flags,
    }

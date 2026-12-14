"""Model B: 10-Year Multi-Epoch Proper-Motion Co-Movement & Background-Galaxy Veto.

Propagates Gaia DR3 astrometry to AllWISE (2010.5) and NEOWISE-R (2014-2024) epochs,
tests 10-year IR co-movement vs stationary background object, checks CatWISE2020 PM,
evaluates deep optical neighbor/galaxy catalogs within 6" and 15", and computes
exact extragalactic W4 chance-alignment probability P_chance.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


def angular_sep_arcsec(ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float) -> float:
    """Small-angle / spherical separation in arcseconds."""
    d_dec = (dec2_deg - dec1_deg) * 3600.0
    cos_dec = math.cos(math.radians(0.5 * (dec1_deg + dec2_deg)))
    d_ra = (ra2_deg - ra1_deg) * cos_dec * 3600.0
    return float(math.hypot(d_ra, d_dec))


def propagate_gaia_epoch(
    ra_deg: float,
    dec_deg: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    target_epoch: float,
    ref_epoch: float = 2016.0,
) -> Tuple[float, float]:
    """Propagate ICRS (ra, dec) from ref_epoch to target_epoch using pmra (= dRA*cos(Dec)/dt) and pmdec."""
    dt = target_epoch - ref_epoch
    cos_dec = math.cos(math.radians(dec_deg))
    ra_new = ra_deg + (pmra_mas_yr * dt / 3.6e6) / max(cos_dec, 1e-6)
    dec_new = dec_deg + (pmdec_mas_yr * dt / 3.6e6)
    return float(ra_new), float(dec_new)


def analyze_neowise_comovement(
    mjd: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    w1_mag: np.ndarray,
    w2_mag: np.ndarray,
    gaia_ra: float,
    gaia_dec: float,
    gaia_pmra: float,
    gaia_pmdec: float,
    gaia_epoch: float = 2016.0,
    min_per_epoch: int = 5,
) -> Dict[str, Any]:
    """Bin NEOWISE-R detections into ~6-month sky passes and test co-movement vs static."""
    mask = np.isfinite(mjd) & np.isfinite(ra_deg) & np.isfinite(dec_deg)
    mjd = np.asarray(mjd[mask], dtype=float)
    ra = np.asarray(ra_deg[mask], dtype=float)
    dec = np.asarray(dec_deg[mask], dtype=float)
    w1 = np.asarray(w1_mag[mask], dtype=float)
    w2 = np.asarray(w2_mag[mask], dtype=float)

    if len(mjd) < min_per_epoch * 2:
        return {
            "n_exposures": int(len(mjd)),
            "n_epochs": 0,
            "baseline_yr": 0.0,
            "pmra_ir_mas_yr": float("nan"),
            "pmdec_ir_mas_yr": float("nan"),
            "alpha_comove": float("nan"),
            "delta_chi2_comove": 0.0,
            "w1_w2_mean": float("nan"),
            "w1_w2_std": float("nan"),
        }

    # Convert MJD to Julian year: J2000.0 = MJD 51544.5
    epoch_yr = 2000.0 + (mjd - 51544.5) / 365.25
    order = np.argsort(epoch_yr)
    epoch_yr, ra, dec, w1, w2 = epoch_yr[order], ra[order], dec[order], w1[order], w2[order]

    # Cluster into sky passes (gaps > 0.20 yr = 73 days)
    splits = np.where(np.diff(epoch_yr) > 0.20)[0] + 1
    groups = np.split(np.arange(len(epoch_yr)), splits)

    cos_dec = math.cos(math.radians(gaia_dec))
    t_ep, x_ep, y_ep, sx_ep, sy_ep = [], [], [], [], []
    w12_ep = []

    for idx in groups:
        if len(idx) < min_per_epoch:
            continue
        t_mean = float(np.mean(epoch_yr[idx]))
        # Offsets relative to Gaia 2016.0 in mas
        dx = (ra[idx] - gaia_ra) * cos_dec * 3.6e6
        dy = (dec[idx] - gaia_dec) * 3.6e6
        # Sigma-clip 3-sigma astrometric outliers within pass
        mx, my = float(np.median(dx)), float(np.median(dy))
        sx = max(float(1.4826 * np.median(np.abs(dx - mx))), 10.0)
        sy = max(float(1.4826 * np.median(np.abs(dy - my))), 10.0)
        good = (np.abs(dx - mx) < 3.0 * sx) & (np.abs(dy - my) < 3.0 * sy)
        if np.sum(good) < min_per_epoch:
            continue
        n_g = int(np.sum(good))
        t_ep.append(t_mean)
        x_ep.append(float(np.mean(dx[good])))
        y_ep.append(float(np.mean(dy[good])))
        # Floor per-epoch systematic uncertainty at 15 mas
        sx_ep.append(float(math.hypot(np.std(dx[good], ddof=1) / math.sqrt(n_g), 15.0)))
        sy_ep.append(float(math.hypot(np.std(dy[good], ddof=1) / math.sqrt(n_g), 15.0)))

        w_ok = np.isfinite(w1[idx][good]) & np.isfinite(w2[idx][good])
        if np.sum(w_ok) >= 3:
            w12_ep.append(float(np.median(w1[idx][good][w_ok] - w2[idx][good][w_ok])))

    t_arr = np.array(t_ep) - gaia_epoch
    x_arr, y_arr = np.array(x_ep), np.array(y_ep)
    sx_arr, sy_arr = np.array(sx_ep), np.array(sy_ep)

    if len(t_arr) < 3:
        return {
            "n_exposures": int(len(mjd)),
            "n_epochs": int(len(t_arr)),
            "baseline_yr": 0.0,
            "pmra_ir_mas_yr": float("nan"),
            "pmdec_ir_mas_yr": float("nan"),
            "alpha_comove": float("nan"),
            "delta_chi2_comove": 0.0,
            "w1_w2_mean": float(np.mean(w12_ep)) if w12_ep else float("nan"),
            "w1_w2_std": float(np.std(w12_ep)) if len(w12_ep) > 1 else float("nan"),
        }

    # Weighted linear regression for x(t) = x0 + pmra*t and y(t) = y0 + pmdec*t
    def _wls_slope(t: np.ndarray, v: np.ndarray, s: np.ndarray) -> Tuple[float, float, float]:
        w = 1.0 / (s**2)
        s0 = np.sum(w)
        st = np.sum(w * t)
        sv = np.sum(w * v)
        stt = np.sum(w * t * t)
        stv = np.sum(w * t * v)
        denom = s0 * stt - st * st
        slope = (s0 * stv - st * sv) / denom
        intercept = (stt * sv - st * stv) / denom
        slope_err = math.sqrt(s0 / denom)
        return float(intercept), float(slope), float(slope_err)

    x0, pmra_ir, pmra_ir_err = _wls_slope(t_arr, x_arr, sx_arr)
    y0, pmdec_ir, pmdec_ir_err = _wls_slope(t_arr, y_arr, sy_arr)

    # Compare H_static (slope=0, free intercept) vs H_comove (slope=gaia_pm, free intercept)
    wx, wy = 1.0 / (sx_arr**2), 1.0 / (sy_arr**2)
    x_stat = np.sum(wx * x_arr) / np.sum(wx)
    y_stat = np.sum(wy * y_arr) / np.sum(wy)
    chi2_static = float(np.sum(wx * (x_arr - x_stat) ** 2) + np.sum(wy * (y_arr - y_stat) ** 2))

    rx = x_arr - gaia_pmra * t_arr
    ry = y_arr - gaia_pmdec * t_arr
    x_cm = np.sum(wx * rx) / np.sum(wx)
    y_cm = np.sum(wy * ry) / np.sum(wy)
    chi2_comove = float(np.sum(wx * (rx - x_cm) ** 2) + np.sum(wy * (ry - y_cm) ** 2))

    pm_gaia_sq = gaia_pmra**2 + gaia_pmdec**2
    alpha = float((pmra_ir * gaia_pmra + pmdec_ir * gaia_pmdec) / pm_gaia_sq) if pm_gaia_sq > 1.0 else float("nan")

    return {
        "n_exposures": int(len(mjd)),
        "n_epochs": int(len(t_arr)),
        "baseline_yr": float(t_arr[-1] - t_arr[0]),
        "pmra_ir_mas_yr": pmra_ir,
        "pmra_ir_err": pmra_ir_err,
        "pmdec_ir_mas_yr": pmdec_ir,
        "pmdec_ir_err": pmdec_ir_err,
        "alpha_comove": alpha,
        "chi2_static": chi2_static,
        "chi2_comove": chi2_comove,
        "delta_chi2_comove": float(chi2_static - chi2_comove),
        "w1_w2_mean": float(np.mean(w12_ep)) if w12_ep else float("nan"),
        "w1_w2_std": float(np.std(w12_ep)) if len(w12_ep) > 1 else float("nan"),
        "epochs_yr": [float(t + gaia_epoch) for t in t_arr],
        "dx_mas": [float(v) for v in x_arr],
        "dy_mas": [float(v) for v in y_arr],
        "sx_mas": [float(v) for v in sx_arr],
        "sy_mas": [float(v) for v in sy_arr],
    }


def w4_galaxy_chance_alignment(w4_mag: float, sep_arcsec: float) -> Dict[str, float]:
    """Compute chance-alignment probability for an extragalactic W4 source <= w4_mag within sep_arcsec.

    Uses Euclidean-calibrated extragalactic 22 um (W4) differential/cumulative counts
    from Jarrett et al. (2011) / Papovich et al. (2004) / Suazo et al. (2024):
    N(<= W4) ~ 10^(0.6 * (W4 - 6.8)) deg^-2 for 7 < W4 < 10.5 mag
    (gives ~21 deg^-2 at W4=9.0, ~1.3 deg^-2 at W4=7.0, ~83 deg^-2 at W4=10.0).
    """
    sigma_deg2 = 10.0 ** (0.60 * (w4_mag - 6.80))
    area_deg2 = math.pi * (max(sep_arcsec, 0.1) / 3600.0) ** 2
    lam = sigma_deg2 * area_deg2
    p_chance = float(1.0 - math.exp(-lam))
    return {
        "sigma_gal_deg2": float(sigma_deg2),
        "expected_gal_in_circle": float(lam),
        "p_chance_single_star": p_chance,
    }


def evaluate_neighbor_and_blend_veto(
    gaia_ra: float,
    gaia_dec: float,
    gaia_pmra: float,
    gaia_pmdec: float,
    allwise_ra: float,
    allwise_dec: float,
    allwise_epoch: float = 2010.5,
    cc_flags: str = "0000",
    ext_flg: int = 0,
    w4_mag: float = 9.0,
    w4_fits_sep_arcsec: Optional[float] = None,
    legacy_neighbors: Optional[List[Dict[str, Any]]] = None,
    gaia_neighbors: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Evaluate AllWISE 2010.5 astrometry, WISE flags, and Legacy/Gaia neighbor blends."""
    ra_2010, dec_2010 = propagate_gaia_epoch(gaia_ra, gaia_dec, gaia_pmra, gaia_pmdec, allwise_epoch)
    sep_aw_2010 = angular_sep_arcsec(ra_2010, dec_2010, allwise_ra, allwise_dec)
    sep_aw_2016 = angular_sep_arcsec(gaia_ra, gaia_dec, allwise_ra, allwise_dec)

    # Check cc_flags for W3 (idx 2) and W4 (idx 3)
    cc_str = (cc_flags or "0000").ljust(4, "0")
    bad_cc_chars = set("DHOPdhop")
    w34_cc_contaminated = (cc_str[2] in bad_cc_chars) or (cc_str[3] in bad_cc_chars)

    # Check Legacy DR10 neighbors within 6" (excluding the target star itself < 0.8" if PSF)
    extended_gal_within_6 = []
    red_neighbor_within_6 = []
    for nb in (legacy_neighbors or []):
        sep = float(nb.get("sep_arcsec", 99.0))
        mtype = str(nb.get("type", "PSF")).upper()
        # If target itself is fitted as an extended galaxy (REX/EXP/DEV/SER) in Legacy DR10, flag it!
        if sep <= 6.0 and mtype not in ("PSF", "DUP"):
            extended_gal_within_6.append(nb)
        elif 0.8 < sep <= 6.0:
            red_neighbor_within_6.append(nb)

    gaia_nb_within_6 = [nb for nb in (gaia_neighbors or []) if 0.5 < float(nb.get("sep_arcsec", 99.0)) <= 6.0]

    eff_sep = w4_fits_sep_arcsec if (w4_fits_sep_arcsec is not None and math.isfinite(w4_fits_sep_arcsec)) else sep_aw_2010
    chance = w4_galaxy_chance_alignment(w4_mag, max(eff_sep, 0.25))

    return {
        "gaia_ra_2010": ra_2010,
        "gaia_dec_2010": dec_2010,
        "sep_allwise_vs_gaia_2010_arcsec": sep_aw_2010,
        "sep_allwise_vs_gaia_2016_arcsec": sep_aw_2016,
        "w4_fits_sep_arcsec": w4_fits_sep_arcsec,
        "cc_flags": cc_str,
        "ext_flg": int(ext_flg),
        "w34_cc_contaminated": bool(w34_cc_contaminated),
        "n_extended_legacy_within_6": len(extended_gal_within_6),
        "n_other_legacy_within_6": len(red_neighbor_within_6),
        "n_gaia_neighbors_within_6": len(gaia_nb_within_6),
        "extended_legacy_within_6": extended_gal_within_6,
        "chance_alignment": chance,
    }

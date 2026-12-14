"""Unblinded forensic audit runner for WISEA J131338.96-193804.5 (TIC 203332157).

Reads raw multi-archive files from data/raw/, executes frozen Model A, Model B,
and Classifier, writes results/audit_results.json, and generates
fig1_tic203332157_audit.png.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from .astrometry_veto import (
    analyze_neowise_comovement,
    angular_sep_arcsec,
    evaluate_neighbor_and_blend_veto,
    propagate_gaia_epoch,
    w4_galaxy_chance_alignment,
)
from .classifier import classify_target
from .fits_utils import (
    calibrate_wise_tile_offsets,
    fit_2d_gaussian_centroid,
    measure_fits_centroid,
    read_fits_image_2d,
    read_tess_lc_fits,
)
from .sed_age import (
    BAND_PARAMS,
    C_LIGHT,
    JY_TO_CGS,
    analyze_tess_lightcurve,
    compute_cmd_elevation,
    compute_galactic_xyz_uvw,
    dust_fnu_jy,
    evaluate_ymg_membership,
    fit_sed_model_a1,
    fit_sed_model_a2_ks_anchored,
    mag_err_to_fnu_err_jy,
    mag_to_fnu_jy,
    stellar_fnu_jy,
)

RA_QUERY = (13.0 + 13.0 / 60.0 + 38.96 / 3600.0) * 15.0
DEC_QUERY = -(19.0 + 38.0 / 60.0 + 4.5 / 3600.0)


def _safe_csv(path: Path, dtype: Optional[Dict[str, Any]] = None) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size < 10:
        return pd.DataFrame()
    try:
        head = path.read_bytes()[:200].lstrip().lower()
        if head.startswith(b"<!doctype") or head.startswith(b"<html") or head.startswith(b"<?xml"):
            return pd.DataFrame()
        df = pd.read_csv(path, dtype=dtype)
        return df
    except Exception:
        return pd.DataFrame()


def _nearest_row(df: pd.DataFrame, ra_col: str, dec_col: str, ra0: float, dec0: float, max_sep: float = 5.0) -> Optional[pd.Series]:
    if df.empty or ra_col not in df.columns or dec_col not in df.columns:
        return None
    seps = [angular_sep_arcsec(ra0, dec0, float(r), float(d)) for r, d in zip(df[ra_col], df[dec_col])]
    idx = int(np.argmin(seps))
    if seps[idx] <= max_sep:
        row = df.iloc[idx].copy()
        row["_sep_arcsec"] = float(seps[idx])
        return row
    return None


def _valid_float(val: Any) -> Optional[float]:
    try:
        v = float(val)
        return v if math.isfinite(v) else None
    except Exception:
        return None


def run_real_audit(base_dir: Path = Path(".")) -> Dict[str, Any]:
    raw_dir = base_dir / "data" / "raw"
    res_dir = base_dir / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load Gaia DR3 (preserve exact 19-digit source_id as str)
    df_gaia = _safe_csv(raw_dir / "gaia_dr3_60arcsec.csv", dtype={"source_id": str})
    if df_gaia.empty:
        raise RuntimeError("Missing gaia_dr3_60arcsec.csv — run fetch_data.py first.")
    g_target = _nearest_row(df_gaia, "ra", "dec", RA_QUERY, DEC_QUERY, max_sep=5.0)
    if g_target is None:
        raise RuntimeError("No Gaia DR3 match within 5 arcsec of target.")

    gaia_ra = float(g_target["ra"])
    gaia_dec = float(g_target["dec"])
    plx = float(g_target["parallax"])
    plx_err = float(g_target["parallax_error"])
    dist_pc = 1000.0 / plx
    pmra = float(g_target["pmra"])
    pmra_err = float(g_target["pmra_error"])
    pmdec = float(g_target["pmdec"])
    pmdec_err = float(g_target["pmdec_error"])
    pm_tot = math.hypot(pmra, pmdec)
    ruwe = float(g_target["ruwe"]) if _valid_float(g_target.get("ruwe")) is not None else 1.0
    rv = _valid_float(g_target.get("radial_velocity"))
    rv_err = _valid_float(g_target.get("radial_velocity_error")) or 2.0

    gaia_neighbors: List[Dict[str, Any]] = []
    for _, r in df_gaia.iterrows():
        sep = angular_sep_arcsec(gaia_ra, gaia_dec, float(r["ra"]), float(r["dec"]))
        if sep > 0.2:
            gaia_neighbors.append({
                "source_id": str(r["source_id"]),
                "sep_arcsec": round(sep, 3),
                "g_mag": _valid_float(r.get("phot_g_mean_mag")),
                "bp_rp": _valid_float(r.get("bp_rp")),
                "parallax": _valid_float(r.get("parallax")),
            })

    # 2. Load AllWISE, 2MASS, CatWISE2020, Pan-STARRS, TICv8, GALEX, SkyMapper, X-ray, SIMBAD, Legacy DR10
    df_aw = _safe_csv(raw_dir / "allwise_30arcsec.csv", dtype={"cc_flags": str, "designation": str, "ph_qual": str})
    df_tm = _safe_csv(raw_dir / "twomass_30arcsec.csv", dtype={"designation": str, "ph_qual": str, "cc_flg": str})
    df_cw = _safe_csv(raw_dir / "catwise2020_30arcsec.csv", dtype={"source_name": str, "cc_flags": str, "ab_flags": str})
    df_ps = _safe_csv(raw_dir / "ps1_30arcsec.csv")
    df_tic = _safe_csv(raw_dir / "ticv8_30arcsec.csv", dtype={"TIC": str})
    df_galex = _safe_csv(raw_dir / "galex_30arcsec.csv")
    df_sm = _safe_csv(raw_dir / "skymapper_30arcsec.csv")
    df_rxs = _safe_csv(raw_dir / "rosat_2rxs_60arcsec.csv")
    df_erass = _safe_csv(raw_dir / "erass1_60arcsec.csv")
    df_simbad = _safe_csv(raw_dir / "simbad_60arcsec.csv")
    df_ls = _safe_csv(raw_dir / "legacy_dr10_30arcsec.csv")
    df_tile_ctrl = _safe_csv(raw_dir / "allwise_tile_controls.csv", dtype={"cc_flags": str, "designation": str, "coadd_id": str})

    aw = _nearest_row(df_aw, "ra", "dec", gaia_ra, gaia_dec, max_sep=5.0)
    tm = _nearest_row(df_tm, "ra", "dec", gaia_ra, gaia_dec, max_sep=5.0)
    cw = _nearest_row(df_cw, "ra", "dec", gaia_ra, gaia_dec, max_sep=5.0)
    ps = _nearest_row(df_ps, "RAJ2000", "DEJ2000", gaia_ra, gaia_dec, max_sep=5.0)
    tic = _nearest_row(df_tic, "RAJ2000", "DEJ2000", gaia_ra, gaia_dec, max_sep=5.0)
    galex = _nearest_row(df_galex, "RAJ2000", "DEJ2000", gaia_ra, gaia_dec, max_sep=6.0)
    sm = _nearest_row(df_sm, "RAICRS", "DEICRS", gaia_ra, gaia_dec, max_sep=5.0)
    simbad = _nearest_row(df_simbad, "ra", "dec", gaia_ra, gaia_dec, max_sep=10.0)

    # Assemble multi-band photometry dict
    phot: Dict[str, Tuple[float, float]] = {}
    for band, col in [("Gaia_G", "phot_g_mean_mag"), ("Gaia_BP", "phot_bp_mean_mag"), ("Gaia_RP", "phot_rp_mean_mag")]:
        v = _valid_float(g_target.get(col))
        if v is not None:
            phot[band] = (v, 0.02)

    if tm is not None:
        for band, col, ecol in [("2MASS_J", "j_m", "j_cmsig"), ("2MASS_H", "h_m", "h_cmsig"), ("2MASS_Ks", "k_m", "k_cmsig")]:
            v = _valid_float(tm.get(col))
            e = _valid_float(tm.get(ecol)) or 0.03
            if v is not None:
                phot[band] = (v, e)

    if ps is not None:
        for band, col, ecol in [
            ("PS1_g", "gmag", "e_gmag"), ("PS1_r", "rmag", "e_rmag"),
            ("PS1_i", "imag", "e_imag"), ("PS1_z", "zmag", "e_zmag"), ("PS1_y", "ymag", "e_ymag"),
        ]:
            v = _valid_float(ps.get(col))
            e = _valid_float(ps.get(ecol)) or 0.03
            # Guard against PS1 saturation for bright G~11-12 stars (PS1 saturates ~13.5-14 mag)
            if v is not None and v > 13.8:
                phot[band] = (v, e)

    if aw is not None:
        for band, col, ecol in [
            ("WISE_W1", "w1mpro", "w1sigmpro"), ("WISE_W2", "w2mpro", "w2sigmpro"),
            ("WISE_W3", "w3mpro", "w3sigmpro"), ("WISE_W4", "w4mpro", "w4sigmpro"),
        ]:
            v = _valid_float(aw.get(col))
            e = _valid_float(aw.get(ecol)) or 0.15
            if v is not None:
                phot[band] = (v, e)

    # 3. Model A: SED + Kinematics + CMD + TESS + UV/X-ray
    sed_a1 = fit_sed_model_a1(phot, dist_pc)
    sed_a2 = fit_sed_model_a2_ks_anchored(phot, dist_pc, sed_a1["l_star_lsun"])

    # Use Gaia RV if available, else SIMBAD RV, else 0 +/- 25 km/s
    rv_used = rv if rv is not None else (_valid_float(simbad.get("rvz_radvel")) if simbad is not None else None)
    rv_source = "Gaia_DR3" if rv is not None else ("SIMBAD" if rv_used is not None else "MISSING_PRIOR")
    if rv_used is None:
        rv_used, rv_err = 0.0, 25.0

    xyz_uvw = compute_galactic_xyz_uvw(
        gaia_ra, gaia_dec, plx, pmra, pmdec, rv_used,
        plx_err=plx_err, pmra_err=pmra_err, pmdec_err=pmdec_err, rv_err=rv_err,
    )
    ymg = evaluate_ymg_membership(xyz_uvw)

    cmd = compute_cmd_elevation(
        float(g_target["phot_g_mean_mag"]),
        float(g_target["bp_rp"]),
        dist_pc,
        av=sed_a1["av_mag"],
    )

    # TESS light curve analysis (analyze all downloaded TESS FITS files, keep best/longest)
    tess_files = sorted(raw_dir.glob("tess_*.fits"))
    tess_sectors: List[Dict[str, Any]] = []
    best_tess: Dict[str, Any] = {"n_points": 0, "p_rot_d": float("nan"), "ls_power": 0.0, "r_var": 0.0, "n_flares": 0}
    best_tess_curve: Tuple[np.ndarray, np.ndarray] = (np.array([]), np.array([]))
    for tf in tess_files:
        try:
            lc = read_tess_lc_fits(tf)
            if len(lc["time"]) >= 50:
                res_t = analyze_tess_lightcurve(lc["time"], lc["flux"])
                res_t["file"] = tf.name
                res_t["flux_col"] = str(lc["flux_col"][0])
                tess_sectors.append(res_t)
                if res_t["n_points"] > best_tess.get("n_points", 0):
                    best_tess = res_t
                    best_tess_curve = (lc["time"], lc["flux"])
        except Exception as exc:
            tess_sectors.append({"file": tf.name, "error": str(exc)})

    # GALEX UV & X-ray
    nuv_j = float("nan")
    if galex is not None and _valid_float(galex.get("NUVmag")) is not None and "2MASS_J" in phot:
        nuv_j = float(galex["NUVmag"]) - phot["2MASS_J"][0]

    log_lx_lbol = float("nan")
    xray_matches: List[Dict[str, Any]] = []
    for xname, df_x, rcol, dcol in [
        ("2RXS", df_rxs, "RAJ2000", "DEJ2000"),
        ("eRASS1", df_erass, "RA_ICRS", "DE_ICRS"),
    ]:
        xm = _nearest_row(df_x, rcol, dcol, gaia_ra, gaia_dec, max_sep=20.0)
        if xm is not None:
            xray_matches.append({"catalog": xname, "sep_arcsec": round(float(xm["_sep_arcsec"]), 2), "row": {k: str(v) for k, v in xm.items()}})

    # 4. Model B: 10-Year NEOWISE-R Co-Movement + AllWISE W1-W4 FITS Centroids + Legacy DR10 Veto
    df_neo = _safe_csv(raw_dir / "neowiser_10yr.csv")
    if not df_neo.empty:
        # Filter good NEOWISE frames
        good_neo = (df_neo.get("qual_frame", 10) >= 5) & (df_neo.get("qi_fact", 1.0) >= 0.5) & (df_neo.get("saa_sep", 10.0) >= 5.0)
        df_neo_g = df_neo[good_neo] if np.sum(good_neo) >= 20 else df_neo
        neowise = analyze_neowise_comovement(
            df_neo_g["mjd"].to_numpy(dtype=float),
            df_neo_g["ra"].to_numpy(dtype=float),
            df_neo_g["dec"].to_numpy(dtype=float),
            df_neo_g["w1mpro"].to_numpy(dtype=float),
            df_neo_g["w2mpro"].to_numpy(dtype=float),
            gaia_ra, gaia_dec, pmra, pmdec,
        )
    else:
        neowise = {"n_exposures": 0, "n_epochs": 0, "alpha_comove": float("nan"), "delta_chi2_comove": 0.0}

    # AllWISE mean epoch
    aw_mjd = _valid_float(aw.get("w4mjdmean")) if aw is not None else None
    aw_epoch = 2000.0 + (aw_mjd - 51544.5) / 365.25 if aw_mjd is not None else 2010.5
    ra_2010, dec_2010 = propagate_gaia_epoch(gaia_ra, gaia_dec, pmra, pmdec, aw_epoch)

    # Measure direct W1-W4 FITS centroids (both intensity-weighted and 2D-Gaussian) relative to Gaia 2010.3
    wise_fits_centroids: Dict[str, Any] = {}
    wise_gauss_centroids: Dict[str, Any] = {}
    for band in (1, 2, 3, 4):
        fpath = raw_dir / f"allwise_w{band}_cutout.fits"
        if fpath.exists() and fpath.stat().st_size > 2880:
            box_r = 4 if band <= 2 else (5 if band == 3 else 7)
            wise_fits_centroids[f"W{band}"] = measure_fits_centroid(fpath, ra_2010, dec_2010, box_radius_px=box_r)
            g_box = 6 if band <= 2 else (8 if band == 3 else 10)
            wise_gauss_centroids[f"W{band}"] = fit_2d_gaussian_centroid(fpath, ra_2010, dec_2010, box_radius_px=g_box)

    # Same-tile (1984m197_ac51) zero-excess control-star 2D-Gaussian calibration
    control_stars_cal: List[Dict[str, Any]] = []
    if not df_tile_ctrl.empty:
        for idx, crow in df_tile_ctrl.iterrows():
            c_ra, c_dec = float(crow["ra"]), float(crow["dec"])
            c_gauss: Dict[str, Any] = {}
            for band in (1, 3, 4):
                cfpath = raw_dir / f"allwise_ctrl{idx + 1}_w{band}_cutout.fits"
                if cfpath.exists() and cfpath.stat().st_size > 2880:
                    g_box = 6 if band == 1 else (8 if band == 3 else 10)
                    c_gauss[f"W{band}"] = fit_2d_gaussian_centroid(cfpath, c_ra, c_dec, box_radius_px=g_box)
            control_stars_cal.append({
                "designation": str(crow.get("designation", "")),
                "coadd_id": str(crow.get("coadd_id", "")),
                "ra": c_ra,
                "dec": c_dec,
                "w1mpro": _valid_float(crow.get("w1mpro")),
                "w4mpro": _valid_float(crow.get("w4mpro")),
                "w4snr": _valid_float(crow.get("w4snr")),
                "gauss": c_gauss,
            })
    wise_tile_calibration = calibrate_wise_tile_offsets(wise_gauss_centroids, control_stars_cal)
    if control_stars_cal:
        wise_tile_calibration["coadd_id"] = control_stars_cal[0].get("coadd_id", "1984m197_ac51")

    # Prefer 2D-Gaussian W4 separation vs Gaia 2010.3 for primary P_chance; also record explicit sensitivity table
    w4_gauss_sep = wise_gauss_centroids.get("W4", {}).get("sep_arcsec")
    w4_iw_sep = wise_fits_centroids.get("W4", {}).get("sep_arcsec")
    w4_fits_sep = w4_gauss_sep if (w4_gauss_sep is not None and math.isfinite(w4_gauss_sep)) else w4_iw_sep

    # Also record W4 2D-Gaussian separation against unpropagated Gaia 2016.0 for epoch-audit transparency
    w4_gauss_vs_gaia_2016 = None
    if wise_gauss_centroids.get("W4", {}).get("ok"):
        w4_gauss_vs_gaia_2016 = angular_sep_arcsec(
            gaia_ra, gaia_dec,
            wise_gauss_centroids["W4"]["ra_centroid_deg"],
            wise_gauss_centroids["W4"]["dec_centroid_deg"],
        )

    # Legacy DR10 neighbors within 15"
    legacy_catalog_status = "AVAILABLE" if (not df_ls.empty and "ra" in df_ls.columns) else "UNAVAILABLE_OPTICAL_CUTOUT_ONLY"
    legacy_neighbors: List[Dict[str, Any]] = []
    if legacy_catalog_status == "AVAILABLE":
        for _, r in df_ls.iterrows():
            sep = angular_sep_arcsec(gaia_ra, gaia_dec, float(r["ra"]), float(r["dec"]))
            if sep <= 15.0:
                legacy_neighbors.append({
                    "ls_id": str(r.get("ls_id", "")),
                    "type": str(r.get("type", "")),
                    "sep_arcsec": round(sep, 3),
                    "ra": float(r["ra"]),
                    "dec": float(r["dec"]),
                    "mag_g": _valid_float(r.get("mag_g")),
                    "mag_r": _valid_float(r.get("mag_r")),
                    "mag_z": _valid_float(r.get("mag_z")),
                    "mag_w1": _valid_float(r.get("mag_w1")),
                    "mag_w2": _valid_float(r.get("mag_w2")),
                    "mag_w3": _valid_float(r.get("mag_w3")),
                    "mag_w4": _valid_float(r.get("mag_w4")),
                    "shape_r": _valid_float(r.get("shape_r")),
                })
        legacy_neighbors.sort(key=lambda x: x["sep_arcsec"])

    aw_cc_str = str(aw.get("cc_flags", "0000")).strip() if aw is not None else "0000"
    if aw_cc_str.isdigit() and len(aw_cc_str) < 4:
        aw_cc_str = aw_cc_str.zfill(4)

    w4_mag_val = phot["WISE_W4"][0] if "WISE_W4" in phot else 9.0
    veto = evaluate_neighbor_and_blend_veto(
        gaia_ra=gaia_ra, gaia_dec=gaia_dec, gaia_pmra=pmra, gaia_pmdec=pmdec,
        allwise_ra=float(aw["ra"]) if aw is not None else gaia_ra,
        allwise_dec=float(aw["dec"]) if aw is not None else gaia_dec,
        allwise_epoch=aw_epoch,
        cc_flags=aw_cc_str,
        ext_flg=int(aw.get("ext_flg", 0)) if aw is not None and _valid_float(aw.get("ext_flg")) is not None else 0,
        w4_mag=w4_mag_val,
        w4_fits_sep_arcsec=w4_fits_sep,
        legacy_neighbors=legacy_neighbors,
        gaia_neighbors=gaia_neighbors,
    )
    veto["legacy_catalog_status"] = legacy_catalog_status
    veto["w4_gauss_vs_gaia_2016_arcsec"] = w4_gauss_vs_gaia_2016
    cal_w4_sep = wise_tile_calibration.get("W4_minus_W1", {}).get("calibrated_sep_arcsec")
    raw_w4_w1_sep = wise_tile_calibration.get("W4_minus_W1", {}).get("target_raw_sep_arcsec")
    veto["chance_alignment_by_radius"] = {
        "w4_gauss_vs_gaia_2010": {
            "radius_arcsec": w4_gauss_sep,
            **(w4_galaxy_chance_alignment(w4_mag_val, w4_gauss_sep) if w4_gauss_sep is not None else {}),
        },
        "w4_minus_w1_raw_gauss": {
            "radius_arcsec": raw_w4_w1_sep,
            **(w4_galaxy_chance_alignment(w4_mag_val, raw_w4_w1_sep) if raw_w4_w1_sep is not None else {}),
        },
        "w4_minus_w1_tile_calibrated": {
            "radius_arcsec": cal_w4_sep,
            **(w4_galaxy_chance_alignment(w4_mag_val, cal_w4_sep) if cal_w4_sep is not None else {}),
        },
        "w4_intensity_weighted_vs_gaia_2010": {
            "radius_arcsec": w4_iw_sep,
            **(w4_galaxy_chance_alignment(w4_mag_val, w4_iw_sep) if w4_iw_sep is not None else {}),
        },
    }

    classification = classify_target(
        sed_a1=sed_a1, sed_a2=sed_a2, ymg=ymg, cmd=cmd, tess=best_tess,
        neowise=neowise, veto=veto, gaia_ruwe=ruwe,
        galex_nuv_minus_j=nuv_j, log_lx_lbol=log_lx_lbol, gaia_pm_tot=pm_tot,
    )

    # Assemble full results payload
    results = {
        "target": {
            "name": "WISEA J131338.96-193804.5",
            "tic_id": str(tic["TIC"]) if tic is not None else "203332157",
            "gaia_source_id": str(g_target["source_id"]),
            "gaia_ra": gaia_ra,
            "gaia_dec": gaia_dec,
            "parallax_mas": plx,
            "parallax_error_mas": plx_err,
            "dist_pc": dist_pc,
            "pmra_mas_yr": pmra,
            "pmdec_mas_yr": pmdec,
            "pm_tot_mas_yr": pm_tot,
            "ruwe": ruwe,
            "astrometric_excess_noise": _valid_float(g_target.get("astrometric_excess_noise")),
            "astrometric_excess_noise_sig": _valid_float(g_target.get("astrometric_excess_noise_sig")),
            "ipd_frac_multi_peak": _valid_float(g_target.get("ipd_frac_multi_peak")),
            "non_single_star": _valid_float(g_target.get("non_single_star")),
            "phot_bp_rp_excess_factor": _valid_float(g_target.get("phot_bp_rp_excess_factor")),
            "radial_velocity_km_s": rv_used,
            "radial_velocity_err_km_s": rv_err,
            "radial_velocity_source": rv_source,
            "rv_nb_transits": int(float(g_target["rv_nb_transits"])) if _valid_float(g_target.get("rv_nb_transits")) is not None else None,
            "rv_chisq_pvalue": _valid_float(g_target.get("rv_chisq_pvalue")),
            "rv_amplitude_robust": _valid_float(g_target.get("rv_amplitude_robust")),
            "vbroad_km_s": _valid_float(g_target.get("vbroad")),
            "teff_gspphot": _valid_float(g_target.get("teff_gspphot")),
            "ag_gspphot": _valid_float(g_target.get("ag_gspphot")),
            "simbad_main_id": str(simbad["main_id"]) if simbad is not None else None,
            "simbad_otype": str(simbad["otype"]) if simbad is not None else None,
            "simbad_nbref": _valid_float(simbad.get("nbref")) if simbad is not None else None,
        },
        "allwise_raw": {
            "designation": str(aw["designation"]) if aw is not None else None,
            "w1mpro": _valid_float(aw.get("w1mpro")) if aw is not None else None,
            "w2mpro": _valid_float(aw.get("w2mpro")) if aw is not None else None,
            "w3mpro": _valid_float(aw.get("w3mpro")) if aw is not None else None,
            "w3snr": _valid_float(aw.get("w3snr")) if aw is not None else None,
            "w3rchi2": _valid_float(aw.get("w3rchi2")) if aw is not None else None,
            "w4mpro": _valid_float(aw.get("w4mpro")) if aw is not None else None,
            "w4snr": _valid_float(aw.get("w4snr")) if aw is not None else None,
            "w4rchi2": _valid_float(aw.get("w4rchi2")) if aw is not None else None,
            "cc_flags": aw_cc_str if aw is not None else None,
            "ext_flg": _valid_float(aw.get("ext_flg")) if aw is not None else None,
            "ph_qual": str(aw.get("ph_qual")) if aw is not None else None,
            "nb": _valid_float(aw.get("nb")) if aw is not None else None,
            "na": _valid_float(aw.get("na")) if aw is not None else None,
            "mean_epoch_yr": aw_epoch,
        },
        "catwise2020": {
            "pmra_mas_yr": _valid_float(cw.get("pmra")) * 1000.0 if cw is not None and _valid_float(cw.get("pmra")) is not None else None,
            "sigpmra_mas_yr": _valid_float(cw.get("sigpmra")) * 1000.0 if cw is not None and _valid_float(cw.get("sigpmra")) is not None else None,
            "pmdec_mas_yr": _valid_float(cw.get("pmdec")) * 1000.0 if cw is not None and _valid_float(cw.get("pmdec")) is not None else None,
            "sigpmdec_mas_yr": _valid_float(cw.get("sigpmdec")) * 1000.0 if cw is not None and _valid_float(cw.get("sigpmdec")) is not None else None,
        },
        "photometry": {k: {"mag": v[0], "err": v[1]} for k, v in phot.items()},
        "model_a": {
            "sed_a1": sed_a1,
            "sed_a2": sed_a2,
            "xyz_uvw": xyz_uvw,
            "ymg": ymg,
            "cmd": cmd,
            "tess_best": best_tess,
            "tess_all_sectors": tess_sectors,
            "galex_nuv_minus_j": nuv_j if math.isfinite(nuv_j) else None,
            "xray_matches": xray_matches,
        },
        "model_b": {
            "neowise_10yr": neowise,
            "wise_fits_centroids": wise_fits_centroids,
            "wise_fits_centroids_gaussian": wise_gauss_centroids,
            "wise_tile_calibration": wise_tile_calibration,
            "veto": veto,
            "legacy_catalog_status": legacy_catalog_status,
            "legacy_neighbors_15arcsec": legacy_neighbors,
            "gaia_neighbors_60arcsec": gaia_neighbors[:10],
        },
        "classification": classification,
    }

    (res_dir / "audit_results.json").write_text(json.dumps(results, indent=2, default=str))
    _make_summary_figure(results, phot, best_tess_curve, raw_dir, base_dir / "fig1_tic203332157_audit.png")
    return results


def _make_summary_figure(
    res: Dict[str, Any],
    phot: Dict[str, Tuple[float, float]],
    tess_curve: Tuple[np.ndarray, np.ndarray],
    raw_dir: Path,
    out_png: Path,
) -> None:
    """Create 4-panel forensic audit figure."""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), dpi=160)
    verdict = res["classification"]["verdict"]
    t_info = res["target"]
    sed = res["model_a"]["sed_a1"]
    neo = res["model_b"]["neowise_10yr"]
    veto = res["model_b"]["veto"]

    fig.suptitle(
        f"Forensic Audit: WISEA J131338.96-193804.5 (TIC {t_info['tic_id']}) — Verdict: {verdict}",
        fontsize=13, fontweight="bold", y=0.98,
    )

    # Panel A: Multi-Band SED
    ax = axes[0, 0]
    lam_grid = np.geomspace(0.4, 30.0, 300)
    nu_grid = C_LIGHT / (lam_grid * 1e-4)
    bp_sorted = sorted(BAND_PARAMS.values(), key=lambda x: x[0])
    bp_lams = np.array([x[0] for x in bp_sorted], dtype=float)
    bp_al = np.array([x[2] for x in bp_sorted], dtype=float)
    al_av_grid = np.interp(lam_grid, bp_lams, bp_al)
    f_star_g = stellar_fnu_jy(lam_grid, sed["teff_k"], sed["r_rsun"], t_info["dist_pc"], sed["av_mag"], al_av=al_av_grid)
    lfl_star = nu_grid * f_star_g * JY_TO_CGS
    ax.loglog(lam_grid, lfl_star, "k--", lw=1.4, label=f"Photosphere ({sed['teff_k']:.0f} K, $A_V$={sed['av_mag']:.2f})")

    if math.isfinite(sed["t_dust_k"]) and sed["f_ir"] > 0:
        f_dust_g = dust_fnu_jy(lam_grid, sed["t_dust_k"], sed["f_ir"], sed["l_star_lsun"], t_info["dist_pc"])
        lfl_dust = nu_grid * f_dust_g * JY_TO_CGS
        ax.loglog(lam_grid, lfl_dust, "r:", lw=1.6, label=f"Excess BB ({sed['t_dust_k']:.0f} K, {sed['f_ir']*100:.2f}% L*)")
        ax.loglog(lam_grid, lfl_star + lfl_dust, "b-", lw=1.5, alpha=0.85, label="Total Model")

    for b, (m, e) in phot.items():
        if b not in BAND_PARAMS:
            continue
        lam = BAND_PARAMS[b][0]
        nu = C_LIGHT / (lam * 1e-4)
        fnu = mag_to_fnu_jy(m, b)
        ferr = mag_err_to_fnu_err_jy(m, e, b)
        col = "crimson" if b in ("WISE_W3", "WISE_W4") else "navy"
        ax.errorbar(lam, nu * fnu * JY_TO_CGS, yerr=nu * ferr * JY_TO_CGS, fmt="o", color=col, ms=6, capsize=2)
    ax.set_xlabel("Wavelength (μm)")
    ax.set_ylabel(r"$\lambda F_\lambda$ (erg s$^{-1}$ cm$^{-2}$)")
    ax.set_title("A. Multi-Band SED & Warm-IR Excess")
    ax.set_xlim(0.35, 32.0)
    ax.set_ylim(1e-15, 5e-10)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8.5, loc="lower left")

    # Panel B: 10-Year NEOWISE-R Astrometric Co-Movement
    ax = axes[0, 1]
    if neo.get("n_epochs", 0) >= 3:
        ep = np.array(neo["epochs_yr"])
        dx = np.array(neo["dx_mas"])
        dy = np.array(neo["dy_mas"])
        sx = np.array(neo["sx_mas"])
        sy = np.array(neo["sy_mas"])
        ax.errorbar(ep, dx, yerr=sx, fmt="o", color="tab:blue", ms=5, label=r"NEOWISE $\Delta\alpha\cos\delta$")
        ax.errorbar(ep, dy, yerr=sy, fmt="s", color="tab:orange", ms=5, label=r"NEOWISE $\Delta\delta$")
        t_line = np.linspace(ep.min() - 0.3, ep.max() + 0.3, 50)
        # Shift Gaia line to match epoch mean intercept
        x_off = float(np.mean(dx - t_info["pmra_mas_yr"] * (ep - 2016.0)))
        y_off = float(np.mean(dy - t_info["pmdec_mas_yr"] * (ep - 2016.0)))
        ax.plot(t_line, x_off + t_info["pmra_mas_yr"] * (t_line - 2016.0), "b--", lw=1.4, label=f"Gaia PM RA ({t_info['pmra_mas_yr']:.1f} mas/yr)")
        ax.plot(t_line, y_off + t_info["pmdec_mas_yr"] * (t_line - 2016.0), color="darkorange", ls="--", lw=1.4, label=f"Gaia PM Dec ({t_info['pmdec_mas_yr']:.1f} mas/yr)")
        ax.set_title(f"B. 10-Yr NEOWISE-R Co-Movement (α={neo['alpha_comove']:.2f}, Δχ²={neo['delta_chi2_comove']:.1f})")
    else:
        ax.text(0.5, 0.5, "Insufficient NEOWISE-R epochs", ha="center", va="center", transform=ax.transAxes)
        ax.set_title("B. 10-Yr NEOWISE-R Co-Movement")
    ax.set_xlabel("Epoch (Julian Year)")
    ax.set_ylabel("Offset from Gaia 2016.0 (mas)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8, loc="best")

    # Panel C: Legacy DR10 Optical Cutout + Astrometric/Neighbor Overlay
    ax = axes[1, 0]
    jpg_path = raw_dir / "legacy_dr10_cutout.jpg"
    if jpg_path.exists() and jpg_path.stat().st_size > 1000:
        img = np.asarray(Image.open(jpg_path))
        h, w = img.shape[:2]
        # 0.262"/px, centered on RA_QUERY, DEC_QUERY
        half_arc = 0.5 * w * 0.262
        ax.imshow(img, extent=[half_arc, -half_arc, -half_arc, half_arc])
        # Circle 6" WISE W3/W4 PSF radius
        th = np.linspace(0, 2 * math.pi, 100)
        ax.plot(6.0 * np.cos(th), 6.0 * np.sin(th), "y--", lw=1.2, label='6" WISE PSF radius')
        # Plot Legacy neighbors
        for nb in res["model_b"]["legacy_neighbors_15arcsec"]:
            dra = (nb["ra"] - RA_QUERY) * math.cos(math.radians(DEC_QUERY)) * 3600.0
            ddec = (nb["dec"] - DEC_QUERY) * 3600.0
            if nb["sep_arcsec"] <= 14.0:
                is_ext = nb["type"].upper() not in ("PSF", "DUP")
                ax.scatter([dra], [ddec], s=55, facecolors="none", edgecolors="lime" if is_ext else "cyan", lw=1.5)
        ax.set_xlim(half_arc, -half_arc)
        ax.set_ylim(-half_arc, half_arc)
        ax.legend(fontsize=8, loc="upper right")
    else:
        ax.text(0.5, 0.5, "Legacy DR10 cutout unavailable", ha="center", va="center", transform=ax.transAxes)
    ax.set_xlabel("ΔRA (arcsec, East left)")
    ax.set_ylabel("ΔDec (arcsec, North up)")
    ls_status = veto.get("legacy_catalog_status", "AVAILABLE")
    if ls_status == "AVAILABLE":
        ax.set_title(f"C. Legacy DR10 Optical + Neighbor Veto (N_ext<6\"={veto['n_extended_legacy_within_6']})")
    else:
        ax.set_title("C. Legacy DR10 Optical Cutout (Tractor catalog unavailable)")

    # Panel D: TESS Light Curve / Youth Diagnostic
    ax = axes[1, 1]
    t_lc, f_lc = tess_curve
    tess = res["model_a"]["tess_best"]
    ymg = res["model_a"]["ymg"]
    cmd = res["model_a"]["cmd"]
    if len(t_lc) >= 50:
        t0 = t_lc - t_lc[0]
        fn = f_lc / np.median(f_lc)
        ax.plot(t0, fn, ".", ms=2.2, color="teal", alpha=0.6)
        ax.set_xlabel("TESS Time (days from sector start)")
        ax.set_ylabel("Normalized Flux")
        ax.set_title(
            f"D. TESS LC (P_rot={tess['p_rot_d']:.2f}d, LS={tess['ls_power']:.2f}, R_var={tess['r_var']*100:.2f}%)\n"
            f"P_YMG={ymg['p_ymg_total']:.3f} ({ymg['best_ymg']}), ΔM_G={cmd['delta_M_G']:+.2f} mag, RUWE={t_info['ruwe']:.2f}",
            fontsize=9.5,
        )
    else:
        ax.text(
            0.5, 0.5,
            f"No TESS light curve downloaded\nP_YMG={ymg['p_ymg_total']:.3f} ({ymg['best_ymg']})\n"
            f"ΔM_G={cmd['delta_M_G']:+.2f} mag, RUWE={t_info['ruwe']:.2f}",
            ha="center", va="center", transform=ax.transAxes, fontsize=10,
        )
        ax.set_title("D. Stellar Age & Activity Summary")
    ax.grid(True, alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    out = run_real_audit()
    print(json.dumps(out["classification"], indent=2))

"""Permanent pytest regression suite for the TIC 203332157 forensic audit pipeline."""

from __future__ import annotations

import math
import numpy as np
import pytest

from src.astrometry_veto import (
    analyze_neowise_comovement,
    angular_sep_arcsec,
    evaluate_neighbor_and_blend_veto,
    propagate_gaia_epoch,
    w4_galaxy_chance_alignment,
)
from src.classifier import classify_target
from src.sed_age import (
    BAND_PARAMS,
    analyze_tess_lightcurve,
    compute_cmd_elevation,
    compute_galactic_xyz_uvw,
    dust_fnu_jy,
    evaluate_ymg_membership,
    fit_sed_model_a1,
    fit_sed_model_a2_ks_anchored,
    stellar_fnu_jy,
)
from src.synthetic_swarm import run_synthetic_swarm


def test_sed_recovers_injected_228k_1p4pct_excess() -> None:
    """Model A1 and A2 must recover a planted 228 K, 1.4% L_* warm-IR excess on a 105 pc K6V star."""
    dist_pc = 105.0
    teff, r_rsun = 4250.0, 0.68
    l_star = (r_rsun**2) * (teff / 5772.0) ** 4
    t_dust_true, f_ir_true = 228.0, 0.014

    bands = ["Gaia_BP", "Gaia_G", "Gaia_RP", "2MASS_J", "2MASS_H", "2MASS_Ks", "WISE_W1", "WISE_W2", "WISE_W3", "WISE_W4"]
    lam = np.array([BAND_PARAMS[b][0] for b in bands])
    f_tot = stellar_fnu_jy(lam, teff, r_rsun, dist_pc) + dust_fnu_jy(lam, t_dust_true, f_ir_true, l_star, dist_pc)

    phot = {}
    for i, b in enumerate(bands):
        _, zp, _ = BAND_PARAMS[b]
        mag = -2.5 * math.log10(float(f_tot[i]) / zp)
        phot[b] = (mag, 0.03)

    a1 = fit_sed_model_a1(phot, dist_pc)
    a2 = fit_sed_model_a2_ks_anchored(phot, dist_pc, a1["l_star_lsun"])

    assert abs(a1["teff_k"] - teff) < 120.0
    assert abs(a1["t_dust_k"] - t_dust_true) < 15.0
    assert abs(a1["f_ir"] - f_ir_true) / f_ir_true < 0.15
    assert a1["snr_ex"]["WISE_W4"] > 10.0
    assert abs(a2["t_dust_k"] - t_dust_true) < 35.0
    assert abs(a2["f_ir"] - f_ir_true) / f_ir_true < 0.25


def test_galactic_uvw_and_ymg_membership_ucl_vs_field() -> None:
    """UCL Sco-Cen core kinematics must yield P_YMG > 0.8; high-velocity field star must yield P_YMG < 0.05."""
    # Exact UCL core
    ucl = {"X_pc": 115.0, "Y_pc": -65.0, "Z_pc": 30.0, "U_km_s": -5.5, "V_km_s": -19.5, "W_km_s": -4.8, "U_err": 1.0, "V_err": 1.0, "W_err": 1.0}
    res_ucl = evaluate_ymg_membership(ucl)
    assert res_ucl["best_ymg"] == "UCL"
    assert res_ucl["p_ymg_total"] > 0.80

    # Old halo/thick-disk star
    old = {"X_pc": 45.0, "Y_pc": -55.0, "Z_pc": 60.0, "U_km_s": 42.0, "V_km_s": -58.0, "W_km_s": -29.0, "U_err": 1.0, "V_err": 1.0, "W_err": 1.0}
    res_old = evaluate_ymg_membership(old)
    assert res_old["p_ymg_total"] < 0.05

    # Check Johnson & Soderblom UVW finite & reasonable
    uvw = compute_galactic_xyz_uvw(198.412, -19.635, 9.5, -35.0, -25.0, 5.0)
    assert math.isfinite(uvw["U_km_s"]) and math.isfinite(uvw["V_km_s"]) and math.isfinite(uvw["W_km_s"])


def test_neowise_comovement_recovers_moving_vs_stationary() -> None:
    """NEOWISE-R astrometry must distinguish a co-moving star from a stationary background object."""
    rng = np.random.default_rng(123)
    gaia_ra, gaia_dec = 198.412, -19.635
    pmra, pmdec = -60.0, -35.0  # mas/yr
    cos_dec = math.cos(math.radians(gaia_dec))

    epochs = np.linspace(2014.1, 2024.1, 20)
    mjds, ras_m, decs_m, ras_s, decs_s = [], [], [], [], []
    for ep in epochs:
        mjd_base = 51544.5 + (ep - 2000.0) * 365.25
        ra_true, dec_true = propagate_gaia_epoch(gaia_ra, gaia_dec, pmra, pmdec, ep)
        for k in range(12):
            mjds.append(mjd_base + k * 0.06)
            ras_m.append(ra_true + (rng.normal(0.0, 80.0) / 3.6e6) / cos_dec)
            decs_m.append(dec_true + rng.normal(0.0, 80.0) / 3.6e6)
            ras_s.append(gaia_ra + (rng.normal(0.0, 80.0) / 3.6e6) / cos_dec)
            decs_s.append(gaia_dec + rng.normal(0.0, 80.0) / 3.6e6)

    mjds_a = np.array(mjds)
    w1 = np.full_like(mjds_a, 9.5)
    w2 = np.full_like(mjds_a, 9.5)

    res_mov = analyze_neowise_comovement(mjds_a, np.array(ras_m), np.array(decs_m), w1, w2, gaia_ra, gaia_dec, pmra, pmdec)
    res_stat = analyze_neowise_comovement(mjds_a, np.array(ras_s), np.array(decs_s), w1, w2, gaia_ra, gaia_dec, pmra, pmdec)

    assert res_mov["n_epochs"] == 20
    assert 0.85 < res_mov["alpha_comove"] < 1.15
    assert res_mov["delta_chi2_comove"] > 50.0
    assert abs(res_stat["alpha_comove"]) < 0.15
    assert res_stat["delta_chi2_comove"] < -50.0


def test_tess_lomb_scargle_recovers_rotation_period() -> None:
    """Lomb-Scargle periodogram must recover a 3.4-day rotation signal + count injected flares."""
    rng = np.random.default_rng(7)
    t = np.linspace(0.0, 27.0, 1000)
    f = 1.0 + 0.015 * np.sin(2.0 * math.pi * t / 3.4) + rng.normal(0.0, 0.001, len(t))
    f[200:203] += 0.05  # inject 1 flare
    res = analyze_tess_lightcurve(t, f)
    assert abs(res["p_rot_d"] - 3.4) < 0.08
    assert res["ls_power"] > 0.5
    assert res["n_flares"] >= 1


def test_w4_chance_alignment_and_epoch_propagation() -> None:
    """Epoch propagation and W4 chance-alignment probability behave monotonically and accurately."""
    ra2, dec2 = propagate_gaia_epoch(198.0, -20.0, -100.0, 0.0, 2010.5, ref_epoch=2016.0)
    sep = angular_sep_arcsec(198.0, -20.0, ra2, dec2)
    assert abs(sep - 0.55) < 0.01  # 5.5 yr * 100 mas/yr = 0.55"

    p_tight = w4_galaxy_chance_alignment(8.5, 0.22)["p_chance_single_star"]
    p_wide = w4_galaxy_chance_alignment(8.5, 2.20)["p_chance_single_star"]
    assert 0.0 < p_tight < p_wide < 1.0
    assert abs((p_wide / p_tight) - 100.0) < 2.0


def test_synthetic_swarm_mini_calibration() -> None:
    """Mini synthetic control swarm (400 targets) passes all frozen TPR/FPR gates."""
    res = run_synthetic_swarm(n_per_class=100, seed=20261214)
    assert res["gates_passed"] is True
    assert res["metrics"]["tpr_anomalous_old_excess"] >= 0.90
    assert res["metrics"]["fpr_bg_galaxy_as_anomalous"] <= 0.05
    assert res["metrics"]["fpr_young_star_as_anomalous"] <= 0.05
    assert res["metrics"]["fpr_normal_k6v_as_anomalous"] <= 0.01


def test_gzip_compressed_fits_reader(tmp_path) -> None:
    """Regression test: read_fits_image_2d must transparently decompress gzip-encoded IRSA FITS."""
    import gzip
    from src.fits_utils import read_fits_image_2d

    # Build minimal valid 4x4 float32 FITS file
    cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    2",
        "NAXIS1  =                    4",
        "NAXIS2  =                    4",
        "END",
    ]
    hdr_str = "".join(c.ljust(80) for c in cards).ljust(2880)
    arr = np.arange(16, dtype=">f4").reshape((4, 4))
    raw_fits = hdr_str.encode("ascii") + arr.tobytes().ljust(2880, b"\x00")
    gz_path = tmp_path / "test_wise.fits"
    gz_path.write_bytes(gzip.compress(raw_fits))

    img, hdr = read_fits_image_2d(gz_path)
    assert img.shape == (4, 4)
    assert hdr["BITPIX"] == -32
    assert float(img[3, 3]) == 15.0


def test_chunked_binned_lomb_scargle_high_cadence_no_warnings() -> None:
    """Regression test (MAJOR-1): high-cadence (>20k pts) TESS LC bins cleanly, chunks frequencies, and emits zero warnings."""
    import warnings

    rng = np.random.default_rng(99)
    n_pts = 30000  # 20s-like cadence over ~7 days
    t = np.linspace(0.0, 14.0, n_pts)
    f = 1.0 + 0.012 * np.sin(2.0 * math.pi * t / 2.8) + rng.normal(0.0, 0.002, n_pts)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = analyze_tess_lightcurve(t, f, n_freqs=1000, freq_chunk_size=100)

    dep_warnings = [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert len(dep_warnings) == 0, f"Unexpected deprecation warnings: {dep_warnings}"
    assert res["n_points"] == n_pts
    assert abs(res["p_rot_d"] - 2.8) < 0.08
    assert res["ls_power"] > 0.5


def test_2d_gaussian_centroid_and_tile_calibration(tmp_path) -> None:
    """Regression test (MAJOR-2): 2D-Gaussian FITS centroiding + same-tile control calibration cancels tile systematics."""
    from src.fits_utils import calibrate_wise_tile_offsets, fit_2d_gaussian_centroid

    def _write_gauss_fits(path, cx: float, cy: float, sig: float = 2.5, ra0: float = 198.4, dec0: float = -19.6) -> None:
        ny, nx = 25, 25
        px_deg = 1.375 / 3600.0
        yy, xx = np.mgrid[0:ny, 0:nx]
        img = 10.0 + 500.0 * np.exp(-0.5 * (((xx - cx) / sig) ** 2 + ((yy - cy) / sig) ** 2))
        cards = [
            "SIMPLE  =                    T",
            "BITPIX  =                  -32",
            "NAXIS   =                    2",
            f"NAXIS1  =                   {nx}",
            f"NAXIS2  =                   {ny}",
            "CRPIX1  =                 13.0",
            "CRPIX2  =                 13.0",
            f"CRVAL1  =          {ra0:.6f}",
            f"CRVAL2  =          {dec0:.6f}",
            f"CD1_1   =        {-px_deg:.10e}",
            "CD1_2   =                  0.0",
            "CD2_1   =                  0.0",
            f"CD2_2   =         {px_deg:.10e}",
            "END",
        ]
        hdr_str = "".join(c.ljust(80) for c in cards).ljust(2880)
        data_bytes = img.astype(">f4").tobytes()
        pad = ((len(data_bytes) + 2879) // 2880) * 2880
        path.write_bytes(hdr_str.encode("ascii") + data_bytes.ljust(pad, b"\x00"))

    # Plant a common SE tile shift of +0.25 px in -x (+RA) and -0.25 px in y (-Dec) on W3/W4 (~0.344" each)
    shift_x, shift_y = -0.25, -0.25
    t_w1 = tmp_path / "t_w1.fits"
    t_w3 = tmp_path / "t_w3.fits"
    t_w4 = tmp_path / "t_w4.fits"
    _write_gauss_fits(t_w1, 12.0, 12.0, sig=2.0)
    _write_gauss_fits(t_w3, 12.0 + shift_x, 12.0 + shift_y, sig=3.0)
    _write_gauss_fits(t_w4, 12.0 + shift_x, 12.0 + shift_y, sig=4.0)

    target_gauss = {
        "W1": fit_2d_gaussian_centroid(t_w1, 198.4, -19.6, box_radius_px=6),
        "W3": fit_2d_gaussian_centroid(t_w3, 198.4, -19.6, box_radius_px=8),
        "W4": fit_2d_gaussian_centroid(t_w4, 198.4, -19.6, box_radius_px=9),
    }
    assert target_gauss["W1"]["sep_arcsec"] < 0.02
    assert abs(target_gauss["W4"]["fwhm_x_arcsec"] - 2.35482 * 4.0 * 1.375) < 0.1

    # Control star with identical tile shift
    controls = [{"designation": "CTRL1", "ra": 198.4, "dec": -19.6, "gauss": target_gauss}]
    cal = calibrate_wise_tile_offsets(target_gauss, controls)
    assert cal["W3_minus_W1"]["target_raw_sep_arcsec"] > 0.45
    assert cal["W3_minus_W1"]["calibrated_sep_arcsec"] < 0.02
    assert cal["W4_minus_W1"]["calibrated_sep_arcsec"] < 0.02


def test_safe_csv_preserves_string_ids_and_rejects_xml(tmp_path) -> None:
    """Regression test (MINOR-1 & MINOR-2): preserve 19-digit Gaia source_id & '0000' cc_flags; reject XML error files."""
    from src.run_audit import _safe_csv

    gaia_csv = tmp_path / "gaia.csv"
    gaia_csv.write_text("source_id,ra,dec\n3507313007364356608,198.4125,-19.6346\n")
    df_g = _safe_csv(gaia_csv, dtype={"source_id": str})
    assert df_g.iloc[0]["source_id"] == "3507313007364356608"

    aw_csv = tmp_path / "allwise.csv"
    aw_csv.write_text("designation,cc_flags\nJ131338.96-193804.5,0000\n")
    df_a = _safe_csv(aw_csv, dtype={"cc_flags": str})
    assert df_a.iloc[0]["cc_flags"] == "0000"

    xml_err = tmp_path / "legacy_err.csv"
    xml_err.write_text('<?xml version="1.0"?><VOTABLE><INFO name="QUERY_STATUS" value="ERROR"/></VOTABLE>')
    df_x = _safe_csv(xml_err)
    assert df_x.empty



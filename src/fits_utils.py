"""Minimal pure-Python FITS reader for 2D images (AllWISE W1-W4) and binary tables (TESS)."""

from __future__ import annotations

import gzip
import math
import struct
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import least_squares


def _parse_header_block(raw: bytes) -> Tuple[Dict[str, Any], int]:
    """Parse FITS header cards starting at offset 0 of raw bytes; return (header_dict, data_offset)."""
    hdr: Dict[str, Any] = {}
    offset = 0
    while offset < len(raw):
        block = raw[offset : offset + 2880]
        offset += 2880
        found_end = False
        for i in range(0, 2880, 80):
            card = block[i : i + 80].decode("ascii", errors="ignore")
            key = card[:8].strip()
            if key == "END":
                found_end = True
                break
            if len(card) >= 10 and card[8:10] == "= ":
                val_str = card[10:].split("/")[0].strip()
                if val_str.startswith("'") and val_str.endswith("'"):
                    hdr[key] = val_str[1:-1].strip()
                elif val_str in ("T", "F"):
                    hdr[key] = (val_str == "T")
                else:
                    try:
                        hdr[key] = int(val_str)
                    except ValueError:
                        try:
                            hdr[key] = float(val_str.replace("D", "E"))
                        except ValueError:
                            hdr[key] = val_str
        if found_end:
            break
    return hdr, offset


def read_fits_image_2d(path: Path) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Read primary HDU 2D FITS image (raw or gzip-compressed) and its header."""
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    hdr, data_off = _parse_header_block(raw)
    bitpix = int(hdr["BITPIX"])
    nx = int(hdr["NAXIS1"])
    ny = int(hdr["NAXIS2"])
    dtype_map = {-32: ">f4", -64: ">f8", 16: ">i2", 32: ">i4", 8: ">u1"}
    dt = np.dtype(dtype_map[bitpix])
    nbytes = nx * ny * dt.itemsize
    img = np.frombuffer(raw[data_off : data_off + nbytes], dtype=dt).reshape((ny, nx)).astype(float)
    bscale = float(hdr.get("BSCALE", 1.0))
    bzero = float(hdr.get("BZERO", 0.0))
    img = img * bscale + bzero
    return img, hdr


def pixel_to_world_tan(x0: float, y0: float, hdr: Dict[str, Any]) -> Tuple[float, float]:
    """Convert 0-based pixel (x0, y0) to (RA, Dec) in deg using TAN WCS from FITS header."""
    crpix1 = float(hdr["CRPIX1"])
    crpix2 = float(hdr["CRPIX2"])
    crval1 = float(hdr["CRVAL1"])
    crval2 = float(hdr["CRVAL2"])
    dx = (x0 + 1.0) - crpix1
    dy = (y0 + 1.0) - crpix2

    if "CD1_1" in hdr:
        cd11 = float(hdr.get("CD1_1", 0.0))
        cd12 = float(hdr.get("CD1_2", 0.0))
        cd21 = float(hdr.get("CD2_1", 0.0))
        cd22 = float(hdr.get("CD2_2", 0.0))
    else:
        cd11 = float(hdr.get("CDELT1", -1.0 / 3600.0))
        cd22 = float(hdr.get("CDELT2", 1.0 / 3600.0))
        cd12 = cd21 = 0.0

    xi_deg = cd11 * dx + cd12 * dy
    eta_deg = cd21 * dx + cd22 * dy
    xi = math.radians(xi_deg)
    eta = math.radians(eta_deg)
    ra0 = math.radians(crval1)
    dec0 = math.radians(crval2)
    denom = math.cos(dec0) - eta * math.sin(dec0)
    ra = ra0 + math.atan2(xi, denom)
    dec = math.atan2((math.sin(dec0) + eta * math.cos(dec0)) * math.cos(ra - ra0), denom)
    return float(math.degrees(ra) % 360.0), float(math.degrees(dec))


def world_to_pixel_tan(ra_deg: float, dec_deg: float, hdr: Dict[str, Any]) -> Tuple[float, float]:
    """Convert (RA, Dec) in deg to 0-based pixel (x0, y0) using TAN WCS."""
    crpix1 = float(hdr["CRPIX1"])
    crpix2 = float(hdr["CRPIX2"])
    crval1 = float(hdr["CRVAL1"])
    crval2 = float(hdr["CRVAL2"])
    if "CD1_1" in hdr:
        cd = np.array([
            [float(hdr.get("CD1_1", 0.0)), float(hdr.get("CD1_2", 0.0))],
            [float(hdr.get("CD2_1", 0.0)), float(hdr.get("CD2_2", 0.0))],
        ])
    else:
        cd = np.array([
            [float(hdr.get("CDELT1", -1.0 / 3600.0)), 0.0],
            [0.0, float(hdr.get("CDELT2", 1.0 / 3600.0))],
        ])

    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    ra0, dec0 = math.radians(crval1), math.radians(crval2)
    cos_c = math.sin(dec0) * math.sin(dec) + math.cos(dec0) * math.cos(dec) * math.cos(ra - ra0)
    xi = math.degrees(math.cos(dec) * math.sin(ra - ra0) / cos_c)
    eta = math.degrees((math.cos(dec0) * math.sin(dec) - math.sin(dec0) * math.cos(dec) * math.cos(ra - ra0)) / cos_c)
    dxy = np.linalg.solve(cd, np.array([xi, eta]))
    return float(dxy[0] + crpix1 - 1.0), float(dxy[1] + crpix2 - 1.0)


def measure_fits_centroid(
    path: Path,
    ref_ra_deg: float,
    ref_dec_deg: float,
    box_radius_px: int = 5,
) -> Dict[str, Any]:
    """Measure background-subtracted intensity-weighted centroid around (ref_ra, ref_dec) in a FITS cutout."""
    img, hdr = read_fits_image_2d(path)
    ny, nx = img.shape
    x_ref, y_ref = world_to_pixel_tan(ref_ra_deg, ref_dec_deg, hdr)
    ix, iy = int(round(x_ref)), int(round(y_ref))

    # Estimate local sky background from outer annulus
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x_ref, yy - y_ref)
    ann = (rr >= max(box_radius_px + 3, 8)) & (rr <= min(nx, ny) * 0.45) & np.isfinite(img)
    bg = float(np.median(img[ann])) if np.any(ann) else float(np.nanmedian(img))
    bg_std = float(1.4826 * np.median(np.abs(img[ann] - bg))) if np.any(ann) else float(np.nanstd(img))

    x1, x2 = max(0, ix - box_radius_px), min(nx, ix + box_radius_px + 1)
    y1, y2 = max(0, iy - box_radius_px), min(ny, iy + box_radius_px + 1)
    sub = np.maximum(img[y1:y2, x1:x2] - bg, 0.0)
    # Keep pixels > 2*bg_std for clean centroiding
    sub_mask = sub > 2.0 * max(bg_std, 1e-9)
    if np.sum(sub_mask) < 3:
        sub_mask = sub > 0.0
    w = np.where(sub_mask, sub, 0.0)
    tot = float(np.sum(w))
    if tot <= 0.0:
        return {"ok": False, "reason": "no_positive_flux"}

    sy, sx = np.mgrid[y1:y2, x1:x2]
    xc = float(np.sum(w * sx) / tot)
    yc = float(np.sum(w * sy) / tot)
    ra_c, dec_c = pixel_to_world_tan(xc, yc, hdr)

    # Peak pixel SNR
    peak_snr = float((np.nanmax(img[y1:y2, x1:x2]) - bg) / max(bg_std, 1e-9))
    d_dec = (dec_c - ref_dec_deg) * 3600.0
    d_ra = (ra_c - ref_ra_deg) * math.cos(math.radians(ref_dec_deg)) * 3600.0
    sep = float(math.hypot(d_ra, d_dec))

    return {
        "ok": True,
        "ra_centroid_deg": ra_c,
        "dec_centroid_deg": dec_c,
        "d_ra_arcsec": float(d_ra),
        "d_dec_arcsec": float(d_dec),
        "sep_arcsec": sep,
        "peak_snr": peak_snr,
        "x_ref_px": x_ref,
        "y_ref_px": y_ref,
        "x_cen_px": xc,
        "y_cen_px": yc,
    }


def _pixel_scales_arcsec(hdr: Dict[str, Any]) -> Tuple[float, float]:
    """Return (scale_x_arcsec, scale_y_arcsec) per pixel from FITS WCS header."""
    if "CD1_1" in hdr:
        cd11 = float(hdr.get("CD1_1", 0.0))
        cd12 = float(hdr.get("CD1_2", 0.0))
        cd21 = float(hdr.get("CD2_1", 0.0))
        cd22 = float(hdr.get("CD2_2", 0.0))
        sx = math.hypot(cd11, cd21) * 3600.0
        sy = math.hypot(cd12, cd22) * 3600.0
        return (sx if sx > 0 else 1.375), (sy if sy > 0 else 1.375)
    sx = abs(float(hdr.get("CDELT1", -1.375 / 3600.0))) * 3600.0
    sy = abs(float(hdr.get("CDELT2", 1.375 / 3600.0))) * 3600.0
    return sx, sy


def fit_2d_gaussian_centroid(
    path: Path,
    ref_ra_deg: float,
    ref_dec_deg: float,
    box_radius_px: int = 8,
) -> Dict[str, Any]:
    """Fit an elliptical 2D Gaussian + flat sky background around (ref_ra, ref_dec)."""
    img, hdr = read_fits_image_2d(path)
    ny, nx = img.shape
    x_ref, y_ref = world_to_pixel_tan(ref_ra_deg, ref_dec_deg, hdr)
    ix, iy = int(round(x_ref)), int(round(y_ref))

    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x_ref, yy - y_ref)
    ann = (rr >= max(box_radius_px + 2, 10)) & (rr <= min(nx, ny) * 0.45) & np.isfinite(img)
    bg0 = float(np.median(img[ann])) if np.any(ann) else float(np.nanmedian(img))
    bg_std = float(1.4826 * np.median(np.abs(img[ann] - bg0))) if np.any(ann) else float(np.nanstd(img))

    x1, x2 = max(0, ix - box_radius_px), min(nx, ix + box_radius_px + 1)
    y1, y2 = max(0, iy - box_radius_px), min(ny, iy + box_radius_px + 1)
    sub = img[y1:y2, x1:x2]
    sy_grid, sx_grid = np.mgrid[y1:y2, x1:x2]
    valid = np.isfinite(sub)
    if np.sum(valid) < 9:
        return {"ok": False, "reason": "insufficient_valid_pixels"}

    xv = sx_grid[valid].astype(float)
    yv = sy_grid[valid].astype(float)
    zv = sub[valid].astype(float)

    peak_val = float(np.max(zv))
    amp0 = max(peak_val - bg0, 1e-6)
    peak_idx = int(np.argmax(zv))
    x0_init, y0_init = float(xv[peak_idx]), float(yv[peak_idx])
    sig0 = max(1.5, min(4.5, box_radius_px * 0.4))

    def _resid(params: np.ndarray) -> np.ndarray:
        amp, xc, yc, sx, sy, bg = params
        model = bg + amp * np.exp(-0.5 * (((xv - xc) / sx) ** 2 + ((yv - yc) / sy) ** 2))
        return model - zv

    lb = [0.0, float(x1), float(y1), 0.5, 0.5, bg0 - 10.0 * max(bg_std, 1e-6) - abs(amp0)]
    ub = [amp0 * 5.0 + 1e-3, float(x2 - 1), float(y2 - 1), float(box_radius_px * 2), float(box_radius_px * 2), peak_val]
    x0_vec = np.clip([amp0, x0_init, y0_init, sig0, sig0, bg0], np.array(lb) + 1e-9, np.array(ub) - 1e-9)

    sol = least_squares(_resid, x0=x0_vec, bounds=(lb, ub), max_nfev=400)
    amp, xc, yc, sx, sy, bg = [float(v) for v in sol.x]

    ra_c, dec_c = pixel_to_world_tan(xc, yc, hdr)
    d_dec = (dec_c - ref_dec_deg) * 3600.0
    d_ra = (ra_c - ref_ra_deg) * math.cos(math.radians(ref_dec_deg)) * 3600.0
    sep = float(math.hypot(d_ra, d_dec))

    px_sx, px_sy = _pixel_scales_arcsec(hdr)
    fwhm_factor = 2.0 * math.sqrt(2.0 * math.log(2.0))
    peak_snr = float(amp / max(bg_std, 1e-9))

    return {
        "ok": True,
        "ra_centroid_deg": ra_c,
        "dec_centroid_deg": dec_c,
        "d_ra_arcsec": float(d_ra),
        "d_dec_arcsec": float(d_dec),
        "sep_arcsec": sep,
        "fwhm_x_arcsec": float(fwhm_factor * sx * px_sx),
        "fwhm_y_arcsec": float(fwhm_factor * sy * px_sy),
        "peak_snr": peak_snr,
        "x_ref_px": x_ref,
        "y_ref_px": y_ref,
        "x_cen_px": xc,
        "y_cen_px": yc,
    }


def calibrate_wise_tile_offsets(
    target_gauss: Dict[str, Dict[str, Any]],
    control_stars: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """Compute target W3-W1 and W4-W1 offsets calibrated against same-tile zero-excess controls."""
    def _band_diff(g_dict: Dict[str, Dict[str, Any]], band: str) -> Tuple[float, float, float] | None:
        g1 = g_dict.get("W1")
        gb = g_dict.get(band)
        if not g1 or not gb or not g1.get("ok") or not gb.get("ok"):
            return None
        cos_d = math.cos(math.radians(g1["dec_centroid_deg"]))
        dra = (gb["ra_centroid_deg"] - g1["ra_centroid_deg"]) * cos_d * 3600.0
        ddec = (gb["dec_centroid_deg"] - g1["dec_centroid_deg"]) * 3600.0
        return float(dra), float(ddec), float(math.hypot(dra, ddec))

    out: Dict[str, Any] = {"n_controls": len(control_stars), "controls": []}
    ctrl_diffs: Dict[str, List[Tuple[float, float]]] = {"W3": [], "W4": []}

    for ctrl in control_stars:
        c_entry: Dict[str, Any] = {
            "designation": ctrl.get("designation", ""),
            "ra": ctrl.get("ra"),
            "dec": ctrl.get("dec"),
            "w1mpro": ctrl.get("w1mpro"),
            "w4mpro": ctrl.get("w4mpro"),
            "w4snr": ctrl.get("w4snr"),
        }
        g_map = ctrl.get("gauss", {})
        for band in ("W3", "W4"):
            diff = _band_diff(g_map, band)
            if diff is not None:
                c_entry[f"{band}_minus_W1_dra_arcsec"] = diff[0]
                c_entry[f"{band}_minus_W1_ddec_arcsec"] = diff[1]
                c_entry[f"{band}_minus_W1_sep_arcsec"] = diff[2]
                ctrl_diffs[band].append((diff[0], diff[1]))
        out["controls"].append(c_entry)

    for band in ("W3", "W4"):
        t_diff = _band_diff(target_gauss, band)
        if t_diff is None:
            continue
        t_dra, t_ddec, t_sep = t_diff
        band_res: Dict[str, Any] = {
            "target_raw_dra_arcsec": t_dra,
            "target_raw_ddec_arcsec": t_ddec,
            "target_raw_sep_arcsec": t_sep,
        }
        if ctrl_diffs[band]:
            arr = np.array(ctrl_diffs[band], dtype=float)
            m_dra, m_ddec = float(np.mean(arr[:, 0])), float(np.mean(arr[:, 1]))
            s_dra = float(np.std(arr[:, 0], ddof=1)) if len(arr) > 1 else 0.0
            s_ddec = float(np.std(arr[:, 1], ddof=1)) if len(arr) > 1 else 0.0
            cal_dra = t_dra - m_dra
            cal_ddec = t_ddec - m_ddec
            band_res.update({
                "control_mean_dra_arcsec": m_dra,
                "control_mean_ddec_arcsec": m_ddec,
                "control_mean_sep_arcsec": float(math.hypot(m_dra, m_ddec)),
                "control_std_dra_arcsec": s_dra,
                "control_std_ddec_arcsec": s_ddec,
                "calibrated_dra_arcsec": float(cal_dra),
                "calibrated_ddec_arcsec": float(cal_ddec),
                "calibrated_sep_arcsec": float(math.hypot(cal_dra, cal_ddec)),
            })
        out[f"{band}_minus_W1"] = band_res
    return out


def read_tess_lc_fits(path: Path) -> Dict[str, np.ndarray]:
    """Read TIME, FLUX (PDCSAP_FLUX or KSPSAP_FLUX or SAP_FLUX), and QUALITY from a TESS FITS binary table."""
    raw = path.read_bytes()
    # Skip primary HDU
    hdr0, off = _parse_header_block(raw)
    if int(hdr0.get("NAXIS", 0)) > 0:
        n_el = 1
        for k in range(1, int(hdr0["NAXIS"]) + 1):
            n_el *= int(hdr0[f"NAXIS{k}"])
        data_bytes = n_el * (abs(int(hdr0["BITPIX"])) // 8)
        off += ((data_bytes + 2879) // 2880) * 2880

    # Parse HDU 1 (LIGHTCURVE binary table)
    hdr1, data_off = _parse_header_block(raw[off:])
    data_start = off + data_off
    row_bytes = int(hdr1["NAXIS1"])
    n_rows = int(hdr1["NAXIS2"])
    tfields = int(hdr1["TFIELDS"])

    # Map FITS TFORM codes to numpy dtypes
    tform_map = {"D": ">f8", "E": ">f4", "J": ">i4", "K": ">i8", "I": ">i2", "B": ">u1", "L": "S1"}
    col_specs: List[Tuple[str, np.dtype, int]] = []
    cur_off = 0
    for i in range(1, tfields + 1):
        name = str(hdr1.get(f"TTYPE{i}", f"COL{i}")).strip().upper()
        tform = str(hdr1[f"TFORM{i}"]).strip()
        # Split repeat count and type letter
        j = 0
        while j < len(tform) and tform[j].isdigit():
            j += 1
        rep = int(tform[:j]) if j > 0 else 1
        code = tform[j:j + 1]
        if code == "A":
            dt = np.dtype(f"S{rep}")
            size = rep
        elif code == "X":
            size = (rep + 7) // 8
            dt = np.dtype(f"V{size}")
        else:
            base = np.dtype(tform_map.get(code, "u1"))
            dt = base if rep == 1 else np.dtype((base, (rep,)))
            size = base.itemsize * rep
        col_specs.append((name, dt, cur_off))
        cur_off += size

    buf = raw[data_start : data_start + row_bytes * n_rows]

    def _extract(col_name: str) -> np.ndarray | None:
        for name, dt, co in col_specs:
            if name == col_name:
                arr = np.ndarray(shape=(n_rows,), dtype=dt, buffer=buf, offset=co, strides=(row_bytes,))
                return np.asarray(arr, dtype=float)
        return None

    time_arr = _extract("TIME")
    qual_arr = _extract("QUALITY")
    flux_arr = None
    flux_col = ""
    for cand in ("PDCSAP_FLUX", "KSPSAP_FLUX", "SAP_FLUX", "DET_FLUX", "FLUX"):
        flux_arr = _extract(cand)
        if flux_arr is not None and np.sum(np.isfinite(flux_arr)) > 50:
            flux_col = cand
            break

    if time_arr is None or flux_arr is None:
        return {"time": np.array([]), "flux": np.array([]), "flux_col": np.array([""])}

    good = np.isfinite(time_arr) & np.isfinite(flux_arr) & (flux_arr > 0)
    if qual_arr is not None:
        good &= (qual_arr == 0)

    return {
        "time": time_arr[good],
        "flux": flux_arr[good],
        "flux_col": np.array([flux_col]),
    }

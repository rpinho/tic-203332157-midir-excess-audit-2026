"""Multi-archive public data fetcher for WISEA J131338.96-193804.5 (TIC 203332157).

Uses fast, reliable public astronomical APIs:
  - NOIRLab DataLab TAP: Gaia DR3 (gaia_dr3.gaia_source), Legacy Survey DR10 (ls_dr10.tractor)
  - IRSA TAP & Gator: AllWISE, 2MASS PSC, CatWISE2020, 10-year NEOWISE-R single-exposure
  - MAST Catalogs & CAOM API: TIC v8.2, Pan-STARRS DR2, GALEX, TESS light curves
  - Legacy Survey Viewer & IRSA IBE: LS DR10 optical cutout + AllWISE W1-W4 FITS cutouts
  - Optional SIMBAD / VizieR X-ray (short timeout)
Logs exact SHA-256 checksums to data/metadata/manifest.json.
"""

from __future__ import annotations

import hashlib
import io
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd
import requests

TARGET_NAME = "WISEA J131338.96-193804.5"
TARGET_TIC = "203332157"
RA_DEG = (13.0 + 13.0 / 60.0 + 38.96 / 3600.0) * 15.0   # 198.41233333 deg
DEC_DEG = -(19.0 + 38.0 / 60.0 + 4.5 / 3600.0)          # -19.63458333 deg

TIMEOUT = 40
HEADERS = {"User-Agent": "OpenScienceForensicAudit/1.0 (TIC-203332157)"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _save_bytes(path: Path, data: bytes, url: str, query: str, manifest: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    manifest.append({
        "file": str(path),
        "bytes": len(data),
        "sha256": sha256_file(path),
        "url": url,
        "query": query,
        "fetched_utc": datetime.now(timezone.utc).isoformat(),
    })


def tap_query_csv(
    url: str,
    adql: str,
    out_path: Path,
    manifest: List[Dict[str, Any]],
    fmt: str = "csv",
    timeout: int = TIMEOUT,
) -> bool:
    """Execute synchronous TAP ADQL query and save raw CSV (rejecting HTML/XML errors)."""
    params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt, "QUERY": adql}
    try:
        r = requests.post(url, data=params, headers=HEADERS, timeout=timeout)
        r.raise_for_status()
        head = r.content[:200].lstrip().lower()
        if head.startswith(b"<!doctype") or head.startswith(b"<html") or head.startswith(b"<?xml"):
            print(f"[WARN] {out_path.name} from {url} returned HTML/XML instead of CSV", flush=True)
            return False
        _save_bytes(out_path, r.content, url, adql, manifest)
        n_lines = max(len(r.text.strip().splitlines()) - 1, 0)
        print(f"[OK] {out_path.name}: {len(r.content)} bytes, ~{n_lines} rows", flush=True)
        return True
    except Exception as exc:
        print(f"[WARN] {out_path.name} failed: {exc}", flush=True)
        return False


def fetch_neowise_gator(raw_dir: Path, manifest: List[Dict[str, Any]]) -> bool:
    """Fetch 10-year NEOWISE-R single-exposure table via IRSA Gator (fast spatial cone)."""
    gator_url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{RA_DEG:.6f} {DEC_DEG:.6f}",
        "radius": "5",
        "radunits": "arcsec",
        "outfmt": "1",  # IPAC table
        "selcols": "mjd,ra,dec,sigra,sigdec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,ph_qual",
    }
    try:
        r = requests.get(gator_url, params=params, headers=HEADERS, timeout=90)
        r.raise_for_status()
        tbl_path = raw_dir / "neowiser_10yr.tbl"
        _save_bytes(tbl_path, r.content, gator_url, json.dumps(params), manifest)
        # Convert IPAC table to CSV cleanly
        cols = []
        rows = []
        for line in r.text.splitlines():
            if line.startswith("\\") or not line.strip():
                continue
            if line.startswith("|"):
                if not cols:
                    cols = [c.strip() for c in line.strip("|").split("|")]
                continue
            parts = line.split()
            if cols and len(parts) >= len(cols):
                rows.append(parts[:len(cols)])
        df = pd.DataFrame(rows, columns=cols)
        csv_bytes = df.to_csv(index=False).encode("utf-8")
        _save_bytes(raw_dir / "neowiser_10yr.csv", csv_bytes, gator_url, "parsed IPAC->CSV", manifest)
        print(f"[OK] neowiser_10yr.csv (Gator): {len(df)} single-exposure rows", flush=True)
        return True
    except Exception as exc:
        print(f"[WARN] NEOWISE Gator failed: {exc}", flush=True)
        return False


def fetch_mast_catalogs_and_tess(raw_dir: Path, manifest: List[Dict[str, Any]]) -> None:
    """Query MAST for TIC v8.2, Pan-STARRS DR2, GALEX, and TESS light curves."""
    mast_url = "https://mast.stsci.edu/api/v0/invoke"

    # 1. TIC v8.2 via MAST Catalogs
    req_tic = {
        "service": "Mast.Catalogs.Tic.Cone",
        "format": "json",
        "params": {"ra": RA_DEG, "dec": DEC_DEG, "radius": 30.0 / 3600.0},
    }
    try:
        r = requests.post(mast_url, data={"request": json.dumps(req_tic)}, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        rows = r.json().get("data", [])
        df = pd.DataFrame(rows)
        if not df.empty:
            rename_map = {"ID": "TIC", "ra": "RAJ2000", "dec": "DEJ2000", "Teff": "Teff"}
            df = df.rename(columns={k: v for k, v in rename_map.items() if k in df.columns})
            _save_bytes(raw_dir / "ticv8_30arcsec.csv", df.to_csv(index=False).encode("utf-8"), mast_url, "MAST TIC Cone", manifest)
            print(f"[OK] ticv8_30arcsec.csv (MAST): {len(df)} rows", flush=True)
    except Exception as exc:
        print(f"[WARN] MAST TIC failed: {exc}", flush=True)

    # 2. Pan-STARRS DR2 mean object catalog via MAST REST API
    ps_url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={RA_DEG:.6f}&dec={DEC_DEG:.6f}&radius={30.0/3600.0:.6f}"
    try:
        r = requests.get(ps_url, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        df = pd.read_csv(io.StringIO(r.text))
        if not df.empty:
            df = df.rename(columns={
                "raMean": "RAJ2000", "decMean": "DEJ2000",
                "gMeanPSFMag": "gmag", "gMeanPSFMagErr": "e_gmag",
                "rMeanPSFMag": "rmag", "rMeanPSFMagErr": "e_rmag",
                "iMeanPSFMag": "imag", "iMeanPSFMagErr": "e_imag",
                "zMeanPSFMag": "zmag", "zMeanPSFMagErr": "e_zmag",
                "yMeanPSFMag": "ymag", "yMeanPSFMagErr": "e_ymag",
            })
            _save_bytes(raw_dir / "ps1_30arcsec.csv", df.to_csv(index=False).encode("utf-8"), ps_url, "MAST PS1 DR2 Cone", manifest)
            print(f"[OK] ps1_30arcsec.csv (MAST PS1 DR2): {len(df)} rows", flush=True)
    except Exception as exc:
        print(f"[WARN] MAST PS1 DR2 failed: {exc}", flush=True)

    # 3. GALEX via MAST Catalogs
    req_galex = {
        "service": "Mast.Catalogs.Galex.Cone",
        "format": "json",
        "params": {"ra": RA_DEG, "dec": DEC_DEG, "radius": 30.0 / 3600.0},
    }
    try:
        r = requests.post(mast_url, data={"request": json.dumps(req_galex)}, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        rows = r.json().get("data", [])
        df = pd.DataFrame(rows)
        if not df.empty:
            df = df.rename(columns={"ra": "RAJ2000", "dec": "DEJ2000", "fuv_mag": "FUVmag", "nuv_mag": "NUVmag"})
            _save_bytes(raw_dir / "galex_30arcsec.csv", df.to_csv(index=False).encode("utf-8"), mast_url, "MAST GALEX Cone", manifest)
            print(f"[OK] galex_30arcsec.csv (MAST): {len(df)} rows", flush=True)
        else:
            print("[OK] galex_30arcsec.csv (MAST): 0 detections within 30\"", flush=True)
    except Exception as exc:
        print(f"[WARN] MAST GALEX failed: {exc}", flush=True)

    # 4. TESS light curves via MAST CAOM
    req_obs = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obsid,obs_id,obs_collection,provenance_name,target_name,s_ra,s_dec,t_min,t_max,dataproduct_type,dataURL",
            "filters": [
                {"paramName": "obs_collection", "values": ["TESS", "HLSP"]},
                {"paramName": "target_name", "values": [TARGET_TIC, f"TIC {TARGET_TIC}", f"0000000{TARGET_TIC}"]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
            ],
        },
    }
    try:
        r = requests.post(mast_url, data={"request": json.dumps(req_obs)}, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        _save_bytes(raw_dir / "mast_tess_obs.json", r.content, mast_url, "MAST TESS Filtered", manifest)
        rows = r.json().get("data", [])
        print(f"[OK] mast_tess_obs.json: {len(rows)} timeseries observations", flush=True)

        if not rows:
            req_cone = {
                "service": "Mast.Caom.Cone",
                "format": "json",
                "params": {"ra": RA_DEG, "dec": DEC_DEG, "radius": 0.005},
            }
            r2 = requests.post(mast_url, data={"request": json.dumps(req_cone)}, headers=HEADERS, timeout=TIMEOUT)
            r2.raise_for_status()
            _save_bytes(raw_dir / "mast_cone_obs.json", r2.content, mast_url, "MAST CAOM Cone", manifest)
            rows = [
                x for x in r2.json().get("data", [])
                if x.get("dataproduct_type") == "timeseries" and x.get("obs_collection") in ("TESS", "HLSP")
            ]
            print(f"[OK] mast_cone_obs.json: {len(rows)} TESS/HLSP timeseries rows", flush=True)

        def _prio(row: Dict[str, Any]) -> int:
            prov = str(row.get("provenance_name", "")).upper()
            if prov == "SPOC":
                return 0
            if "TESS-SPOC" in prov:
                return 1
            if "QLP" in prov:
                return 2
            return 3

        rows_sorted = sorted(rows, key=_prio)
        downloaded = 0
        for row in rows_sorted:
            if downloaded >= 3:
                break
            data_url = row.get("dataURL")
            if not data_url or not str(data_url).endswith(".fits"):
                continue
            dl_url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={data_url}"
            prov = str(row.get("provenance_name", "tess")).lower().replace(" ", "_")
            obs_id = str(row.get("obs_id", downloaded)).replace("/", "_")
            out_fits = raw_dir / f"tess_{prov}_{obs_id}.fits"
            try:
                rf = requests.get(dl_url, headers=HEADERS, timeout=90)
                rf.raise_for_status()
                _save_bytes(out_fits, rf.content, dl_url, f"TESS FITS {obs_id}", manifest)
                print(f"[OK] {out_fits.name}: {len(rf.content)} bytes", flush=True)
                downloaded += 1
            except Exception as exc:
                print(f"[WARN] TESS download {obs_id} failed: {exc}", flush=True)
    except Exception as exc:
        print(f"[WARN] MAST TESS query failed: {exc}", flush=True)


def fetch_tile_control_stars(
    raw_dir: Path,
    coadd_id: str,
    manifest: List[Dict[str, Any]],
    n_controls: int = 3,
) -> None:
    """Fetch bright zero-excess control stars from the same AllWISE tile + their W1/W3/W4 FITS cutouts."""
    ctrl_adql = f"""
    SELECT TOP {n_controls} designation, ra, dec, w1mpro, w2mpro, w3mpro, w4mpro,
           w3snr, w4snr, cc_flags, ext_flg, coadd_id
    FROM allwise_p3as_psd
    WHERE coadd_id = '{coadd_id}'
      AND w1mpro BETWEEN 6.0 AND 8.5
      AND w4snr > 12
      AND ABS(w1mpro - w4mpro) < 0.25
      AND cc_flags = '0000'
      AND ext_flg = 0
    ORDER BY w4snr DESC
    """
    ctrl_csv = raw_dir / "allwise_tile_controls.csv"
    ok = tap_query_csv("https://irsa.ipac.caltech.edu/TAP/sync", ctrl_adql, ctrl_csv, manifest)
    if not ok or not ctrl_csv.exists():
        return

    df_ctrl = pd.read_csv(ctrl_csv, dtype={"cc_flags": str, "designation": str, "coadd_id": str})
    grp = coadd_id[:4]
    sub = coadd_id[:2]
    for idx, row in df_ctrl.head(n_controls).iterrows():
        c_ra = float(row["ra"])
        c_dec = float(row["dec"])
        desig = str(row["designation"])
        for band in (1, 3, 4):
            fits_url = (
                f"https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd/"
                f"{sub}/{grp}/{coadd_id}/{coadd_id}-w{band}-int-3.fits"
                f"?center={c_ra:.6f},{c_dec:.6f}&size=60arcsec"
            )
            try:
                rf = requests.get(fits_url, headers=HEADERS, timeout=TIMEOUT)
                rf.raise_for_status()
                out_f = raw_dir / f"allwise_ctrl{idx + 1}_w{band}_cutout.fits"
                _save_bytes(out_f, rf.content, fits_url, f"AllWISE tile {coadd_id} control {desig} W{band} FITS", manifest)
                print(f"[OK] {out_f.name}: {len(rf.content)} bytes", flush=True)
            except Exception as exc:
                print(f"[WARN] Control {idx + 1} W{band} FITS failed: {exc}", flush=True)


def fetch_cutouts(raw_dir: Path, manifest: List[Dict[str, Any]]) -> None:
    """Download Legacy DR10 optical JPEG cutout and AllWISE W1-W4 FITS cutouts."""
    ls_url = (
        f"https://www.legacysurvey.org/viewer/cutout.jpg?"
        f"ra={RA_DEG:.6f}&dec={DEC_DEG:.6f}&layer=ls-dr10&pixscale=0.262&size=120"
    )
    try:
        r = requests.get(ls_url, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        _save_bytes(raw_dir / "legacy_dr10_cutout.jpg", r.content, ls_url, "LS DR10 31arcsec cutout", manifest)
        print(f"[OK] legacy_dr10_cutout.jpg: {len(r.content)} bytes", flush=True)
    except Exception as exc:
        print(f"[WARN] Legacy DR10 cutout failed: {exc}", flush=True)

    ibe_url = f"https://irsa.ipac.caltech.edu/ibe/search/wise/allwise/p3am_cdd?POS={RA_DEG:.6f},{DEC_DEG:.6f}"
    try:
        r = requests.get(ibe_url, headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        _save_bytes(raw_dir / "irsa_allwise_ibe.tbl", r.content, ibe_url, "IRSA AllWISE IBE search", manifest)
        coadd_id = None
        cols = []
        for line in r.text.splitlines():
            if line.startswith("\\") or not line.strip():
                continue
            if line.startswith("|"):
                if not cols:
                    cols = [c.strip() for c in line.strip("|").split("|")]
                continue
            parts = line.split()
            if cols and "coadd_id" in cols and len(parts) > cols.index("coadd_id"):
                coadd_id = parts[cols.index("coadd_id")]
                break
        if coadd_id:
            grp = coadd_id[:4]
            sub = coadd_id[:2]
            for band in (1, 2, 3, 4):
                fits_url = (
                    f"https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd/"
                    f"{sub}/{grp}/{coadd_id}/{coadd_id}-w{band}-int-3.fits"
                    f"?center={RA_DEG:.6f},{DEC_DEG:.6f}&size=60arcsec"
                )
                try:
                    rf = requests.get(fits_url, headers=HEADERS, timeout=TIMEOUT)
                    rf.raise_for_status()
                    out_f = raw_dir / f"allwise_w{band}_cutout.fits"
                    _save_bytes(out_f, rf.content, fits_url, f"AllWISE W{band} 60arcsec FITS", manifest)
                    print(f"[OK] {out_f.name}: {len(rf.content)} bytes", flush=True)
                except Exception as exc:
                    print(f"[WARN] AllWISE W{band} FITS failed: {exc}", flush=True)
            fetch_tile_control_stars(raw_dir, coadd_id, manifest, n_controls=3)
    except Exception as exc:
        print(f"[WARN] IRSA AllWISE IBE failed: {exc}", flush=True)


def fetch_all(base_dir: Path = Path(".")) -> None:
    raw_dir = base_dir / "data" / "raw"
    meta_dir = base_dir / "data" / "metadata"
    raw_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)
    manifest: List[Dict[str, Any]] = []

    print(f"Fetching public archive data for {TARGET_NAME} (TIC {TARGET_TIC}) at RA={RA_DEG:.6f}, Dec={DEC_DEG:.6f}", flush=True)

    # 1. Gaia DR3 (60" cone via IRSA TAP gaia_dr3_source — fast & reliable)
    gaia_irsa_adql = f"""
    SELECT source_id, ra, dec, ra_error, dec_error, parallax, parallax_error,
           pmra, pmra_error, pmdec, pmdec_error, ruwe,
           astrometric_excess_noise, astrometric_excess_noise_sig,
           ipd_frac_multi_peak, non_single_star,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
           phot_bp_rp_excess_factor, radial_velocity, radial_velocity_error,
           rv_nb_transits, rv_chisq_pvalue, rv_amplitude_robust, vbroad,
           teff_gspphot, logg_gspphot, mh_gspphot,
           ag_gspphot, ebpminrp_gspphot, distance_gspphot
    FROM gaia_dr3_source
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_DEG:.6f}, {DEC_DEG:.6f}, {60.0/3600.0:.6f})) = 1
    """
    tap_query_csv("https://irsa.ipac.caltech.edu/TAP/sync", gaia_irsa_adql, raw_dir / "gaia_dr3_60arcsec.csv", manifest)

    # 2. Legacy Survey DR10 Tractor catalog via Legacy Survey Viewer JSON API (30" box)
    ddeg = 30.0 / 3600.0
    ls_cat_url = (
        f"https://www.legacysurvey.org/viewer/ls-dr10/cat.json?"
        f"ralo={RA_DEG - ddeg:.6f}&rahi={RA_DEG + ddeg:.6f}&declo={DEC_DEG - ddeg:.6f}&dechi={DEC_DEG + ddeg:.6f}"
    )
    try:
        r_ls = requests.get(ls_cat_url, headers=HEADERS, timeout=TIMEOUT)
        r_ls.raise_for_status()
        payload = r_ls.json()
        rd_list = payload.get("rd", [])
        n_src = len(rd_list)
        if n_src > 0:
            rows_ls = []
            for i in range(n_src):
                ra_i, dec_i = rd_list[i]
                fluxes = payload.get("fluxes", [{}])[i] if "fluxes" in payload and i < len(payload["fluxes"]) else {}
                def _f2m(val: Any) -> float | None:
                    try:
                        v = float(val)
                        return 22.5 - 2.5 * __import__("math").log10(v) if v > 0 else None
                    except Exception:
                        return None
                rows_ls.append({
                    "ls_id": f"ls_{i}",
                    "type": payload.get("type", ["PSF"] * n_src)[i],
                    "ra": ra_i,
                    "dec": dec_i,
                    "mag_g": _f2m(fluxes.get("g")),
                    "mag_r": _f2m(fluxes.get("r")),
                    "mag_i": _f2m(fluxes.get("i")),
                    "mag_z": _f2m(fluxes.get("z")),
                    "mag_w1": _f2m(fluxes.get("W1")),
                    "mag_w2": _f2m(fluxes.get("W2")),
                    "mag_w3": _f2m(fluxes.get("W3")),
                    "mag_w4": _f2m(fluxes.get("W4")),
                    "shape_r": payload.get("radius", [None] * n_src)[i] if "radius" in payload else None,
                })
            df_ls = pd.DataFrame(rows_ls)
            _save_bytes(raw_dir / "legacy_dr10_30arcsec.csv", df_ls.to_csv(index=False).encode("utf-8"), ls_cat_url, "LS DR10 cat.json", manifest)
            print(f"[OK] legacy_dr10_30arcsec.csv (LS Viewer): {len(df_ls)} rows", flush=True)
    except Exception as exc:
        print(f"[WARN] Legacy DR10 cat.json failed: {exc}", flush=True)

    # 3. IRSA AllWISE (30" cone)
    allwise_adql = f"""
    SELECT designation, ra, dec, sigra, sigdec,
           w1mpro, w1sigmpro, w1snr, w1rchi2,
           w2mpro, w2sigmpro, w2snr, w2rchi2,
           w3mpro, w3sigmpro, w3snr, w3rchi2,
           w4mpro, w4sigmpro, w4snr, w4rchi2,
           cc_flags, ext_flg, nb, na, ph_qual,
           pmra, pmdec, sigpmra, sigpmdec,
           w1mjdmean, w3mjdmean, w4mjdmean
    FROM allwise_p3as_psd
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_DEG:.6f}, {DEC_DEG:.6f}, {30.0/3600.0:.6f})) = 1
    """
    tap_query_csv("https://irsa.ipac.caltech.edu/TAP/sync", allwise_adql, raw_dir / "allwise_30arcsec.csv", manifest)

    # 4. IRSA 2MASS PSC (30" cone)
    twomass_adql = f"""
    SELECT designation, ra, dec, j_m, j_cmsig, h_m, h_cmsig, k_m, k_cmsig, ph_qual, rd_flg, bl_flg, cc_flg
    FROM fp_psc
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_DEG:.6f}, {DEC_DEG:.6f}, {30.0/3600.0:.6f})) = 1
    """
    tap_query_csv("https://irsa.ipac.caltech.edu/TAP/sync", twomass_adql, raw_dir / "twomass_30arcsec.csv", manifest)

    # 5. IRSA CatWISE2020 (30" cone)
    catwise_adql = f"""
    SELECT source_name, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro,
           pmra, sigpmra, pmdec, sigpmdec, ra_pm, dec_pm, ab_flags, cc_flags
    FROM catwise_2020
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_DEG:.6f}, {DEC_DEG:.6f}, {30.0/3600.0:.6f})) = 1
    """
    tap_query_csv("https://irsa.ipac.caltech.edu/TAP/sync", catwise_adql, raw_dir / "catwise2020_30arcsec.csv", manifest)

    # 6. IRSA NEOWISE-R 10-year single-exposure via Gator
    fetch_neowise_gator(raw_dir, manifest)

    # 7. MAST TIC v8.2, Pan-STARRS DR2, GALEX, TESS light curves
    fetch_mast_catalogs_and_tess(raw_dir, manifest)

    # 8. Optional SIMBAD (short 15s timeout)
    simbad_adql = f"""
    SELECT main_id, otype, ra, dec, sp_type, rvz_radvel, rvz_bibcode, nbref
    FROM basic
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_DEG:.6f}, {DEC_DEG:.6f}, {60.0/3600.0:.6f})) = 1
    """
    tap_query_csv("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", simbad_adql, raw_dir / "simbad_60arcsec.csv", manifest, timeout=15)

    # 9. Cutouts (Legacy DR10 JPEG + AllWISE W1-W4 FITS)
    fetch_cutouts(raw_dir, manifest)

    manifest_path = meta_dir / "manifest.json"
    manifest_obj = {
        "target_name": TARGET_NAME,
        "tic_id": TARGET_TIC,
        "query_ra_deg": RA_DEG,
        "query_dec_deg": DEC_DEG,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "files": manifest,
    }
    manifest_path.write_text(json.dumps(manifest_obj, indent=2))
    print(f"[DONE] Wrote manifest with {len(manifest)} files to {manifest_path}", flush=True)


if __name__ == "__main__":
    fetch_all()

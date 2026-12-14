"""Model A: Multi-band SED + Blackbody Excess & Stellar Age/Activity Audit.

Implements two independent SED estimators (A1: Full Planck+Dust+Av fit;
A2: Ks-anchored empirical K-dwarf photosphere + Dust fit), exact Johnson &
Soderblom (1987) 6D Galactic (XYZ, UVW) kinematics with Gagné et al. (2018)
Young Moving Group Bayesian membership probabilities, empirical Gaia CMD
elevation, and TESS Lomb-Scargle gyrochronology + flare analysis.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
from scipy.signal import lombscargle

# Physical constants (CGS)
H_PLANCK = 6.62607015e-27  # erg s
C_LIGHT = 2.99792458e10    # cm / s
K_BOLTZ = 1.380649e-16     # erg / K
SIGMA_SB = 5.670374419e-5  # erg cm^-2 s^-1 K^-4
RSUN_CM = 6.957e10         # cm
LSUN_ERG_S = 3.828e33      # erg / s
PC_CM = 3.08567758149e18   # cm
JY_TO_CGS = 1.0e-23        # erg s^-1 cm^-2 Hz^-1

# Photometric band definitions: (lambda_eff_um, zero_point_Jy, A_lambda/A_V)
# Zero points: Vega for Gaia/2MASS/WISE; AB (3631 Jy) for PS1/Legacy/GALEX
BAND_PARAMS: Dict[str, Tuple[float, float, float]] = {
    "GALEX_FUV": (0.1539, 3631.0, 2.65),
    "GALEX_NUV": (0.2316, 3631.0, 2.85),
    "PS1_g":     (0.4810, 3631.0, 1.19),
    "PS1_r":     (0.6170, 3631.0, 0.87),
    "PS1_i":     (0.7520, 3631.0, 0.67),
    "PS1_z":     (0.8660, 3631.0, 0.51),
    "PS1_y":     (0.9620, 3631.0, 0.43),
    "LS_g":      (0.4770, 3631.0, 1.21),
    "LS_r":      (0.6370, 3631.0, 0.83),
    "LS_i":      (0.7770, 3631.0, 0.63),
    "LS_z":      (0.9160, 3631.0, 0.47),
    "Gaia_BP":   (0.5036, 3552.0, 1.08),
    "Gaia_G":    (0.5822, 3228.8, 0.84),
    "Gaia_RP":   (0.7620, 2555.0, 0.63),
    "2MASS_J":   (1.2350, 1594.0, 0.282),
    "2MASS_H":   (1.6620, 1024.0, 0.175),
    "2MASS_Ks":  (2.1590, 666.7,  0.112),
    "WISE_W1":   (3.3526, 309.54, 0.060),
    "WISE_W2":   (4.6028, 171.787, 0.045),
    "WISE_W3":   (11.5608, 31.674, 0.050),
    "WISE_W4":   (22.0883, 8.363,  0.025),
}

# Empirical Pecaut & Mamajek (2013) main-sequence Gaia M_G vs (BP - RP)
# Covers G0V to M4V
PM13_BPRP = np.array([0.78, 0.85, 0.98, 1.15, 1.35, 1.50, 1.65, 1.85, 2.10, 2.45, 2.85])
PM13_MG   = np.array([4.35, 4.75, 5.45, 6.15, 6.85, 7.35, 7.80, 8.40, 9.25, 10.45, 11.75])

# Empirical K5V-K7V photospheric Ks - W3 and Ks - W4 colors (Pecaut & Mamajek 2013)
EMPIRICAL_KS_W3 = 0.08
EMPIRICAL_KS_W4 = 0.12

# Gagné et al. (2018) Table 7 core parameters for 14 nearby Young Moving Groups
# (name, age_Myr, X, Y, Z [pc], U, V, W [km/s], sig_pos [pc], sig_vel [km/s])
YOUNG_ASSOCIATIONS: List[Tuple[str, float, float, float, float, float, float, float, float, float]] = [
    ("US",      10.0,  134.0, -21.0,  51.0,  -6.2, -16.2, -6.9, 15.0, 3.0),
    ("UCL",     16.0,  118.0, -68.0,  31.0,  -5.1, -19.7, -4.6, 25.0, 3.5),
    ("LCC",     15.0,   62.0, -99.0,  14.0,  -7.8, -20.7, -6.0, 20.0, 3.5),
    ("TWA",     10.0,   14.0, -49.0,  21.0, -11.1, -18.9, -5.6, 15.0, 2.5),
    ("BPMG",    24.0,   19.0,  -5.0, -14.0,  -9.8, -16.1, -9.0, 25.0, 2.5),
    ("THA",     45.0,    6.0, -21.0, -37.0,  -9.8, -20.9, -1.0, 20.0, 2.5),
    ("COL",     42.0,  -28.0, -29.0, -31.0, -11.9, -21.3, -5.7, 25.0, 2.5),
    ("CAR",     45.0,   15.0, -58.0, -15.0, -10.7, -21.9, -5.5, 25.0, 2.5),
    ("ARG",     45.0,   15.0, -56.0,  -8.0, -22.5, -14.6, -5.0, 30.0, 3.0),
    ("ABDMG",  149.0,   -6.0,  -1.0, -14.0,  -7.1, -27.2, -13.8, 30.0, 3.0),
    ("OCT",     35.0,   15.0, -85.0, -62.0, -13.7,  -4.8, -10.9, 35.0, 3.0),
    ("EPSC",     4.0,   52.0, -86.0, -25.0,  -9.9, -20.7, -9.6, 15.0, 2.5),
    ("ETAC",    11.0,   33.0, -81.0, -35.0, -10.2, -20.7, -11.2, 10.0, 2.0),
    ("32OR",    22.0,  -88.0, -25.0, -36.0, -12.8, -18.8, -9.0, 20.0, 2.5),
]


def mag_to_fnu_jy(mag: float, band: str) -> float:
    """Convert magnitude to flux density F_nu in Jy."""
    _, zp, _ = BAND_PARAMS[band]
    return float(zp * 10.0 ** (-0.4 * mag))


def mag_err_to_fnu_err_jy(mag: float, mag_err: float, band: str) -> float:
    """Convert magnitude uncertainty to F_nu uncertainty in Jy."""
    fnu = mag_to_fnu_jy(mag, band)
    return float(fnu * 0.4 * math.log(10.0) * max(mag_err, 0.01))


def planck_bnu_cgs(lam_um: np.ndarray, temp_k: float) -> np.ndarray:
    """Planck function B_nu(T) in erg s^-1 cm^-2 Hz^-1 sr^-1."""
    lam_cm = np.asarray(lam_um, dtype=float) * 1.0e-4
    nu = C_LIGHT / lam_cm
    x = np.clip((H_PLANCK * nu) / (K_BOLTZ * max(temp_k, 10.0)), 1e-6, 700.0)
    return (2.0 * H_PLANCK * nu**3 / C_LIGHT**2) / np.expm1(x)


def stellar_fnu_jy(lam_um: np.ndarray, teff_k: float, r_rsun: float, dist_pc: float, av: float = 0.0, al_av: Optional[np.ndarray] = None) -> np.ndarray:
    """Model stellar photospheric flux density in Jy."""
    bnu = planck_bnu_cgs(lam_um, teff_k)
    solid_angle = math.pi * (r_rsun * RSUN_CM / (dist_pc * PC_CM)) ** 2
    fnu = (bnu * solid_angle) / JY_TO_CGS
    if av > 0.0 and al_av is not None:
        fnu = fnu * 10.0 ** (-0.4 * av * al_av)
    return fnu


def dust_fnu_jy(lam_um: np.ndarray, t_dust_k: float, f_ir: float, l_star_lsun: float, dist_pc: float) -> np.ndarray:
    """Model optically thin single-temperature blackbody dust flux density in Jy.

    Total bolometric dust luminosity L_IR = f_ir * L_star = 4*pi*d^2 * pi * Omega_dust * (sigma_SB * T_dust^4 / pi).
    Hence Omega_dust = f_ir * L_star / (4 * pi * d^2 * sigma_SB * T_dust^4) * pi = f_ir * L_star / (4 * d^2 * sigma_SB * T_dust^4).
    Wait: F_bol_dust = Omega_dust * (sigma_SB * T_dust^4 / pi) = f_ir * L_star / (4 * pi * d^2).
    Therefore Omega_dust = f_ir * L_star / (4 * d^2 * sigma_SB * T_dust^4).
    And F_nu_dust = Omega_dust * B_nu(T_dust).
    """
    bnu = planck_bnu_cgs(lam_um, t_dust_k)
    d_cm = dist_pc * PC_CM
    l_ir_cgs = f_ir * l_star_lsun * LSUN_ERG_S
    omega_dust = l_ir_cgs / (4.0 * d_cm**2 * SIGMA_SB * max(t_dust_k, 10.0) ** 4)
    return (omega_dust * bnu) / JY_TO_CGS


def fit_sed_model_a1(
    photometry: Dict[str, Tuple[float, float]],
    dist_pc: float,
    av_max: float = 0.5,
) -> Dict[str, Any]:
    """Estimator A1: Full optical+NIR Planck photosphere + MIR dust blackbody fit."""
    phot_bands = [b for b in photometry if b in BAND_PARAMS and b not in ("WISE_W2", "WISE_W3", "WISE_W4", "GALEX_FUV", "GALEX_NUV")]
    if len(phot_bands) < 3:
        raise ValueError(f"Need >= 3 photospheric bands, got {phot_bands}")

    lam_p = np.array([BAND_PARAMS[b][0] for b in phot_bands])
    al_av_p = np.array([BAND_PARAMS[b][2] for b in phot_bands])
    f_p = np.array([mag_to_fnu_jy(photometry[b][0], b) for b in phot_bands])
    # Include 5% systematic floor to account for K-dwarf molecular bands
    ferr_p = np.array([
        math.hypot(mag_err_to_fnu_err_jy(photometry[b][0], photometry[b][1], b), 0.05 * mag_to_fnu_jy(photometry[b][0], b))
        for b in phot_bands
    ])

    def res_phot(params: np.ndarray) -> np.ndarray:
        teff, r_rsun, av = params
        model = stellar_fnu_jy(lam_p, teff, r_rsun, dist_pc, av, al_av_p)
        return (f_p - model) / ferr_p

    sol_p = least_squares(
        res_phot,
        x0=[4250.0, 0.70, 0.05],
        bounds=([2500.0, 0.10, 0.0], [10000.0, 50.0, av_max]),
    )
    teff, r_rsun, av = [float(x) for x in sol_p.x]
    l_star_lsun = float((r_rsun**2) * (teff / 5772.0) ** 4)
    chi2_phot = float(np.sum(sol_p.fun**2))
    dof_phot = max(len(phot_bands) - 3, 1)

    # Compute MIR residuals on W2, W3, W4
    mir_bands = [b for b in ("WISE_W2", "WISE_W3", "WISE_W4") if b in photometry]
    lam_m = np.array([BAND_PARAMS[b][0] for b in mir_bands])
    al_av_m = np.array([BAND_PARAMS[b][2] for b in mir_bands])
    f_m = np.array([mag_to_fnu_jy(photometry[b][0], b) for b in mir_bands])
    ferr_m = np.array([
        math.hypot(mag_err_to_fnu_err_jy(photometry[b][0], photometry[b][1], b), 0.03 * mag_to_fnu_jy(photometry[b][0], b))
        for b in mir_bands
    ])
    f_m_phot = stellar_fnu_jy(lam_m, teff, r_rsun, dist_pc, av, al_av_m)
    f_m_ex = f_m - f_m_phot

    snr_ex = {b: float(f_m_ex[i] / ferr_m[i]) for i, b in enumerate(mir_bands)}
    frac_ex = {b: float(max(f_m_ex[i], 0.0) / max(f_m[i], 1e-12)) for i, b in enumerate(mir_bands)}

    # Fit dust blackbody (T_dust, log10(f_ir)) on W2, W3, W4
    if "WISE_W3" in photometry and "WISE_W4" in photometry and max(snr_ex.get("WISE_W3", 0.0), snr_ex.get("WISE_W4", 0.0)) > 2.0:
        def res_dust(params: np.ndarray) -> np.ndarray:
            t_dust, log_fir = params
            f_dust = dust_fnu_jy(lam_m, t_dust, 10.0**log_fir, l_star_lsun, dist_pc)
            return (f_m_ex - f_dust) / ferr_m

        sol_d = least_squares(
            res_dust,
            x0=[230.0, -2.0],
            bounds=([50.0, -6.0], [1500.0, 0.0]),
        )
        t_dust = float(sol_d.x[0])
        f_ir = float(10.0 ** sol_d.x[1])
        chi2_dust = float(np.sum(sol_d.fun**2))
    else:
        t_dust = float("nan")
        f_ir = 0.0
        chi2_dust = 0.0

    return {
        "teff_k": teff,
        "r_rsun": r_rsun,
        "av_mag": av,
        "l_star_lsun": l_star_lsun,
        "chi2_phot_red": chi2_phot / dof_phot,
        "t_dust_k": t_dust,
        "f_ir": f_ir,
        "chi2_dust": chi2_dust,
        "snr_ex": snr_ex,
        "frac_ex": frac_ex,
        "f_mir_obs_jy": {b: float(f_m[i]) for i, b in enumerate(mir_bands)},
        "f_mir_phot_jy": {b: float(f_m_phot[i]) for i, b in enumerate(mir_bands)},
    }


def fit_sed_model_a2_ks_anchored(
    photometry: Dict[str, Tuple[float, float]],
    dist_pc: float,
    l_star_lsun: float,
) -> Dict[str, Any]:
    """Estimator A2: Empirical Ks-anchored K-dwarf photosphere + Dust fit."""
    if "2MASS_Ks" not in photometry:
        return {"t_dust_k": float("nan"), "f_ir": 0.0, "snr_ex": {}}

    ks_mag, ks_err = photometry["2MASS_Ks"]
    w3_phot_mag = ks_mag - EMPIRICAL_KS_W3
    w4_phot_mag = ks_mag - EMPIRICAL_KS_W4

    mir_bands = [b for b in ("WISE_W3", "WISE_W4") if b in photometry]
    f_phot_map = {
        "WISE_W3": mag_to_fnu_jy(w3_phot_mag, "WISE_W3"),
        "WISE_W4": mag_to_fnu_jy(w4_phot_mag, "WISE_W4"),
    }
    lam_m = np.array([BAND_PARAMS[b][0] for b in mir_bands])
    f_obs = np.array([mag_to_fnu_jy(photometry[b][0], b) for b in mir_bands])
    f_phot = np.array([f_phot_map[b] for b in mir_bands])
    ferr = np.array([
        math.hypot(
            mag_err_to_fnu_err_jy(photometry[b][0], photometry[b][1], b),
            0.08 * f_phot_map[b],  # 8% empirical color scatter
        )
        for b in mir_bands
    ])
    f_ex = f_obs - f_phot
    snr_ex = {b: float(f_ex[i] / ferr[i]) for i, b in enumerate(mir_bands)}

    if len(mir_bands) == 2 and max(snr_ex.values()) > 2.0 and np.all(f_ex > 0):
        def res_d(params: np.ndarray) -> np.ndarray:
            t_d, log_f = params
            return (f_ex - dust_fnu_jy(lam_m, t_d, 10.0**log_f, l_star_lsun, dist_pc)) / ferr

        sol = least_squares(res_d, x0=[230.0, -2.0], bounds=([50.0, -6.0], [1500.0, 0.0]))
        t_dust, f_ir = float(sol.x[0]), float(10.0 ** sol.x[1])
    else:
        t_dust, f_ir = float("nan"), 0.0

    return {"t_dust_k": t_dust, "f_ir": f_ir, "snr_ex": snr_ex}


def _icrs_to_galactic_matrix() -> np.ndarray:
    """Standard ICRS (J2000) to Galactic rotation matrix (ESA Hipparcos / Gaia DR3)."""
    return np.array([
        [-0.0548755604, -0.8734370902, -0.4838350155],
        [+0.4941094279, -0.4448296300, +0.7469822445],
        [-0.8676661490, -0.1980763734, +0.4559837762],
    ], dtype=float)


def compute_galactic_xyz_uvw(
    ra_deg: float,
    dec_deg: float,
    plx_mas: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    rv_km_s: float,
    plx_err: float = 0.05,
    pmra_err: float = 0.05,
    pmdec_err: float = 0.05,
    rv_err: float = 1.0,
    n_mc: int = 1000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Compute heliocentric Galactic (X, Y, Z) [pc] and (U, V, W) [km/s] (U toward GC)."""
    rng = np.random.default_rng(seed)
    t_mat = _icrs_to_galactic_matrix()

    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    ca, sa = math.cos(ra), math.sin(ra)
    cd, sd = math.cos(dec), math.sin(dec)

    # Coordinate basis matrix A (Johnson & Soderblom 1987)
    a_mat = np.array([
        [ca * cd, -sa, -ca * sd],
        [sa * cd,  ca, -sa * sd],
        [sd,      0.0,  cd],
    ], dtype=float)
    b_mat = t_mat @ a_mat

    k_const = 4.740470463533348  # km/s per (mas/yr * kpc)

    def _calc(plx: np.ndarray, pmra: np.ndarray, pmdec: np.ndarray, rv: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        dist_pc = 1000.0 / np.maximum(plx, 0.1)
        pos_icrs = np.vstack([ca * cd * dist_pc, sa * cd * dist_pc, sd * dist_pc])
        xyz = np.einsum("ij,jk->ik", t_mat, pos_icrs)  # (3, N)
        vel_sph = np.vstack([rv, k_const * pmra / np.maximum(plx, 0.1), k_const * pmdec / np.maximum(plx, 0.1)])
        uvw = np.einsum("ij,jk->ik", b_mat, vel_sph)   # (3, N)
        return xyz, uvw

    xyz0, uvw0 = _calc(
        np.array([plx_mas]),
        np.array([pmra_mas_yr]),
        np.array([pmdec_mas_yr]),
        np.array([rv_km_s]),
    )
    plx_s = rng.normal(plx_mas, max(plx_err, 1e-4), n_mc)
    pmra_s = rng.normal(pmra_mas_yr, max(pmra_err, 1e-4), n_mc)
    pmdec_s = rng.normal(pmdec_mas_yr, max(pmdec_err, 1e-4), n_mc)
    rv_s = rng.normal(rv_km_s, max(rv_err, 0.1), n_mc)
    xyz_s, uvw_s = _calc(plx_s, pmra_s, pmdec_s, rv_s)

    return {
        "X_pc": float(xyz0[0, 0]), "Y_pc": float(xyz0[1, 0]), "Z_pc": float(xyz0[2, 0]),
        "U_km_s": float(uvw0[0, 0]), "V_km_s": float(uvw0[1, 0]), "W_km_s": float(uvw0[2, 0]),
        "U_err": float(np.std(uvw_s[0])), "V_err": float(np.std(uvw_s[1])), "W_err": float(np.std(uvw_s[2])),
        "v_tot_km_s": float(np.linalg.norm(uvw0[:, 0])),
    }


def evaluate_ymg_membership(xyz_uvw: Dict[str, Any]) -> Dict[str, Any]:
    """Compute Bayesian BANYAN-style 6D membership probability across 14 YMGs vs field."""
    pos = np.array([xyz_uvw["X_pc"], xyz_uvw["Y_pc"], xyz_uvw["Z_pc"]], dtype=float)
    vel = np.array([xyz_uvw["U_km_s"], xyz_uvw["V_km_s"], xyz_uvw["W_km_s"]], dtype=float)
    verr = np.array([xyz_uvw.get("U_err", 1.0), xyz_uvw.get("V_err", 1.0), xyz_uvw.get("W_err", 1.0)], dtype=float)

    # Field thin-disk prior: broad 3D position (sig=150 pc) & velocity (U,V,W) ~ (-10,-20,-7) +/- (35,25,20)
    field_pos_sig = np.array([150.0, 150.0, 150.0])
    field_vel_mu = np.array([-10.0, -20.0, -7.0])
    field_vel_sig = np.sqrt(np.array([35.0, 25.0, 20.0]) ** 2 + verr**2)
    prior_field = 0.92
    log_like_field = (
        math.log(prior_field)
        - 0.5 * np.sum((pos / field_pos_sig) ** 2 + np.log(2.0 * math.pi * field_pos_sig**2))
        - 0.5 * np.sum(((vel - field_vel_mu) / field_vel_sig) ** 2 + np.log(2.0 * math.pi * field_vel_sig**2))
    )

    log_likes: Dict[str, float] = {"FIELD": float(log_like_field)}
    mahal_6d: Dict[str, float] = {}
    prior_each_ymg = (1.0 - prior_field) / len(YOUNG_ASSOCIATIONS)

    for name, age_myr, gx, gy, gz, gu, gv, gw, spos, svel in YOUNG_ASSOCIATIONS:
        gpos = np.array([gx, gy, gz])
        gvel = np.array([gu, gv, gw])
        sig_p = np.full(3, spos)
        sig_v = np.sqrt(svel**2 + verr**2)
        d2 = float(np.sum(((pos - gpos) / sig_p) ** 2) + np.sum(((vel - gvel) / sig_v) ** 2))
        mahal_6d[name] = math.sqrt(d2)
        ll = (
            math.log(prior_each_ymg)
            - 0.5 * d2
            - 0.5 * float(np.sum(np.log(2.0 * math.pi * sig_p**2)) + np.sum(np.log(2.0 * math.pi * sig_v**2)))
        )
        log_likes[name] = ll

    max_ll = max(log_likes.values())
    weights = {k: math.exp(v - max_ll) for k, v in log_likes.items()}
    tot = sum(weights.values())
    probs = {k: v / tot for k, v in weights.items()}

    ymg_probs = {k: v for k, v in probs.items() if k != "FIELD"}
    best_ymg = max(ymg_probs, key=lambda k: ymg_probs[k])
    p_ymg_total = float(1.0 - probs["FIELD"])

    return {
        "p_ymg_total": p_ymg_total,
        "best_ymg": best_ymg,
        "best_ymg_prob": float(ymg_probs[best_ymg]),
        "best_ymg_mahal_6d": float(mahal_6d[best_ymg]),
        "p_field": float(probs["FIELD"]),
    }


def compute_cmd_elevation(g_mag: float, bp_rp: float, dist_pc: float, av: float = 0.0) -> Dict[str, float]:
    """Compute absolute M_G and elevation Delta M_G relative to Pecaut & Mamajek MS."""
    m_g = g_mag - 5.0 * math.log10(max(dist_pc, 0.1) / 10.0) - 0.84 * av
    bp_rp_0 = bp_rp - 0.45 * av
    m_g_ms = float(np.interp(bp_rp_0, PM13_BPRP, PM13_MG))
    return {
        "M_G": float(m_g),
        "BP_RP_0": float(bp_rp_0),
        "M_G_MS": m_g_ms,
        "delta_M_G": float(m_g - m_g_ms),  # negative = brighter/above MS (PMS or binary)
    }


def analyze_tess_lightcurve(
    time_d: np.ndarray,
    flux_norm: np.ndarray,
    p_min_d: float = 0.15,
    p_max_d: float = 15.0,
    n_freqs: int = 4000,
    freq_chunk_size: int = 200,
) -> Dict[str, Any]:
    """Run memory-safe chunked Lomb-Scargle gyrochronology + rolling-median flare count."""
    mask = np.isfinite(time_d) & np.isfinite(flux_norm)
    t = np.asarray(time_d[mask], dtype=float)
    f = np.asarray(flux_norm[mask], dtype=float)
    if len(t) < 50:
        return {"n_points": int(len(t)), "p_rot_d": float("nan"), "ls_power": 0.0, "r_var": 0.0, "n_flares": 0}

    order = np.argsort(t)
    t, f = t[order], f[order]

    # Normalize & compute local rolling-median residual for impulsive flare detection
    med = float(np.median(f))
    y = (f / med) - 1.0
    win = max(11, min(31, (len(y) // 40) | 1))
    y_smooth = median_filter(y, size=win, mode="nearest")
    y_hp = y - y_smooth
    mad_hp = float(1.4826 * np.median(np.abs(y_hp)))
    sigma_hp = max(mad_hp, 1e-5)

    # Count impulsive >5 sigma brightenings above local rotation trend (flares)
    flare_mask = y_hp > 5.0 * sigma_hp
    n_flares = int(np.sum(np.diff(np.concatenate([[0], flare_mask.astype(int), [0]])) == 1))

    # Clean impulsive outliers for rotation periodogram
    clean = np.abs(y_hp) < 5.0 * sigma_hp
    t_c = t[clean] - t[clean][0]
    y_c = y[clean] - np.mean(y[clean])
    if len(t_c) < 50 or np.std(y_c) < 1e-7:
        return {"n_points": int(len(t)), "p_rot_d": float("nan"), "ls_power": 0.0, "r_var": 0.0, "n_flares": n_flares}

    r_var = float(np.percentile(y_c, 95) - np.percentile(y_c, 5))

    # For ultra-high-cadence (e.g. 20s) light curves (>20,000 points), bin to 2-min cadence
    # before computing the 0.15-15 d rotation periodogram (still >75x oversampled at p_min_d).
    t_ls, y_ls = t_c, y_c
    if len(t_c) > 20000:
        bin_d = 120.0 / 86400.0
        bin_idx = np.floor(t_c / bin_d).astype(np.int64)
        uniq, inv, counts = np.unique(bin_idx, return_inverse=True, return_counts=True)
        t_ls = np.bincount(inv, weights=t_c) / counts
        y_ls = np.bincount(inv, weights=y_c) / counts
        y_ls = y_ls - np.mean(y_ls)

    freqs = np.linspace(1.0 / p_max_d, 1.0 / p_min_d, n_freqs)
    ang_freqs = 2.0 * math.pi * freqs
    # Evaluate in frequency chunks so SciPy never allocates a giant (N_pts, N_freqs) 2D array
    pgram = np.empty(n_freqs, dtype=float)
    step = max(1, int(freq_chunk_size))
    for start in range(0, n_freqs, step):
        stop = min(start + step, n_freqs)
        pgram[start:stop] = lombscargle(t_ls, y_ls, ang_freqs[start:stop], normalize=True)

    best_idx = int(np.argmax(pgram))
    best_power = float(pgram[best_idx])
    best_period = float(1.0 / freqs[best_idx])

    return {
        "n_points": int(len(t)),
        "baseline_d": float(t[-1] - t[0]),
        "p_rot_d": best_period,
        "ls_power": best_power,
        "r_var": r_var,
        "mad_sigma": sigma_hp,
        "n_flares": n_flares,
    }

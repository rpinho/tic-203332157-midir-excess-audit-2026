# Explicit Assumptions & Verification Plan (`ASSUMPTIONS.md`)

Every implicit assumption in the forensic audit of `WISEA J131338.96-193804.5` (`TIC 203332157`) is enumerated below, along with its mathematical/numerical proof or concrete counterexample.

## A1. Photosphere & Blackbody Excess Modeling (Model A)
1. **Blackbody approximation for a K6V photosphere (`T_eff ~ 4200 K`):**
   - *Assumption:* Optical + 2MASS `J, H, Ks` fluxes of a K6V star are approximated by a Planck function `B_nu(T_eff)` (plus optional reddening `A_V`) for the purpose of predicting `W3 (12 um)` and `W4 (22 um)` photospheric fluxes.
   - *Counterexample / Limitation:* K6V stars have strong TiO/H2O/CO molecular opacity in optical/NIR bands, so a pure blackbody can mispredict `W3/W4` photospheric flux by `10-25%` (`0.1-0.25 mag`).
   - *Mitigation:* We implement **two independent photospheric estimators**: (i) a full optical+NIR Planck fit, AND (ii) an empirical `Ks`-anchored Rayleigh-Jeans / Pecaut & Mamajek (2013) intrinsic K6V color predictor (`Ks - W3 = 0.08 ± 0.05`, `Ks - W4 = 0.12 ± 0.08`). For a `1.4% L_*` (`~228 K`) excess, `W4` is `> 3-5 mag` (`15x-100x`) brighter than the photosphere, completely overwhelming a `0.15 mag` photospheric systematic.
2. **Negligible interstellar extinction at `d ~ 105 pc`:**
   - *Assumption:* At `d ~ 105 pc`, `A_V` is small (`< 0.3 mag`), though stars in/near Sco-Cen or Local Bubble walls can have `A_V ~ 0.1-0.4 mag`.
   - *Mitigation:* Allow `A_V in [0, 0.5]` mag as a nuisance parameter in the SED fit (Cardelli et al. 1989 extinction law) and cross-check against Gaia DR3 `ag_gspphot` / `ebpminrp_gspphot`.

## A2. Stellar Age, Kinematics, and Gyrochronology (Model A)
3. **6D `(X, Y, Z, U, V, W)` Young Moving Group (YMG) kinematics:**
   - *Assumption:* Young stars (`< 150 Myr`) in nearby associations (Sco-Cen subgroups US/UCL/LCC, TWA, Beta Pic, Tuc-Hor, Columba, Carina, Argus, AB Dor, Octans) share coherent 3D positions and 3D velocities modeled as 6D Gaussians (Gagné et al. 2018).
   - *Counterexample:* A field star can occasionally overlap a YMG in `(U, V, W)` by chance (`~1-5%` field contamination), OR a young star can be dynamically kicked/binary-perturbed in RV (`sigma_RV > 5 km/s`) so its single-epoch RV misses the YMG core.
   - *Mitigation:* Combine **kinematic probability (`P_YMG`)** with independent **TESS gyrochronology (`P_rot`)**, **Gaia CMD elevation (`Delta M_G`)**, and **GALEX UV / X-ray activity**. Never rely on kinematics alone.
4. **TESS gyrochronology for K6V stars:**
   - *Assumption:* A fast rotation period (`P_rot < 10 d`) with starspot modulation implies youth (`< 300 Myr`) for a single K6V star.
   - *Counterexample:* A **tidally locked short-period binary** (RS CVn / BY Dra) can be `5 Gyr` old and still rotate with `P_rot = 1-10 d`!
   - *Mitigation:* Check Gaia DR3 `RUWE`, `astrometric_excess_noise`, `rv_amplitude_robust`, `non_single_star`, and CMD elevation (`0.75 mag` equal-mass binary sequence) to distinguish a young single star from an old tidally locked binary.
5. **TESS contamination / crowding:**
   - *Assumption:* Periodic modulation in the TESS `21"/pixel` aperture comes from the target star.
   - *Counterexample:* A bright neighbor within `60"` can bleed into the TESS aperture and imprint its own rotation/pulsation period.
   - *Mitigation:* Query ALL Gaia DR3 neighbors within `60"` and check `CROWDSAP` / neighbor `G` magnitudes before attributing any TESS period to the target.

## A3. Multi-Epoch Proper-Motion Co-Movement & Background Galaxy Veto (Model B)
6. **W1/W2 co-movement does NOT prove W3/W4 co-movement:**
   - *Assumption (often falsely made!):* If NEOWISE-R `W1/W2` co-moves with the Gaia star over 10 years, the `W3/W4` excess is physically bound to the star.
   - *Counterexample (CRITICAL!):* For a `228 K` blackbody at `1.4% L_*`, the excess contributes `< 1%` of the flux at `W1 (3.4 um)` and `< 5%` at `W2 (4.6 um)`. Therefore, **even if `W3/W4` comes from a completely stationary background `z ~ 1-2` dusty galaxy**, the `W1/W2` centroid will STILL co-move with the foreground K6V star!
   - *Proof & Mitigation:* We explicitly calculate the fractional excess flux `f_ex(W1)`, `f_ex(W2)` from the SED fit. We use NEOWISE-R `W1/W2` to test (a) whether `W2` shows any excess/centroid pull or temporal variability, and (b) we test `W3/W4` co-spatiality directly via **AllWISE (epoch ~2010.5) vs Gaia DR3 propagated to 2010.5**, **WISE W3/W4 FITS / unWISE image centroids**, **Legacy Survey DR10 Tractor forced photometry & extended-source catalog within `15"`**, and **exact background-galaxy chance-alignment probability `P_chance`**.
7. **Legacy Survey DR10 / Pan-STARRS depth for `z ~ 1-2` dusty galaxies:**
   - *Assumption:* A `z ~ 1-2` dusty galaxy bright enough to produce `W4 ~ 8-9 mag` (`~5-15 mJy`) is detectable in deep optical (`r ~ 23.5`, `z ~ 22.5`).
   - *Counterexample:* Ultra-obscured HyLIRGs / DOGs (Dust-Obscured Galaxies, `F_24um / F_R > 1000`) can have `R > 24-25` mag and be invisible in Pan-STARRS/Legacy optical, OR be hidden directly behind the PSF wings of a `G ~ 11-12` star (`< 1"` separation)!
   - *Mitigation:* Even if no optical galaxy is visible outside `1"`, we compute the **exact optical contrast limit** around the star AND the **exact surface-density prior `P_chance`** for `W4`-bright galaxies (`W4 <= W4_obs`) within radius `theta`, AND inspect `W3/W4` PSF goodness-of-fit (`w3rchi2`, `w4rchi2`, `ext_flg`).

## A4. Synthetic Control Swarm (Model C)
8. **Synthetic realism:**
   - *Assumption:* Our `6,000`-target synthetic control swarm accurately reflects real Gaia/2MASS/AllWISE/NEOWISE/TESS/Legacy noise distributions and astrophysical class boundaries.
   - *Mitigation:* Parameterize noise directly from published survey precision curves (Gaia DR3 astrometry, AllWISE `W3/W4` astrometric/photometric errors, NEOWISE-R single-exposure `~0.25"` scatter, TESS photometric noise) and verify both FPR `< 1%` on background galaxies/young stars and TPR `> 95%` on genuine old-star `1.4%` warm-IR excesses before unblinding.

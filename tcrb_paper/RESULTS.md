# T CrB with Gaia DR4: joint orbit and hot-component light fraction (working notes, 2 Dec 2026)

Preliminary, not for citation. Everything here was run on day-zero DR4 data with scripts in `scripts/`. Numbers are
posterior medians with 16th and 84th percentiles.

## Current baseline (updated 5 Dec 2026: blackbody hot continuum, free λ)

Fit `fixP_chrom2_fdxp_fov`: chromatic term quadratic in time, field-of-view offset plus a noise floor per field of
view (§2b), photocentre scaled by the XP giant fraction, P fixed to Hinkle+25, Gaia RVs only. Derived numbers
come from `scripts/derived.py` and are stored in `results/derived_summary_fixP_chrom2_fdxp_fov.json`. Later
sections keep the earlier numbers as a record of how we got here.

| Quantity | Value |
|---|---|
| α | 0.483 ± 0.020 mas: photocentre semi-major axis at the mean f_hot (free-λ baseline, 5 Dec) |
| λ | 0.85 (+0.43/−0.55): response of the orbit to f_hot (lever arm / a_giant); WD 1.6–1.8, CoM 1, giant 0 |
| i | 67.9 (+1.8/−2.0)° |
| Ω | 355.0 ± 1.5°: the ascending node, where the giant recedes (convention verified, see below) |
| ϖ | 1.107 ± 0.019 mas, d = 903 ± 15 pc: fit value 1.051 minus the DR4 tentative parallax bias Z = −0.0558 mas (`gaia_source.tentative_parallax_bias`, Lindegren, Torra & Ramos-Lerate 2026) |
| K, γ | 24.21 ± 0.09, −28.20 ± 0.07 km/s |
| Noise floors | 0.066 mas (preceding FoV), 0.108 mas (following FoV) |
| FoV offset | −0.031 ± 0.012 mas |
| f(m), f/sin³i | 0.3345 ± 0.0036 M☉, 0.421 (+0.020/−0.016) M☉ |
| (1−f_d)·a | 0.111 ± 0.024 AU (α/ϖ = 0.436 ± 0.020 AU, corrected ϖ) |
| Hot fraction (XP, **blackbody baseline**, `xp_hotfrac_bb_E0.08`) | 20.2% (blackbody 15.6, nebular 2.1, lines 1.9); T_bb ≈ 9000 K, R ≈ 2.9 R☉, L ≈ 50 L☉; giant BP−RP 2.80 (≈ 3560 K); **adopted 0.20 ± 0.02** (giant-to-giant template spread 18.5–23.2%, RVS-weighted 21.6 ± 1.8%; reddening ±0.006) |
| RVS veiling β (baseline) | 1.13 (+0.14/−0.15) |
| Lever arm λ (in units of a_giant) | from the size: 1.00 ± 0.24 (2.6–3.3σ below the WD value); from the response: 0.85 (+0.43/−0.55) (1.8–2.2σ; 0.61–0.85 across chromatic models); combined 0.98 ± 0.21 (3.1–4.0σ, optimistic) |
| M_WD for M_RG = 0.69 / 0.93 / 1.12 | 1.11 / 1.27 / 1.38 M☉ (± 0.03) |
| M_RG needed for M_WD = 1.37 | 1.10 ± 0.05 M☉ |
| ϖ (orbit fit) − ϖ (DR4 catalogue) | −0.067 ± 0.027 mas (2.5σ); catalogue 1.118 ± 0.019 (1.174 corrected). Caused by the orbit: a single-star fit to our own transits gives 1.108–1.110 (uncorrected) with or without the chromatic/FoV terms; adding the orbit lowers it by 0.05–0.06 |
| Eccentricity | 0.007 (0.005–0.012) from Fekel + HERMES + TSU (1997–2024), 0.006 with Gaia added; circular adopted. Gaia alone gives a spurious 0.026: HERMES in the same window doesn't show it, so it's likely burst-correlated jitter |

Posterior corner plot: `figures/corner.png` (`scripts/fig_corner.py`).

**Ω convention, verified 4 Dec.** Our model reproduces the DR4 catalogue Campbell elements of six near-circular
`AstroSpectroSB1` binaries near T CrB (`scripts/omega_convention_test.py`, `results/omega_convention_test.csv`):
- Ω to within 0.03–0.2°, and 2.7° for the one with e = 0.03;
- argument of latitude to within 0.3° (1.8° for that star);
- i, α and K all match;
- no 180° flips, including retrograde (i > 90°) cases.

Gaia defines the ascending node as the node where the object moves away from the observer. Analytically, our
abscissa and RV equations are identical to Gaia's (DR4 documentation Eq. 11.9 and the standard RV formula).

## Data

| Product (DR4 bulk server) | T CrB rows | Used for |
|---|---|---|
| EpochAstrometryGoldenSample | 230 transits (202 after the day-zero selection), 2014.6–2020.0 | Photocentre orbit, parallax, and `colour_factor_al` for the chromatic terms |
| RvsEpochParametersSingle | 89 epoch RVs (87 valid), 2014.8–2020.0 | Giant's RV orbit |
| XpEpochSpectrumGoldenSample | 227 epoch BP/RP spectra (198 usable) | Hot-component light fraction |
| EpochPhotometry | Per-transit G flux | Normalising the XP spectra |
| RvsTwoBodyOrbit, NSS tables | none for T CrB | – |
| Literature | 100 HERMES RVs (Planquart+25, Table B.1), 2011–2023 | Independent check on P and K |

The DR3 *mean* RV (−4.5 km/s against γ = −28 km/s) was a catalogue-level problem. The DR4 epoch RVs are fine.

## 1. Gaia RVs alone reproduce the literature spectroscopic orbit

| Data | P [d] | K [km/s] | γ [km/s] | RV jitter [km/s] |
|---|---|---|---|---|
| Gaia RVS (87 RVs, joint fit) | 227.33 ± 0.06 (free) | 24.21 ± 0.09 | −28.20 ± 0.07 | 0.48 ± 0.05 |
| HERMES, all (2011–2023) | 227.53 ± 0.03 | 23.96 ± 0.08 | – | ~0.5 |
| HERMES, Gaia window only | 227.45 ± 0.08 | 24.00 ± 0.10 | – | ~0.5 |
| Hinkle+25 (206 RVs, 1946–2024) | 227.549 ± 0.005 | 24.086 ± 0.060 | −27.956 ± 0.042 | – |

- **Period:** a 5-year window with ~0.5 km/s of (probably correlated, pulsation-driven) jitter cannot pin P, so the fits below fix P = 227.5494 d (Hinkle+25). The HERMES RVs from the same window also give a short P. None of the astrometric results depend on this choice.
- **Phase:** at fixed P, the Gaia RV phase matches Hinkle's T₀ (maximum velocity) to **0.00 ± 0.14 d**.

## 2. Joint astrometric + RV orbit; chromaticity is the main systematic

**Model.** Circular orbit, with ω shared between the photocentre and the giant. The 5 astrometric parameters are marginalised analytically. Noise floors are free for both the astrometry and the RVs. Sampling uses emcee (48 walkers × 6000 steps, autocorrelation time ≲ 130). Script: `scripts/joint_fit.py`.

**The noise floor is specific to T CrB.** The day-zero orbit needed a 0.146 mas per-transit noise floor. Five control stars of matched G, 0.2–0.4° away, need only 0.02–0.07 mas (`output/gaiadr4/dayzero/nulltest/null_results.csv`).

**The residuals are chromatic** (`scripts/noise_diag.py`):
- They correlate with `colour_factor_al` at ρ = +0.57 (p = 5×10⁻¹⁹).
- AGIS used a single ν_eff = 1.3305 μm⁻¹, but T CrB's spectrum changed during the super-active state.
- Fitted Δν_eff × `colour_factor_al` terms: Δν_eff rises from about 0.02 μm⁻¹ (2015–16) to 0.11 μm⁻¹ (2019). The per-year values are 0.022, 0.028, −0.017, 0.036 and 0.111 (±0.007–0.013).
- The trend follows time, not the per-transit BP−RP.

| Model | α [mas] | i [°] | Ω [°] | ϖ [mas] | Noise floor [mas] | (1−f_d)·a [AU] | ln L gain |
|---|---|---|---|---|---|---|---|
| No chromatic term | 0.432 ± 0.033 | 61.8 (+3.9/−4.5) | 356 ± 2 | 1.066 ± 0.032 | 0.147 | 0.170 ± 0.050 | 0 |
| Δν constant | 0.464 ± 0.027 | 65.6 (+2.7/−2.9) | 358 ± 1.5 | 1.064 ± 0.026 | 0.117 | 0.121 ± 0.036 | +37 |
| **Δν quadratic in t** | **0.485 ± 0.021** | **69.2 (+2.0/−2.1)** | **356 ± 1.5** | **1.065 ± 0.020** | **0.088** | **0.087 ± 0.027** | **+71** |
| Δν per year | 0.484 ± 0.022 | 69.1 (+1.9/−2.1) | 357 ± 1.4 | 1.057 ± 0.021 | 0.089 | 0.085 ± 0.028 | +67 |
| Quadratic + XP f_d(t) scaling | 0.475 ± 0.021 | 69.0 (+2.0/−2.2) | 355 ± 1.5 | 1.063 ± 0.020 | 0.088 | 0.095 ± 0.027 | +71 |
| Quadratic + HERMES RVs, P free | 0.485 ± 0.022 | 69.2 (+1.9/−2.2) | 356 ± 1.5 | 1.065 ± 0.020 | 0.088 | 0.083 ± 0.028 | – |
| Quadratic + phase harmonics 1–2 + XP f_d(t) | 0.478 ± 0.022 | 69.5 (+2.0/−2.1) | 355 ± 1.6 | 1.060 ± 0.021 | 0.088 | 0.090 ± 0.027 | +54* |

\* The ln L gain is a marginal likelihood: the 4 extra linear parameters cost more than they gain (−17 against the quadratic model). See §2a.

Notes on the table:
- (1−f_d)·a = a_giant − α/ϖ, where a_giant = a₁ sin i / sin i comes from K, P and i. It is the photocentre's shortfall, and is independent of the masses.
- **Ω depends on a sign convention.** The RV-to-astrometry convention was taken to be that of Gaia's AstroSpectroSB1 (Halbwachs+23) and has not yet been verified. If it is wrong, Ω shifts by 180°; nothing else changes.
- **Parallax:** 1.063 ± 0.020 mas, with no zero-point correction. Hinkle+25's parallax-free solution (1.329 mas) is excluded at about 13σ.

## 2a. Tests of the chromatic model

Script: `scripts/chrom_tests.py`; results in `results/chrom_tests.json` and `results/chrom_injection.csv`; figure `figures/chrom_injection.png`.

**Fast linear version.** At fixed P, the model is linear in 5 astrometric parameters, 4 Thiele–Innes constants and the chromatic terms. On T CrB it reproduces the joint fit:

| Chromatic terms | α [mas] | i [°] | Noise floor [mas] |
|---|---|---|---|
| None | 0.437 | 63.1 (+3.6/−4.2) | 0.147 |
| Constant | 0.470 | 66.5 | 0.117 |
| Linear in t | 0.472 | 68.0 | 0.102 |
| Quadratic in t | 0.487 | 69.5 (+2.0/−2.1) | 0.090 |

The orbit and chromatic parameters are only weakly correlated (|r| ≤ 0.18).

**Phase-locked chromatic terms** (cf × cos/sin of 1× and 2× the orbital phase), significance at a fixed noise floor:

| Terms added | Δχ² | Parameters | p | i [°] |
|---|---|---|---|---|
| Time polynomial, starting from none | 277 | 3 | 9×10⁻⁶⁰ | 69.5 |
| Phase harmonic 1, given the time polynomial | 2.4 | 2 | 0.30 | 69.8 |
| Phase harmonics 1–2, given the time polynomial | 4.5 | 4 | 0.35 | 70.1 |
| Phase harmonics 1–2 alone | 35.6 | 4 | 3.5×10⁻⁷ | 65.8 (floor 0.135) |

The chromatic error is a slow drift, not something locked to the orbit. The full joint MCMC with phase harmonics 1–2 gives i = 69.5 (+2.0/−2.1)° (table above).

**Control stars.** The 5 null-test controls (G 8.8–9.6, 0.2–0.4° away) were fitted with the same model:
- Four (BP−RP 0.5–1.7) show no chromatic signal: Δχ² = 0.2–2.3 for 3 terms, and their floors don't change.
- The reddest control, 1220138880957883520 (BP−RP 2.99, a variable M giant), shows the same time pattern as T CrB at about half the amplitude: Δν coefficients 0.0025/0.0096/0.0050 against T CrB's 0.0043/0.0195/0.0138. Δχ² = 78 and its floor drops from 0.068 to 0.050 mas.
- So at least part of T CrB's chromatic drift is probably a generic, time-dependent chromaticity calibration error for very red sources, not only T CrB's own colour change. Either way the correction applies.
- Adding the chromatic terms creates no spurious orbits (α = 0.005–0.027 mas, unchanged).

**Injection–recovery.** Into each control's real abscissae we injected:
- T CrB's orbit (α = 0.485 mas, Ω = 356°, ω = 223°) at i = 55°, 62° or 69°;
- T CrB's fitted Δν(t) multiplied by the control's own colour factors, scaled ×0, ×1 or ×2;
- Gaussian noise up to T CrB's 0.088 mas floor;
- with Ω either T CrB's or random.

That is 100 noise realisations per control star (500 per cell), each recovered with and without the chromatic terms. Median Δi with scatter:

| Injected Δν | Geometry | No chromatic terms | Chromatic terms (quadratic) |
|---|---|---|---|
| ×0 | T CrB | −0.3 to −0.1 ± 2.0–2.6° | +0.3 to +0.5 ± 2.1–2.7° |
| ×1 | T CrB | **−5.5 to −7.3° ± 2.8–3.9**; α −0.025 mas | +0.4 to +0.6 ± 2.1–2.6° |
| ×2 | T CrB | −11 to −15° ± 3.9–6.1 | +0.4 to +0.6 ± 2.0–2.7° |
| ×1 | random Ω | −0.1 to +1.1 ± 4.4–5.8° | +0.0 to +0.1 ± 2.3–2.8° |
| ×2 | random Ω | +1.2 to +2.9 ± 7.6–9.9° | +0.0 to +0.4 ± 2.3–2.8° |

Conclusions:
- The chromatic terms do not bias clean data (≤0.5°) and cost almost no precision.
- A T CrB-like chromatic error, at T CrB's particular orbit-versus-scan geometry, pulls the uncorrected inclination down by 6–7°, which is exactly the 62° against 69° difference seen in T CrB.
- The corrected model recovers the true i at every injected inclination. **The i = 69° result is robust to this systematic.**
- The +0.4° median bias of the corrected model is negligible next to the 2° statistical error.

## 2b. Field-of-view systematics (the "lines" in the photocentre plot)

Scripts: `scripts/fig_bursts_diag.py` (diagnostic figure `figures/diag_bursts.png`); residuals in
`results/transit_residuals_baseline.csv`.

**What the lines are.** Each point in the old photocentre panel is one transit, already averaged over its CCDs; none
are CCD-level data.
- 104 of the 202 transits fall in five bursts: 2015.84 (8 transits), 2016.87 (41), 2018.33 (12), 2019.36 (22) and
  2019.87 (21). Each lasts 1–3 days, with transits every ~6 h plus the second field of view 106.5 min later.
- Within a burst the scan angle varies by only 4–26° and the model orbit position by ≤0.04 mas.
- Each transit measures only its along-scan position, and the old plot put the residual along the scan direction.
  So a burst's points necessarily lie on a line through the model position, and the line's length is just the
  residual scatter (rms 0.06–0.10 mas). The new panel (b) draws each transit as its constraint line, plus
  phase-binned 2-D positions with error ellipses.

**Structure within the bursts:**
- No trend with time (ρ = −0.05).
- No dependence on CCD row.
- A significant field-of-view offset: the following FoV sits 0.053 mas below the preceding one within the bursts
  (p = 0.001), and −0.031 ± 0.012 mas in the full fit. The following FoV is also noisier (0.107 against
  0.065 mas).
- The FoV is bit 15 of `transit_id`, which agrees with a timing-based assignment for all 144 paired transits.

**Effect on the orbit** (fast linear fits with the chromatic quadratic):

| Model | i | α | Floors P / F |
|---|---|---|---|
| Baseline (one floor) | 69.5 (+2.0/−2.1)° | 0.487 | 0.090 / 0.090 |
| + floor per FoV | 68.6 (+1.8/−2.0)° | 0.487 | 0.067 / 0.113 |
| + FoV offset | 68.4 (+1.9/−1.9)° | 0.489 | 0.067 / 0.109 |
| + chromatic terms per FoV | 68.2 (+1.9/−2.0)° | 0.490 | 0.068 / 0.110 |

The full joint MCMC with the FoV offset and floors gives i = 67.6 ± 1.9° (the new baseline), against 69.0° without
them; log posterior improves by 7.7 for 2 parameters.

## 3. Hot-component fraction of the G-band light from epoch XP spectra

Script: `scripts/xp_hotfrac.py`; figures in `figures/xp_*`.

**Method.**
- Each epoch's BP and RP spectrum goes onto a common pseudo-wavelength grid and is divided by the same transit's G flux.
- Templates are G-normalised medians of epoch XP spectra of comparison stars within 4° of T CrB, chosen from DR4 ApXp (`scripts/fetch_templates.py`): 9 M giants (3430–3820 K) and the only 2 A stars in range (8500 and 9800 K).
- Each epoch is fitted as a non-negative mix of templates, so the coefficients are G-band flux fractions.
- **Closure test:** giant + hot = 1.001 (16–84%: 0.977–1.021). This is a non-trivial check of the normalisation.
- 8 transits whose G flux disagrees with their own XP flux were clipped (failed epoch photometry; one has G off by 2 mag).

**Result: f_hot = 12.3% flux-weighted** (epoch median 11.9%; 16–84% 9.3–15.1%). By year:

| Year | 2014 | 2015 | 2016 | 2017 | 2018 | 2019 |
|---|---|---|---|---|---|---|
| f_hot (median) | 7.0% | 8.8% | 14.9% | 14.4% | 11.6% | 10.6% |
| N | 7 | 30 | 51 | 30 | 28 | 50 |

- The time dependence follows the super-active state, which peaked in 2016.
- Per transit, f_hot correlates with G (ρ = −0.57, p = 5×10⁻¹⁸).

**Systematics (giant template choice):**
- Every giant template that fits well (closure within 1%, unmodelled flux under 1%) gives 11.6–14.4%: the 3430–3520 K giants singly, the best mixture, and floors of 1% or 5%.
- The 3800 K giants leave 16–20% of the flux unmodelled and close at only 0.87–0.90, so they are rejected. This also implies T CrB's giant is cool, M4 III-like.
- **Adopted: f_hot = 12.5 ± 1.5% (systematic).**

**Known misfit.** Hα emission at the blue edge of RP (+17%), and the hot component is bluer than an A star at the blue end of BP (+30–50%). Both regions carry little flux; the photon-weighted unmodelled fraction is −0.1% (16–84%: −1.0% to +0.9%).

**Comparison with Schaefer 2023,** who says the giant dominates redward of B "by orders of magnitude": in Gaia's G band the hot component supplies 7–15% of the light, which is consistent with Munari+25.

## 3b. Forward-modelled hot component with free reddening (in progress, 3 Dec 2026)

Scripts: `scripts/xpfwd.py`, `scripts/xp_fwdfit.py`; results in `results/xp_hotfrac_fwd*.json|csv`.

**Forward model.**
- GaiaXPy's DR4 simulator and `convert` are linear, so they are tabulated once as a response matrix: 901
  unit spectra on a 1-nm grid from 300 to 1200 nm.
- The matrix reproduces a direct simulation to 4×10⁻⁶.
- Round trip on T CrB's calibrated mean spectrum: median ratio 1.00 (BP and RP).

**Hot component.** Physical spectra, all reddened with CCM89 + O'Donnell (R_V = 3.1) and forward-modelled:
- a Planck continuum, T on a grid from 5000 to 50000 K;
- a hydrogen nebular continuum at 10⁴ K;
- emission-line groups: Hα; Hβ and higher Balmer lines at Case B ratios; He I; He II 468.6; O I.

**G-band normalisation.**
- Uses an approximate G passband: the sum of the BP and RP responses, times a fitted wavelength tilt.
- The tilt makes catalogue G flux / synthetic G flux constant to 2% rms over 12 stars with BP−RP 0.05–3.0.
  Before the tilt, the A stars were off by 25–30%.
- Interim; to be replaced by the official G passband.

**Giant.** The empirical epoch-XP templates, dereddened by their GSP-Phot A0 and reddened by T CrB's E(B−V),
pixel by pixel.

**Results.**
- The fit is much better than with the A-star templates: χ² per pixel 7.3, against 38 before.
- But f_hot is degenerate with the hot-continuum temperature, and the reddening trades off against both:

| T_hot | 5000 | 6500 | 8000 | 10000 | 13000 | 17000 | 22000 | 30000 | 50000 K |
|---|---|---|---|---|---|---|---|---|---|
| f_hot at E(B−V) = 0.00 | 0.27 | 0.22 | 0.19 | 0.16 | 0.14 | 0.13 | 0.12 | 0.12 | 0.11 |
| f_hot at E(B−V) = 0.06 | 0.31 | 0.25 | 0.22 | 0.19 | 0.17 | 0.16 | 0.16 | 0.15 | 0.15 |

- Global minimum: E(B−V) = 0.02, T = 50000 K (grid edge), f_hot = 10.6%.
- The χ² surface is rough, because the giant mixture switches between templates from one grid point to the
  next. So neither E(B−V) nor T_hot is reliably determined yet.
- Cool continua (≤ 10⁴ K) take over part of the giant's light (as a cool outer disc would) and give f_hot of
  20–30%. The astrometry excludes that: (1−f_d)·a = 0.090 ± 0.025 AU implies f_hot ≈ 0.10 ± 0.03 for the
  literature masses.

**Still needed:**
1. Giant spectra with known intrinsic SEDs and Teff, so reddening is measured absolutely and Teff becomes a
   continuous parameter. XSL DR3 is at CDS, which was down on 3 Dec; ESO only has the DR2 per-arm spectra.
2. A physical disc continuum instead of a single Planck function.
3. Possibly a joint fit with the astrometric constraint on f_hot.

## 3c. Disc continuum, external reddening and RVS veiling (3 Dec 2026)

**Steady-state disc.** The Planck continuum is replaced by an optically thick steady-state disc (`xpfwd.disc`):
- T(x) = T*·x^(−3/4)(1 − x^(−1/2))^(1/4), with T* = 6×10⁵ K, which is what M ≈ 1.3 M☉ and Ṁ ≈ 6×10⁻⁸ M☉/yr give.
- The disc is integrated out to the radius where T = T_out, so T_out is its only shape parameter.
- Even with T_out = 3000 K the disc is bluer than an 8000 K blackbody, so it can't take over the giant's light.

**Results.** f_hot now hardly depends on T_out: ±1.5% across 2000–15000 K at fixed reddening. What remains is the
reddening: f_hot ≈ 0.135 + 0.5·E(B−V).

| Disc fit | E(B−V) | f_hot (G) | χ² per pixel |
|---|---|---|---|
| Fixed giant mixture (smooth surface) | best 0.04 (T_out at the 2000 K edge) | 16.0% | 8.2 |
| Mixture re-optimised per grid point (rough surface) | best 0.00 | 13.3% | 7.25 |
| E(B−V) fixed at the extinction-map value | 0.09 | 19.3% | – |

**Giant parameters for priors.**
- Gaia GSP-Spec (RVS, calibrated): Teff 3422 K, log g 1.15, [M/H] −0.04 (quality flags poor).
- Gaia FLAME: Teff 3630 K, log g 0.82.
- Hinkle+25 Table 4: M4.1 III, 3500 ± 100 K, [Fe/H] +0.35.
- The best-fitting templates (3463 and 3517 K) agree.

**External reddening.** The DR4 total-extinction map (`TotalGalacticExtinctionMapOpt`, level 9) gives
A₀ = 0.294 ± 0.018 mag toward T CrB, i.e. E(B−V) ≈ 0.095. T CrB is about 0.7 kpc above the plane, so this is
close to its own reddening.

**RVS veiling.** Script inline (lost; redone in `scripts/rvs_veiling.py`, see the new XP baseline section). The original per-epoch depth scales are superseded.
- Line depths in the 87 epoch RVS spectra, measured against the median rest-frame spectrum, anti-correlate
  with the XP hot fraction: ρ = −0.85, p = 10⁻²⁴. They are shallowest in 2016 (0.92) and deepest in 2014 (1.23).
- **Ca II triplet:** cores and wings change 2.5–3.3× more than dilution allows. They are filled in by Ca II
  emission that strengthens with the hot component, so they are excluded.
- **Other lines** behave like dilution. Fitting depth ∝ (1 − f₈₆₀) against each decomposition's predicted
  f₈₆₀ tests its red-band hot light:

| Decomposition | f_hot (G) | Predicted f₈₆₀ | RVS ÷ prediction |
|---|---|---|---|
| Empirical (A-star templates) | 12.0% | 2.8% | 2.16 (+0.32/−0.37), ruled out at about 3σ |
| Disc, fixed mixture | 16.0% | 4.3% | 0.95 (+0.26/−0.24) |
| Disc, E(B−V) = 0.09 | 19.3% | 5.2% | 0.91 (+0.21/−0.18) |

**Official G passband (3 Dec, later).** The interim tilted passband is replaced by the official Gaia DR4 v3.5
G passband (ESA/Gaia DPAC; Montegriffo et al. 2026), from
https://www.cosmos.esa.int/web/gaia/dr4-passbands and stored in `data/passbands/`.
- With no fitting at all, the G flux scale is consistent to 2.7% rms across BP−RP 0.05–3.0: giants within 3%,
  the two A stars at +0.7% and +8%.
- Disc decompositions with it: fixed mixture 15.3% (was 16.0%); E(B−V) = 0.09 18.6% (was 19.3%); per-point
  mixture 12.7% (was 13.3%).
- The RVS test is unchanged (it works in data space).

**Literature reddening toward T CrB** (gathered 3 Dec; secondary citations marked):

| Method | E(B−V) | Source |
|---|---|---|
| IUE UV spectra | 0.15 | Cassatella et al. 1982, via Stanishev+04 and Munari+25 (method not checked in the original); adopted by Selvelli+92 |
| Photometry | 0.1 ± 0.1 | Schaefer 2010, via Hinkle+25 |
| GALEX | 0.065 | Schaefer 2023b, via Hinkle+25 |
| (not checked) | 0.07 | Nikolov 2022, via Munari+25 |
| Interstellar Na I D components (R ≈ 78000) | 0.075 | Munari+25 |
| Bayestar 3D dust map | 0.08 | Green+19, via Hinkle+25 |
| SFD/DUST total column (an upper limit, since T CrB lies inside it) | 0.056 (S&F11); A_V 0.18–0.21 | Munari+25; Hinkle+25 |
| Gaia DR4 total-extinction map | 0.095 (A₀ = 0.294 ± 0.018) | this work |

Paper Table 1 (Section 5) carries this list, checked against the primary sources where we have them:
- Schaefer 2023 (MNRAS 524, 3146; 2303.04933) adopts E(B−V) = 0.065 "from Galex"; Hinkle+25 call this paper "2023b".
- Feast & Glass 1974 (MNRAS 167, 81) give A_V = 0.2, i.e. E(B−V) ≈ 0.06 (via Hinkle+25).
- Cassatella et al. 1982 (ESA SP-176, 229), Nikolov 2022 (New A 97, 101859) and Schlafly & Finkbeiner 2011
  (ApJ 737, 103) come from the reference list of Munari+25. Nikolov's method is not checked.

Most estimates fall at 0.06–0.08. The IUE value is the high outlier, and IUE's sensitivity near 2200 Å is low
(Stanishev+04). Taken together, E(B−V) = 0 is excluded and E(B−V) ≈ 0.07 ± 0.02 is a reasonable prior. With the
disc model that gives f_hot ≈ 16–17% in G (fixed mixture). Reddening alone therefore cannot bring the spectra
down to the astrometric ≈ 10%, which makes the lever-arm explanation (1) or residual astrometric systematics (2)
more important.

**UV reddening from HST/STIS (this work, 3 Dec).** Script `scripts/uv_reddening.py`; data in `data/hst/`; figure
`figures/uv_bump.png`.

*Data.* HST programme 16486 (MAST PI K. Mukai), STIS E140M + E230M, taken in the super-active state. We used the
STScI coadds of visit 02 (2022-03-11, FUV+NUV) and visit 52 (2022-09-09, NUV).
- Visit 01 (2021-08) failed.
- The visit 51 NUV flux is about 50× too low (target offset, as Luna et al. 2026 note), so it is excluded.
- Luna et al. 2026 (A&A 707, A102) used these spectra but *assumed* E(B−V) = 0.06. Nobody has yet fitted the
  bump in them.

*Method.*
- Continuum: a lower envelope (10th or 25th percentile) in 20–30 Å bins, with the UV emission lines and the Fe II
  complexes masked.
- Model: a power law (or curved power law) times CCM89 extinction (R_V = 3.1, including the far-UV term).
- 48 variants in total.

*Results.*
- Fits that include the FUV (1250–3100 Å) are poor (reduced χ² 9–13) and give E ≈ 0.00–0.03. The FUV continuum is
  not a power law (two-photon emission, Balmer continuum, disc), so these are discarded.
- Fits over the bump region (1600–3100 or 1700–2900 Å, reduced χ² 1.7–3.3) give E(B−V) = 0.065–0.13, median
  0.077 (16–84%: 0.067–0.094). The statistical error per fit is 0.01–0.02.
- Visit 02 gives 0.090 ± 0.010 and visit 52 gives 0.068 ± 0.009 (power law, 25th percentile).

**Adopted: E(B−V) = 0.08 ± 0.02.** E(B−V) = 0 is clearly excluded. It agrees with Na I D (0.075), Bayestar (0.08)
and the DR4 map (0.095), and puts Cassatella's IUE value of 0.15 near the top of the allowed range.

*Disc decomposition at this reddening* (fixed giant mixture):

| E(B−V) | f_hot (G) | f₈₆₀ |
|---|---|---|
| 0.06 | 17.4% | 4.5% |
| **0.08** | **18.2%** | **5.0%** |
| 0.10 | 19.0% | 5.4% |

By year at 0.08: 11% (2014), 13% (2015), 22% (2016), 20% (2017), 18% (2018), 16% (2019).
The RVS veiling is consistent (ratio about 0.9 ± 0.2). So reddening cannot reconcile the spectra with the
astrometric ≈ 10%.

**Tension with the astrometry.** The spectra now favour f_hot ≈ 15–19% in G, but the photocentre shortfall gives
f_hot ≈ 10 ± 3% for the literature masses. If f_hot = 0.18, then a = (1−f_d)·a / f_hot = 0.50 AU and
M_tot ≈ 0.3 M☉, which is implausible. Possible explanations:
1. Not all "hot" light sits at the white dwarf. Nebular continuum and Balmer emission from the ionised wind, or
   light from the irradiated giant, would shorten the effective lever arm.
2. Residual astrometric systematics in α (chromatic or field-of-view terms).
3. Giant-template reddening. The templates' own GSP-Phot extinctions are unreliable; XSL spectra with known
   intrinsic SEDs will fix this.

## 4. Putting it together

**Consistency of astrometry and XP.** With the XP hot fraction, the photocentre shortfall gives the binary separation, a = (1−f_d)·a / f_hot:

| Astrometric model | a [AU] | M_tot = a³/P² [M☉] | Verdict |
|---|---|---|---|
| No chromatic term | 1.50 (+0.51/−0.42) | 8.7 (+12/−5.4) | Unphysical |
| Chromatic (quadratic) + XP f_d(t) | 0.77 (+0.26/−0.22) | 1.2 (+1.6/−0.8) | Consistent with the literature 2.06–2.28 |

So the XP measurement independently prefers the chromatically corrected orbit. Literature masses predict (1−f_d)·a = 0.114–0.118 ± 0.014 AU; the measured value is 0.095 ± 0.027.

**Masses at i = 69.0 (+2.0/−2.2)°.** Gaia gives f(m) = 0.3345 ± 0.0036 and f/sin³i = 0.411 (+0.020/−0.016).

| Assumed M_RG [M☉] | M_WD [M☉] |
|---|---|
| 0.69 (Hinkle+25) | 1.094 (+0.028/−0.024) |
| 0.93 (Munari+25) | 1.250 (+0.031/−0.026) |
| 1.12 (Stanishev+04) | 1.364 (+0.035/−0.029) |
| **Needed for M_WD = 1.37** | **M_RG = 1.13 ± 0.05** |

The geometric inclination is 14° above Hinkle+25's 55° and in tension with their M_WD = 1.37 / M_RG = 0.69 pair. Without the chromatic correction (i = 61°), M_WD = 1.23 for M_RG = 0.69.

## Caveats and what still needs doing

1. ~~**The inclination depends on the chromatic model.**~~ Done (§2a). The control-star and injection tests show the chromatic correction is needed and unbiased, and phase-locked chromatic terms don't change i. Remaining checks: other chromatic parametrisations, e.g. Δν driven by per-transit BP−RP where it exists (116 of 202 transits), and a second set of red (BP−RP > 2.5) control stars to pin down the instrumental part.
2. **Check the Ω sign convention** against Halbwachs+23.
3. **Better hot template:** derive it from T CrB's own high-minus-low-state difference spectrum, or add Balmer-continuum and Hα components, to remove the blue-BP misfit. Then propagate the per-transit f_hot uncertainty into the joint fit.
4. **Fit M_RG and M_WD directly** with the physical parametrisation, using priors on R_RG (Roche-lobe filling) and v sin i (Hinkle's 8.7 against Munari's 4.75 km/s).
5. ~~**i ≈ 69° is close to the eclipse limits**~~ Done: see "Eclipse geometry" below. WD uneclipsed; tension with the Munari+25 hot-spot limit unless the disc is ≲ 40 R☉.
6. ~~The parallax has no zero-point correction yet.~~ Done: DR4 tentative parallax bias Z = −0.0558 mas applied (baseline table).

## Eclipse geometry at the Gaia inclination

`scripts/eclipse_geometry.py` → `results/eclipse_geometry.json`. Roche-lobe-filling giant (ray tracing through the
Roche potential), M_WD from f(m)/sin³i at i = 67.6°, conjunction ±0.1 in phase.

| M_RG | M_WD | q | a [R☉] | R_L [R☉] | WD eclipsed if i ≥ (Roche / sphere R = 63.5) | rim never eclipsed if i ≤ (r_d = 20 / 40 / 58 R☉) | disc area hidden at i = 67.6 (r_d = 40 / 58) |
|---|---|---|---|---|---|---|---|
| 0.69 | 1.11 | 0.62 | 191 | 64.7 | 71.4 / 70.6 | 69.1 / 66.0 / 62.3 | 4% / 10% |
| 0.93 | 1.27 | 0.73 | 204 | 72.0 | 70.6 / 71.9 | 68.3 / 65.4 / 61.9 | 8% / 14% |
| 1.12 | 1.39 | 0.81 | 213 | 76.9 | 70.1 / 72.7 | 67.8 / 65.0 / 61.6 | 11% / 17% |

- The WD (and the UV-bright inner disc) is not eclipsed: Gaia i is 1.3–2.0σ below the limit. This matches Stanishev+04 (≈ 70° for q = 0.82).
- Munari+25: hot spot on a 58 R☉ disc rim is never eclipsed → i ≤ 61.5° (reproduced: 61.6–62.3°). That is 3.2σ below the Gaia i.
  It is removed if the disc is ≲ 40 R☉ (limits 65–66°) or the hot spot is elsewhere.
- DR4 XP (corrected 5 Dec; the first version used Hinkle+25's T_conj, which is the conjunction with the giant
  *behind*, see "Phase convention" below). Within ±0.04 of the conjunction with the giant in front there are four
  visits (2016.07, 2017.31, 2017.94, 2019.18), with disc G fluxes 0.72–1.00 × the ±60-d running median. The three
  visits near the opposite conjunction (2016.41, 2017.03, 2019.50), where no eclipse is possible, show 0.58–1.00.
  Intrinsic scatter elsewhere is 0.89–1.11 (16–84%). There is no usable eclipse test.

## Phase convention and Hinkle+25's T_conj (5 Dec 2026)

Hinkle+25 call T_conj = 2455029.0 "a conjunction with the RG in front", but their RV model is
RV = γ − K sin(2π(t − T_conj)/P). At T_conj the velocity therefore falls through γ, which puts the giant at its
farthest point, behind the WD. Their T_conj is also 0.25 P after their maximum-velocity epoch T0 = 2455427.51,
although the text says 0.75. Our fit agrees with this: the giant is in front at ω + M = 270°, i.e.
T_conj(front) = 2455370.62 ± 0.14 (BJD, TCB), which is 0.501 cycles from Hinkle's T_conj.
- fig_rv.py and fig_rvs.py now put phase 0 at the giant in front (Hinkle T_conj − P/2). The RV curve rises through γ
  at phase 0.
- The paper explains this in a footnote in Section 3. eclipse_geometry.py was unaffected: its lines of sight are
  defined geometrically.

## Parameter table (5 Dec 2026)

`scripts/tab_params.py` → `overleaf/tab_params.tex` (paper Table 1), prompted by an Overleaf comment. The linear
parameters are drawn from their conditional posteriors over 5000 chain samples.
- Proper motions: μα* = −4.398 ± 0.006, μδ = 12.070 ± 0.009 mas/yr. The catalogue has μα* = −4.444 ± 0.005, a
  0.046 ± 0.008 mas/yr (6σ) difference, so the single-star solution absorbs part of the orbit into the proper motion
  as well as the parallax.
- Chromatic coefficients: c0, c1, c2 = 0.2 ± 6.7, 19.3 ± 2.0, 14.0 ± 1.8 (10⁻³ μm⁻¹ yr⁻ᵏ).

Appendix B tables (control stars, injection–recovery) are generated from `results/chrom_tests.json` and
`results/chrom_injection.csv` by `scripts/tab_chrom_tests.py` → `overleaf/tab_controls.tex`, `overleaf/tab_injection.tex`.

## CCD selection: does the AGIS `used_by_agis_al` filter bias the orbit? (5 Dec 2026)

Prompted by Yue Zhao's Overleaf comment. Script `scripts/ccd_selection_test.py` → `results/ccd_selection_test.json`.
Baseline model (fixP_chrom2_fdxp_fov), 48 walkers × 4000 steps for each CCD selection.

What AGIS dropped: 28 of 230 transits entirely (no CCD used). Within the 202 kept transits it used every valid AF
CCD except 2 (the unused slot is the sky mapper). Of the 28 rejected transits, 15 have no centroids at all
(transit_proc_flags = −24016). Of the 13 with data, two are broken: one has 2 CCDs with ~7 mas errors (919 mas
off the model), the other has 0.5 mas errors (7 mas off). These two wreck a fit that includes them, so "all_clean"
keeps transits with ≥ 5 valid CCDs and median centroid error < 0.3 mas (a data-quality cut, not a residual cut).

| Selection | Transits | CCDs | α [mas] | i [°] | Ω [°] | ϖ (uncorrected) [mas] |
|---|---|---|---|---|---|---|
| AGIS-used CCDs (baseline) | 202 | 1783 | 0.481 ± 0.020 | 67.6 (+1.9/−2.0) | 354.8 ± 1.3 | 1.050 ± 0.019 |
| All valid AF CCDs, same transits | 202 | 1785 | 0.477 ± 0.019 | 67.5 (+1.9/−2.1) | 354.9 ± 1.3 | 1.053 ± 0.019 |
| + 11 AGIS-rejected transits (quality cut) | 213 | 1881 | 0.480 ± 0.019 | 67.5 (+1.8/−2.0) | 355.3 ± 1.4 | 1.058 ± 0.019 |

The 11 added transits fit the baseline model well (|z| < 1.9), except one from 2014.71 at z = 3.3.
**Conclusion: the AGIS selection does not bias the orbit.** Shifts are ≤ 0.1° in i, ≤ 0.004 mas in α and
≤ 0.008 mas (0.4σ) in ϖ. We keep the AGIS selection as the baseline.

## Control analysis: EG And (5 Dec 2026)

Same pipeline as T CrB (`joint_fit.Model`, DR4 epoch astrometry plus DR4 epoch RVS RVs) applied to EG And
(Gaia 369176289048301312, G = 6.34). EG And is a symbiotic M giant + WD with P ≈ 482.5 d and published ground-based
orbits, and DR4 has its own astrometry-only orbit for it (NssTwoBodyOrbit, solution_type Orbital).
Script `scripts/control_egand.py` → `results/control_egand.json`; data in `data/control_egand/`.
Data: 68 transits (599 AGIS-used CCDs out of 103 transits) and 46 valid RVs (median error 0.15 km/s).

Two T CrB-specific settings had to be generalised first:
- `joint_fit.Model` had a hard-coded flat prior 220 < P < 235 d for free periods. It is now `P_range` (default
  unchanged), so no T CrB result changes.
- `best_fit` starts from T CrB's values. The control script uses its own start (P = 482.57, K = 7.3, γ = −95) and
  scans Ω over 0–360°.

The first attempt was confined by the period prior and converged to P = 231 d. A periodogram of the RVs alone peaks
at 481 d with power 0.98.

| Quantity | This pipeline (chrom2 + FoV, P fixed) | P free | DR4 Orbital (astrometry only) | Literature |
|---|---|---|---|---|
| P [d] | 482.57 (fixed) | 480.5 ± 1.3 | 482.4 ± 1.8 | 482.57 ± 0.53 (Fekel+00); 482.5 ± 1.3 (KG16 all); 483.3 ± 1.6 (KG16 SAO) |
| K [km/s] | 7.81 ± 0.18 | 7.86 ± 0.18 | – | 7.30 ± 0.13 (KG16 all); 7.34 ± 0.07 (KG16 SAO); 7.32 ± 0.27 (Fekel+00 all); **near-IR only:** 7.7 ± 0.3 (Fekel+00 KPNO), 7.66 ± 0.22 (KG16 refit of KPNO) |
| γ [km/s] | −95.69 ± 0.13 | −95.66 ± 0.13 | – | −94.74 to −95.18 |
| T_conj, giant in front [BJD] | 2456957.5 ± 1.5 | 2456961.9 ± 3.0 | – | Fekel+00 ephemeris → 2456956.6 ± 7.3; KG16 "all" → 2456963.1 ± 18 |
| α [mas] | 0.568 ± 0.027 | 0.572 ± 0.027 | 0.555 ± 0.018 | – |
| i [deg] | 72.4 ± 2.9 | 72.7 ± 2.9 | 69.8 ± 1.7 | ≳ 70, ≈ 80 (UV eclipses / Rayleigh scattering; Vogel et al. 1992, as quoted) |
| Ω [deg] | 96.5 ± 2.1 | 96.8 ± 2.1 | 99.8 ± 2.0 (mod 180) | – |
| ϖ [mas] (uncorrected) | 1.643 ± 0.022 | 1.640 ± 0.022 | 1.632 ± 0.014 | DR3 single-star 1.645 ± 0.034 |
| noise floors P / F [mas]; RV jitter [km/s] | 0.051 / 0.128; 0.81 | 0.049 / 0.130; 0.80 | DR4 jitter 0.031 per CCD | – |

Without the systematics terms: i = 76.1 ± 3.2°, α = 0.560 ± 0.031 mas, single floor 0.105 mas. Chromatic terms
alone change nothing (EG And's colour did not change much); the FoV terms lower i by 3.7°, as for T CrB (1.4°).

Assessment:
- α, i, Ω and ϖ agree with the independent DR4 astrometry-only solution to within about 1σ of our errors. The
  RV-resolved Ω matches theirs modulo 180°.
- P (when free), γ and the conjunction epoch agree with the literature. The conjunction epoch agrees with
  Fekel's ephemeris to 0.9 d.
- The inclination agrees with the UV-eclipse constraint.
- K is 2.3σ above the combined optical solutions but agrees with the near-IR-only solutions. Gaia's RVs are
  near-IR too (Ca II triplet region), so the published K values may depend on wavelength.
- DR4's errors are smaller than ours mainly because its fit uses the CCD-level data with only a 0.031 mas per-CCD
  jitter (420 of 604 CCDs kept), whereas EG And's transits scatter by 0.05–0.13 mas, which is correlated within a
  transit and does not average down over CCDs. Our per-transit floors absorb this; DR4's errors are probably
  somewhat optimistic for this star.

## Giant-template cross-check with XSL (5 Dec 2026)

`scripts/xsl_merge.py` (data in `data/xsl/`; the raw ESO FITS files are not tracked) and
`xp_fwdfit.py --giant-xsl <ids>`. XSL DR2 spectra come from the ESO archive (Phase 3 collection XSL;
Gonneau et al. 2020). The slit-loss-corrected DR3 versions are at CDS, which was down.
- Only two nearby, essentially unreddened field giants in XSL are suitable: C01 Cen (X0332, M3/4 III) and
  ν Vir (X0335, M1 III). The other M giants are LPVs or bulge/MC stars. No other XSL star within 500 pc has a Gaia
  T_eff of 3300–3800 K.
- The '_nlc' spectra come out 0.36 (C01 Cen) and 0.45 (ν Vir) mag too blue in synthetic BP−RP. They were corrected
  with a scale and a tilt, exp(a + b ln(λ/600 nm)), fitted to Gaia DR3 G, BP and RP.
- Forward fit at the baseline settings (disc model, E(B−V) = 0.08, fixed mixture):

| Giant template | χ²/pixel | f_hot (G, flux-weighted) | f₈₆₀ |
|---|---|---|---|
| Baseline (empirical Gaia XP giant 1220138880957883520, dereddened by its GSP-Phot E = 0.155) | 10.5 | 18.2% | 0.050 |
| C01 Cen (XSL, colour-corrected) | 12.6 | 12.0% | 0.052 |
| ν Vir (XSL, colour-corrected; too warm) | 87.6 | (fails) | 0.35 |

C01 Cen fits worse than the baseline but gives a 6-point lower f_hot, with the same red-band hot light, so the RVS
veiling test cannot distinguish the two. The template dependence of f_hot may therefore be larger than the
reddening range (17.4–19.0% for E = 0.06–0.10). This is relevant to the lever arm: f_hot = 12% would make the
photocentre shortfall consistent with all the hot light at the WD. Unresolved; the paper wording is pending.

## New XP baseline: fitted giant colour, phenomenological disc (5 Dec 2026)

Scripts: `giant_family.py` (template family) and `xp_physfit.py` (`--disc-mode free`: new baseline;
`--disc-mode physical`: viscous-disc test).

**Giant family.** 52 luminous giants (M_G < 1), spectral types M0–M6, BP−RP 1.97–3.08:
- selection: d < 333 pc, |b| > 25°, 5.5 < G < 11.5, RUWE < 1.4; Gaia-flagged variables and Miras excluded;
- spectra: DR4 XP mean spectra, calibrated with GaiaXPy;
- model: log F_λ fitted as a quadratic in DR4 BP−RP (c) at each wavelength; rms about the family 4% (5% at 400–500 nm).

Gaia DR3 GSP-Spec has essentially no T_eff < 3700 K giants, and GSP-Phot labels are unusable for these stars
(A₀ ≈ 2 at high latitude). So T_eff labels come from SIMBAD spectral types (Ridgway et al. 1980 scale):
T_eff = −438 c + 4784 K for c ≥ 2.4 (scatter 107 K). A T_eff prior of 3460 ± 100 K maps to c ≈ 3.02 ± 0.23.

**Fit** (global c and disc shape T_out; per-epoch NNLS amplitudes; E(B−V) = 0.08):
- giant: c = 2.725 (T_eff ≈ 3590 K), sharply preferred; the prior has no effect. Forcing the giant cooler or warmer
  (χ²/pix 11.6–11.7 against 10.33 at the best fit) gives:
  - c = 2.85 (3536 K): f_hot = 18.7%;
  - c = 2.575 (3656 K): f_hot = 11.6% (disc switches to T_out = 15 000 K).

  The colour, not the T_eff calibration, sets f_hot. Adopted: f_hot ≈ 17% (systematic range ~15–18%).
- **f_hot = 16.9%** (flux-weighted); E(B−V) = 0.06/0.10 gives 16.6%/17.6%;
- components: disc 12.5%, nebular 1.2%, lines 2.8%; T_out = 2000 K; closure 1.00 (0.98–1.02);
- by year: 9% (2014), 21% (2016), 15% (2019);
- f₈₆₀ = 4.5%;
- χ²/pix 10.33 (old baseline 10.5).

**RVS veiling, redone as a script** (`scripts/rvs_veiling.py`, 5 Dec 2026). The 3 Dec measurement was made inline
and its code was lost, so it has been rewritten from scratch.

*Method.* Each epoch spectrum is shifted to the giant's rest frame (its own RV; the orbit for the 2 epochs without
one) and fitted as F = p0 + p1(λ − 858) + p2·D, with D = 1 − the median rest-frame spectrum. The fit uses pixels
with D > 0.03, masking Ca II (±1 nm) and P14/P17/N I (±0.3 nm). The depth scale is s = −p2/p0. Then
s_k = A(1 − β f_k) is fitted with A free and an intrinsic scatter (τ ≈ 0.03) added so that χ²/dof = 1, with a
bootstrap over the 83 epochs that also have XP. f_k is the decomposition's featureless hot continuum (disc +
nebular) over the true SED in 846–870 nm; for the old decompositions only the instrument-space f_860 exists.
Outputs: `results/rvs_veiling.json`, `results/rvs_veiling.csv` (per epoch), and variants `rvs_veiling_<tag>.json`.

| Decomposition | f_hot (G) | mean f_RVS | β (observed/predicted) | β corrected for noise in f |
|---|---|---|---|---|
| **New baseline (fam_free_E0.08)** | 16.7% | 4.7% | **1.36 +0.17/−0.18** | ≤ 1.53 |
| same, E(B−V) = 0.06 / 0.10 | 16.4 / 17.4% | 4.5 / 5.0% | 1.44 / 1.29 | |
| giant forced to 3490 K | 18.5% | 4.8% | 1.35 | |
| giant forced to 3690 K | 11.4% | 2.1% | 2.84 +0.40/−0.45 | |
| disc, fixed mixture (3 Dec) | 17.9% | 4.9% (instr.) | 0.91 +0.22/−0.16 | ≤ 1.39 |
| empirical A-star templates | 11.9% | 3.0% (instr.) | 2.14 +0.31/−0.32 | ≤ 2.38 |

- The old numbers are reproduced: 0.91 against 0.95, and 2.14 against 2.16.
- **Line-mask variants (new baseline):**
  - all pixels (D > 0): 1.44;
  - strong lines only (D > 0.10, 32 pixels): 1.54 ± 0.34;
  - Ca II windows ±0.6 / ±1.5 nm: 1.32 / 1.31;
  - P14/N I not masked: 1.72, because emission fills those lines too;
  - instrument-space f_860 in place of the SED fraction: 1.27.
- **Ca II alone:** β = 6.1. Ca II varies about 4.5× more than the other lines; it is clearly filled in by emission.
  With Ca II included, s tracks f_hot(G) with ρ = −0.89 (p = 10⁻²⁸). This is where the old "ρ = −0.85" came from.
  The non-Ca lines alone give ρ = −0.48 (p = 4 × 10⁻⁶).
- **Noise.**
  - Depth scales of transit pairs 4 h apart differ by 0.032 rms per epoch, against a formal error of 0.014. Most
    of the scatter in s is measurement noise (normalisation).
  - Pair noise in f is 0.004 for the new baseline (signal 0.011) but 0.010 for the old fixed-mixture disc
    (signal 0.013).
  - This noise attenuates the slope, so the old 0.91 was biased low. Corrected for the attenuation, it is ≤ 1.4,
    like the new baseline. The correction is an upper limit, because the pairs also contain real flickering.
- **No orbital-phase dependence** in the residuals (amplitude 0.004).
- **Coarse binning is not a valid check.** Season bins with ≥ 3 epochs gave β ≈ 1.0. They drop the single
  low-f epochs of 2014–15, which carry most of the leverage.

**Conclusion.** The RVS lines vary 1.4 ± 0.2 times more than the new baseline predicts (1.3–1.5 across masks and
reddening; 2σ above unity). The 860-nm hot light is if anything slightly underpredicted. Decompositions with less
red hot light (A-star templates, giant at 3690 K) are strongly disfavoured (β ≈ 2.1–2.8). The earlier statement
"≈ 1.0 ± 0.2" in the paper was a rescaled guess and has been replaced.

**Can a redder hot continuum absorb the 860-nm excess?** (5 Dec 2026)

`xp_physfit.py` gained two free-mode options:
- `--tgrid`: the T_out grid;
- `--extra-bb T`: an extra featureless blackbody with a free amplitude per epoch.

It now also writes `f_rvs_sed`, the featureless hot fraction of the true SED in 846–870 nm. Variants are tagged
`red_*` (logs `logs/xp_red_*.log`). The veiling fits for them are in `results/rvs_veiling_redtest.json`.

| Variant (E(B−V) = 0.08, giant colour free) | giant T_eff | T_out | χ²/pix | f_hot (G) | f_RVS | β (RVS) |
|---|---|---|---|---|---|---|
| baseline (T* = 6×10⁵ K) | 3590 | 2000 | 10.33 | 16.9% | 4.5% | 1.36 ± 0.18 |
| T_out grid down to 800 K | 3590 | 800 | 10.33 | 16.9% | 4.5% | 1.36 |
| disc T* = 1×10⁵ K | 3580 | 2000 | 10.22 | 18.0% | 5.1% | 1.21 ± 0.16 |
| **disc T* = 5×10⁴ K** | 3569 | 2000 | 10.09 | **19.7%** | 6.5% | **1.03 ± 0.13** |
| disc T* = 3×10⁴ K | 3547 | 2000 | 10.00 | 22.8% | 8.2% | 0.80 ± 0.10 |
| disc T* = 2×10⁴ K | 3558 | 10000 | 10.09 | 19.8% | 5.8% | 1.17 ± 0.15 |
| + blackbody 2500 K | 3590 | 3000 | 10.22 | 21.8% | 10.3% | −0.14 ± 0.05 |
| + blackbody 3000 K | 3536 | 3000 | 9.49 | 32.5% | 19.7% | −0.03 ± 0.04 |
| + blackbody 4000 K | 3470 | 4000 | 8.71 | 34.6% | 18.2% | 0.02 ± 0.08 |
| + blackbody 5000 K | 3492 | 15000 | 8.74 | 29.4% | 12.8% | 0.16 ± 0.12 |

(f_hot is flux-weighted, as in the XP JSONs. The f_hot(G) quoted by `rvs_veiling.py` is the median over the 83
matched epochs, so it differs slightly.)

- **A cooler disc edge does nothing.** Below 2000 K, the disc's outer parts add negligible light.
- **An extra cool featureless component is excluded by the RVS spectra.**
  - It improves the XP fit a lot (χ²/pix 10.3 → 8.7) and doubles f_hot(G) to 30–35%, with the giant moving
    redder (3470–3540 K, still within the prior).
  - Its fitted amplitude varies strongly between epochs (std 6–11% of G), but the RVS line depths do not follow
    it at all (β ≈ 0, ρ ≈ 0; β = 1 is excluded at > 5σ).
  - It is therefore soaking up giant-template mismatch, not real veiling light.
  - Caveat: the veiling test is blind to a *constant* veil, which is absorbed by A. Testing that would need RVS
    line depths of comparison giants, i.e. the DR4 mean RVS spectra of the giant-family stars (not downloaded).
- **A redder disc absorbs the excess.**
  - Lowering T* (a shape parameter only; T_out stays at 2000 K) both improves the XP fit and lowers β.
  - T* = 5×10⁴ K gives β = 1.03 ± 0.13 with f_hot(G) = 19.7% (disc 15.1%, nebular 1.6%, lines 2.3%; by year
    11% in 2014, 24% in 2016, 18% in 2019).
  - The XP χ² alone prefers T* ≈ 3×10⁴ K (f_hot ≈ 23%, β = 0.80, 1.8σ low). The formal Δχ² is large, but the fit
    is model-limited (reduced χ² ≈ 11).
  - XP and RVS together therefore favour **f_hot(G) ≈ 20% (≈ 18–23%)** over the adopted 16.9%.
- **Consequence for the lever arm** (shortfall 0.118 ± 0.024 AU, unchanged α; the joint fit has *not* been
  rerun with these per-transit hot fractions):

| Hot-light model | all at WD | nebular + lines at CoM | nebular + lines at giant |
|---|---|---|---|
| baseline (disc 12.5%, nebular + lines 4.0%) | 1.4–1.7σ | 0.8–1.0σ | ≈ 0 |
| T* = 5×10⁴ K (15.1%, 4.0%) | 2.5–2.7σ | 1.8–2.0σ | 0.9–1.1σ |
| T* = 3×10⁴ K (18.2%, 4.0%) | 3.7–4.0σ | 3.0–3.3σ | 2.1–2.4σ |

(Ranges are for M_tot = 2.06–2.28 M☉.)

**Open decision:**
- *Option A:* adopt T* as a free shape parameter constrained by the RVS veiling (f_hot ≈ 20%; lever-arm tension
  ≈ 2.5σ). This needs the joint fit rerun with that per-transit f_hot, and the paper's numbers updated.
- *Option B:* keep the baseline and quote 17–23% as the systematic range of f_hot.

**Blackbody hot continuum in place of the phenomenological disc** (5 Dec 2026). A disc temperature profile with a
free normalisation has no physical justification; it is a disc only if Ṁ sets both shape and flux, which is the
physical mode. So the free-amplitude model now uses a blackbody: `xp_physfit.py --disc-mode bb`.
- Model: one blackbody of global temperature (grid 3000–50000 K), a free amplitude per epoch, and the nebular
  continuum and lines as before. The giant colour is free, with the T_eff prior.
- The amplitude is reported as a projected radius R at 904 pc, from F_λ = π B_λ (R/d)², and as the
  sphere-equivalent L = 4πR²σT⁴.
- Outputs: `results/xp_hotfrac_bb_E{0.06,0.08,0.10}.*`; veiling fits in `results/rvs_veiling_bbtest.json`.

| E(B−V) | giant T_eff | T_bb | χ²/pix | f_hot (G) | blackbody / nebular / lines | R (16–50–84%) | L | RVS β |
|---|---|---|---|---|---|---|---|---|
| 0.06 | 3547 | 9000 | 10.18 | 19.8% | | 2.3–2.8–3.1 R☉ | 45 L☉ | 1.19 ± 0.15 |
| **0.08** | 3558 | **9000** | **10.09** | **20.2%** | 15.6 / 2.1 / 1.9% | **2.4–2.9–3.2 R☉** | **49 L☉** | **1.13 ± 0.14** |
| 0.10 | 3558 | 9000 | 10.01 | 21.0% | | 2.6–3.0–3.4 R☉ | 54 L☉ | 1.07 ± 0.14 |

- **The temperature is well constrained.** The χ² profile (scaled) rises by 50–100 at 8000 and 10000 K and by
  > 300 at 7000 and 12000 K. The T_eff prior makes no difference: an unconstrained fit gives the same answer.
- **The fit is as good as the best disc shapes** (χ²/pix 10.09, against 10.33 for the old disc baseline).
- **The RVS veiling agrees within 1σ** (β = 1.13 ± 0.14).
- **By year (E = 0.08):**
  - f_hot 12% (2014), 24% (2016), 18% (2019);
  - R = 2.1, 3.3 and 2.7 R☉;
  - L = 25, 63 and 43 L☉.
- **Geometry.** A flat emitter seen at i = 67.6° would need a true radius R/√cos i ≈ 4.7 R☉. That is well inside
  the WD's Roche lobe.
- **Energetics.** If accretion-powered at the WD surface (L = GMṀ/2R, M = 1.27 M☉, R = 3190 km), L ≈ 50 L☉ needs
  Ṁ ≈ 10⁻⁸ M☉/yr. That is not counting any hotter, UV-emitting gas, which the optical data do not see.
- **Radius sanity check.** Treating the giant as a 3558 K blackbody gives R ≈ 46 R☉, which is reasonable. A
  blackbody overestimates an M giant's G flux per unit area, so this radius is a lower bound.
- **Lever arm** (blackbody 15.6%, nebular + lines 4.1%; shortfall 0.118 ± 0.024 AU; joint fit not rerun):
  - all hot light at the WD: 2.7–2.9σ;
  - nebular + lines at the CoM: 2.0–2.2σ;
  - nebular + lines at the giant: 1.1–1.3σ.

**Status.** The physically defensible free-amplitude model (blackbody) and the RVS-constrained disc shape agree:
f_hot ≈ 20% (19.8–21.0% over the reddening range), RVS-consistent. The adopted 16.9% (disc shape fixed at
T* = 6×10⁵ K) is superseded in substance; the paper still uses it pending a decision to rerun.

**Adopted as the baseline (5 Dec 2026).**
- **Joint fit rerun** with `--fd-xp results/xp_hotfrac_bb_E0.08.csv`, same options and tag:
  - α = 0.473 ± 0.019 mas, i = 67.4 (+1.9/−2.0)°, Ω = 354.1 ± 1.4°;
  - fit parallax 1.049 (corrected 1.105 ± 0.018, d = 905 ± 15 pc).
  - Changes from the disc-baseline fit are ≤ 0.2°.
- **Giant uncertainty** (`scripts/giant_systematics.py`, `results/giant_systematics.json`):
  - The giant's colour is pinned by the data. The scaled χ² rises by 13 at Δc = +0.025 and by 52 at −0.025, so
    σ_c ≈ 0.01; the T_eff prior has no effect, and the T_eff calibration does not enter f_hot.
  - The real uncertainty is giant-to-giant variation at fixed colour. `giant_family.py` now stores the per-star
    SEDs, and `xp_physfit.py --giant-star <id>` uses one star's own SED, shifted along the family relation, as the
    template.
  - Refitting with the 13 family giants within 0.25 mag of the fitted colour gives f_hot 18.5–23.2% (16–84%),
    full range 16.1–27.0%, with T_bb 7000–12000 K and R 1.7–5.2 R☉. Several single-star templates fit the XP
    better than the family mean (χ²/pix 9.3 against 10.1); those tend to give lower f_hot.
  - The RVS veiling disfavours the extremes: DE Gru (16%) gives β = 1.59 ± 0.20, CR Cet (27%) gives 0.77 ± 0.11.
    The RVS-weighted mean is 21.6 ± 1.8%.
  - XP χ² is not used for weighting: the fits are model-limited, and the scaled Δχ² would pick one star.
  - **Adopted: f_hot = 0.20 ± 0.02.**
- **Physical disc as a systematics check** (paper §6.2): χ²/pix 10.35, f_hot 16.9%, RVS β = 1.38 ± 0.18;
  Ṁ ≈ (4–9) × 10⁻⁷ M☉/yr. `rvs_veiling.py` now handles the `phys` fits.
- **`derived.py`** now uses `--fhot 0.202 --fhot-err 0.020` and fractions 0.156 / 0.041. It propagates the f_hot
  error into the lever-arm predictions: tension = (pred − obs) / √(σ_pred² + σ_obs²). This is new; the earlier
  tensions ignored the f_hot error.
- **Eclipse geometry** rerun at i = 67.42 ± 1.95. `eclipse_geometry.py` now includes the XP conjunction check
  (hot-continuum flux of visits within 0.04 in phase of either conjunction / median of epochs within ±60 d, visit
  excluded). Giant in front: 0.66–0.82; behind: 0.60–0.88. Still no usable eclipse test.
  - The 3 Dec inline numbers (0.72–1.00 / 0.58–1.00) used a slightly different running median and are
    superseded.
- **Paper updated:** XP method and results (blackbody, giant systematics, physical-disc check), veiling, masses,
  lever arm, eclipses, abstract, summary, Appendix A, and all figures and Table 1.

**Physical viscous disc** (Mdot per epoch, absolute flux at i = 67.6°, d = 904 pc, M_WD = 1.27, Nauenberg R_WD):
- median Mdot = 6 × 10⁻⁷ M☉/yr (4–9 × 10⁻⁷); 7.0/5.4 × 10⁻⁷ for M_WD = 1.11/1.39;
- insensitive to R_WD (×3 radius → −4% optical flux);
- this is at or above the steady-burning rate, so not credible as an accretion rate. The optical hot continuum is
  presumably irradiation-dominated. The disc is used only as a phenomenological continuum.
- With the giant colour fitted, f_hot = 16.9% (same as the free disc); r_out = 28 or 75 R☉ makes no difference.

**Joint fit rerun** with the new per-transit f_hot. The baseline had used the older empirical decomposition
(`xp_hotfrac_baseline.csv`, mean 12%):
- α = 0.475 ± 0.019 mas (was 0.480); Ω = 354.3 ± 1.4° (was 354.7); i = 67.6 ± 1.9°; ϖ unchanged;
- lever arm: shortfall 0.118 ± 0.024 AU (α/ϖ = 0.430 AU);
- predictions with f_disc = 0.125 and f_neb+lines = 0.040:
  - all hot light at the WD: 1.4–1.7σ;
  - nebular light at the centre of mass: 0.8–1.0σ;
  - nebular light at the giant: consistent.

  The lever-arm preference is now mild.

## AAVSO I-band anomalies and the revised Fig. 1 (5 Dec 2026)

**What the anomalous I points were.** Most AAVSO I data agree (observer medians 7.3–7.6). The outliers come from a
few observers whose I data are offset, with no counterpart in their own V (so not real variability):
- [observer], the largest I contributor: ≈ 0.5 mag too bright through 2021 (I ≈ 6.9, while its V is normal), and
  ≈ 1.2 mag too faint from mid-2026 (543 points at I ≈ 8.7 against 7.5 from other observers on the same nights).
  Same comparison star and chart throughout.
- [observer], [observer] and [observer] in February–April 2025: I ≈ 8.7–8.8, while [observer], [observer], [observer] and others measured 7.2–7.5 on
  the same dates.
- These faint values are not mislabelled R (R ≈ 9.0 then).

**Filter** (`fig_lc.py`, `clean_i`):
- Each I observer-night gets V − I against the nightly consensus V.
- Its reference is the median over the other observers' medians within ±90 d (±365 d if fewer than 3).
- Observer-nights more than 0.35 mag from the reference are dropped: 255 of 5363.

**Fig. 1 changes:**
- New panel (a): the full AAVSO record from 1866, with nightly visual medians before 2005 and CCD V after.
  - Visual nights more than 1 mag from the ±10-d running median are dropped unless ≥ 3 observers agree, which
    keeps the eruptions: 17 nights dropped.
  - Recent visual estimates are not used: since 2024, 531 binocular estimates give ≈ 7 mag, against V ≈ 10.
  - AAVSO's 1866 record (one digitised observer) starts on the decline.
  - Observer "P" supplies near-constant values in 1920–1945 (9.3, then 9.8; σ ≈ 0.1), kept as is.
- ASAS-SN dropped (near saturation); stated in the caption, and its acknowledgement removed.
- Panel (d) markers are now distinct: total = black dots, blackbody = open blue circles, nebular + lines = green
  triangles, yearly medians = orange squares.

## Gate changes and the chromatic term; giant photocentre caveat (5 Dec 2026)

**Gates** (`scripts/gate_test.py`, `results/gate_test.json`):
- **Gate settings:** T CrB uses gated CCDs, and the AF gate (median per transit) is 7 for 118 transits, 8 for 56
  and 4 for 25. The gate-4 transits are mostly in 2015–16 (19 of 25), when it was brightest.
- **colour_factor_al depends on the gate:** median 0.97 for gates ≥ 7, against 0.04 for gate 4.
- **The chromatic signal is not caused by gate changes.** In residuals of the fit without a chromatic term, the
  correlation with colour_factor_al is equally strong within each group (ρ = 0.58 for gates ≥ 7, 0.57 for gate 4).
- **χ²:** 3340 with no term; 2321 with the colour factor (Δχ² ≈ 1020); 3325 with a gate-4 offset alone; 2317 with
  both (the gate offset adds Δχ² = 3).
- Mentioned in the paper in §4 ("Chromaticity").

**Giant photocentre:** added as a caveat in §7.2, without modelling.
- Roche elongation and irradiation move the giant's light centre towards the WD; gravity darkening moves it away.
- A few hundredths of an AU of net displacement shifts the size-based λ by ≈ 0.1–0.3 either way. The
  response-based λ is affected only if the displacement varies with the hot light (irradiation).

## Lever arm from the epoch-to-epoch response of the photocentre orbit (5 Dec 2026)

**Method.** `joint_fit.py --free-lambda`: per transit, α_k = α (1 − λ f_hot,k) / (1 − λ⟨f_hot⟩).
- f_hot,k comes from the blackbody XP baseline and is fixed; λ is one free global parameter (flat prior −2 to 3.3).
- λ = (effective lever arm of the hot light) / a_giant: WD 1.6–1.8 (M_tot/M_WD for M_RG = 0.69–1.12), centre of mass
  1, giant 0. The baseline fixes λ = 1/(1 − μ) = 1.515, and the code reproduces its likelihood exactly there.
- With α free, λ is set only by the *changes* in f_hot (rms 0.045 across epochs), so it does not depend on the
  absolute f_hot calibration.
- Comparison: λ from the mean shortfall, dA / (⟨f_hot⟩ a_giant), with ⟨f_hot⟩ = 0.202 ± 10%.
- Script: `scripts/lever_arm_lambda.py`. Fits: `results/joint_fixP_chrom{2,yr,3}_fdxp_fov_lam.json`.

| Chromatic model | λ (variation) | P(λ > 1.5) | P(λ < 0) | λ (mean shortfall) | i | α |
|---|---|---|---|---|---|---|
| quadratic (baseline) | 0.85 (+0.43/−0.55) | 0.055 | 0.074 | 1.00 ± 0.23 | 67.9 ± 1.9° | 0.483 |
| one per year | 0.69 (+0.45/−0.57) | 0.023 | 0.12 | 0.83 ± 0.24 | 68.6° | 0.50 |
| cubic | 0.61 (+0.48/−0.57) | 0.019 | 0.15 | 0.86 ± 0.23 | 69.0° | 0.49 |

- **Variation alone.**
  - The WD value (1.6–1.8) is disfavoured at 1.8–2.5σ, the giant (0) at ≈ 1.5σ, and the centre of mass fits.
  - This is independent of the absolute f_hot calibration and robust to the chromatic model.
- **Agreement.** The mean-shortfall λ (0.8–1.0) agrees with the variation λ.
  - If both apply to the same lever arm, the combination gives λ ≈ 0.8–1.0 ± 0.2, and the WD is disfavoured at
    > 3σ.
  - This is optimistic: λ and α are correlated (ρ = −0.24), and it assumes one lever arm for the constant and
    variable hot light.
- **Implication.** Even with the nebular light and lines (4%) at the giant, λ ≈ 0.9 needs λ_blackbody ≈ 1.1–1.3,
  below the WD value. The ≈ 9000 K continuum itself is then centred away from the WD, between it and the centre of
  mass, or the giant's own photocentre offset matters (see the caveat above).
- **Model comparison.** Freeing λ improves log L by only 1.1 over the baseline's fixed λ = 1.515, as expected for a
  ≈ 1.5σ difference.
- **Inclination.** i rises by 0.5–1.6° (67.9–69.0°), within 1σ.
- **Adopted as the baseline (5 Dec 2026).**
  - The free-λ chain is copied to the baseline tag `fixP_chrom2_fdxp_fov`; the fixed-λ version is kept as
    `fixP_chrom2_fdxp_fov_fixlam`.
  - `derived.py` reports λ from the size (`lambda_size`) and from the response (`lambda_response`), and their
    significance against the WD value for each giant mass.
  - Table 1 gains a λ row, and the corner plot a λ panel.
  - `tab_params.py` now builds its model from the fit's own `fd_xp`. Before, it used the old A-star file, which
    slightly affected the parallax and proper motions drawn for the table. `ccd_selection_test.py` still uses that
    file; its conclusion is unaffected.
- **Paper:**
  - §4.1 defines s_k (eq. 2) and states that α measures the size and λ the response.
  - §4.3 gives the new numbers. §7.2 is rewritten around the two measurements of λ.
  - The abstract, summary, discussion and eclipse numbers are updated (i = 67.9°: WD limit 1.2–1.9σ above;
    58 R☉ rim limit 3.2σ below).

## Numbers audit of the paper (5 Dec 2026)

An independent read-only audit checked every number in `main.tex` against the result files (about 150 consistent).
Fixed:
- **"1.3σ higher than Hinkle's 55.1°"** was wrong since an early draft: 12.8°, ≈ 6σ.
- **Small value updates:** f(m) 0.3345; FoV noise floors 0.108/0.066; FoV offset 0.030; μα* difference 0.045;
  first-fit floor 0.147; parallax error ±0.018 throughout, matching Table 1.
- **Inclination bookkeeping:** at fixed λ the FoV terms move i by 1.6° (69.0 → 67.4), and freeing λ adds +0.5°.
  The chromatic shift is ≈ 7° throughout (MCMC 61.9 → 69.2), and the corrected-model bias is ≲ 0.6°.
- **UV reddening:** the March 0.090 ± 0.010 is the 1700–2900 Å fit, not 1600–3100 Å. The variant summary now uses
  the figure's cut (χ²ν < 3.5: 11 distinct fits, 0.065–0.131, median 0.083). The earlier "median 0.077" was the
  χ²ν < 3 cut (September only).
- **EG And:** the 1-d agreement with Fekel's conjunction holds at the literature period. With P free, the epoch
  shifts by 5 d (1.8σ).
- **Caption and wording fixes:** Fig. 1 panel reference (c → d); λ added to the corner-plot caption; the injection
  sentence now claims the match for i only; the Δχ² = 277 is "at a fixed floor of 0.09 mas"; the single-star
  parallax drop is 0.04–0.06 mas.
- **Reruns on the current baseline:**
  - Ca II-only veiling: β = 5.1, ρ = −0.88, so "about five times".
  - Line-mask variants: β = 1.09–1.30.
  - A second cool blackbody (2500–5000 K) added to the blackbody baseline: f_hot 30–36%, χ²/pix 8.7–9.7,
    β = −0.11 to 0.18, so still excluded.
  - Physical disc at i = 67.9°, d = 903 pc: unchanged (f_hot 16.9%), with β = 1.36 ± 0.17.
- **Table 1:** `tab_params.py` now takes the parallax rows from the stored per-sample draws (full chain), as
  `derived.py` does, so the table and text agree (1.051/1.107 ± 0.018, 903 pc).

Left as is:
- RV-section numbers with no result file (cross-correlation slope 0.99, Gaia-only e = 0.026 ± 0.005, HERMES
  0.21 ± 0.11 km/s, literature offsets), which come from the earlier RV analysis.
- Ṁ for M_WD = 1.1/1.4 (from the 3 Dec physical-disc runs).
- `ccd_selection_test.py`, which still uses the old A-star fd_xp file and fixed λ. Its conclusion (Δi 0.1°) is very
  unlikely to change.

## UV continuum envelope: percentile vs median (6 Dec 2026, after the freeze)

Prompted by CK.
- **Current method:** `uv_reddening.py` takes the 10th or 25th percentile of the unmasked pixels in each bin as the
  continuum (lower envelope). `scripts/uv_envelope_test.py` compares this with the median and with a 2.5σ-clipped
  median, using the power-law and curved models, 1600/1612–3100 and 1700–2900 Å, and 20/30 Å bins.
- **E(B−V):**
  - September: 25th percentile 0.065–0.095; median 0.093–0.102.
  - March: 25th percentile 0.013–0.131; median 0.045–0.135.
  - The 13 median fits with χ²_ν < 3.5 give 0.083–0.135, median 0.101.
- **Fit quality:** with the median, September χ²_ν is 1.1–1.5, against 1.7–2.7 for the 25th percentile and 5.8–8.6 for
  the 10th. The clipped median agrees with the median to ≤ 0.002, so unmasked emission is not an issue.
- **Why the percentile is biased:**
  - The per-bin skewness of the pixel values is −0.6 to +0.3 (mostly |skew| < 0.3), so the distributions are close
    to symmetric.
  - Per-pixel S/N is ≈ 4–8 below 1900 Å and 12–18 at 2050–3100 Å.
  - A low percentile is therefore biased low by more in the blue, which tilts the continuum. E(B−V) rises steadily
    with the percentile.
- **Conclusion:** the median (or clipped median) is the better estimator, and gives E(B−V) ≈ 0.10 ± 0.02 instead of
  0.08 ± 0.02.
- **Not yet adopted:** the paper is frozen, and the change is logged in `overleaf/CHANGES_SINCE_FREEZE.md` as pending.

## Reddening adopted as 0.10 and propagated (6 Dec 2026, after the freeze; local, not committed)

- **`uv_reddening.py`:** the median envelope (plain or 2.5σ-clipped) is now the default. Over 40 distinct fits, the
  25 with χ²ν < 3.5 give a median of 0.101 (0.083–0.135; 16–84 %: 0.093–0.109). March 1700–2900 Å: 0.105 ± 0.009;
  September 1612–3100 Å: 0.094 ± 0.006. FUV-extended fits have χ²ν ≈ 6–7 and are discarded. **Adopted
  E(B−V) = 0.10 ± 0.02.**
- **XP:**
  - The `bb_E0.10` fit is the new baseline (f_hot 21.0 %; blackbody/nebular/lines 16.2/2.2/2.0 %; T ≈ 9000 K,
    R ≈ 3.0 R☉, L ≈ 55 L☉), with `bb_E0.12` added as the upper bracket.
  - Single-giant templates (`bb10_star*`): 19.3–23.1 % (16–84 %), RVS-weighted 21.4 ± 1.3 %.
  - Physical disc at E = 0.10: f_hot 17.6 %, Ṁ ≈ 7 × 10⁻⁷ M☉ yr⁻¹ at M_WD = 1.27.
  - Cool second blackbody: f_hot 31–35 %, β ≈ 0.
- **Veiling:** β = 1.07 (+0.13/−0.14); 1.02–1.13 for E = 0.08–0.12; line masks 1.03–1.23; Ca II β = 4.8; physical
  disc 1.32 ± 0.16.
- **Joint fit**, rerun with `--fd-xp xp_hotfrac_bb_E0.10.csv`:
  - baseline (free λ): α 0.481 ± 0.020, i 67.8 (+1.9/−2.0), λ 0.84 (+0.41/−0.52);
  - fixed λ: i 67.4°;
  - yearly and cubic chromatic models: λ 0.66 and 0.61.
- **λ:** from the size 0.98 ± 0.23 (2.7–3.6σ below the WD value); from the response 1.9–2.4σ below; combined
  0.95 ± 0.20 (3.3–4.3σ).
- **Scripts:**
  - `derived.py` reads f_hot and its split from the XP JSON (`--xp-tag`).
  - `giant_systematics.py` takes `--prefix/--veil-tag/--base`.
  - `rvs_veiling.py`, `eclipse_geometry.py`, `fig_lc.py`, `fig_xp_fwd.py`, `fig_uv.py` and `lever_arm_lambda.py`
    now use `bb_E0.10`.
- **Paper (local Overleaf copy):** all numbers updated; the change is logged in `overleaf/CHANGES_SINCE_FREEZE.md`.
- **Tutorial:** it describes the frozen version (E = 0.08) and was not regenerated.

## Chromatic term: Gaia's pseudocolour and EG And (6 Dec 2026, after the freeze)

`scripts/chromatic_crosscheck.py` → `results/chromatic_crosscheck.json`.

- **Gaia's own colour correction for T CrB.** The catalogue's single-star solution includes a fitted constant
  pseudocolour, 1.2927 ± 0.0027 µm⁻¹, against ν_eff,used = 1.3305: an offset of −0.038 ± 0.003. Refitting the same
  six-parameter model to our per-transit abscissae gives a constant Δν_eff of +0.046 ± 0.009 (+0.050 ± 0.005 with
  our orbit subtracted). Our quadratic term averages +0.034 over the transits.
  - The magnitudes agree; the sign is opposite. This is almost certainly a sign convention (how the published
    abscissae and the colour factor are defined), not checked against the DR4 documentation.
  - So Gaia's pipeline also needed a chromatic correction for T CrB, of the same size as ours on average, but only a
    constant one.
  - None of the DR4 solution types has a time-dependent colour term. EG And's orbit solution has no pseudocolour.
- **EG And as a test of the calibration hypothesis.** EG And has BP−RP 2.26 (T CrB 2.31) and G = 6.34 (T CrB 8.78).
  With chromatic and FoV terms at its best-fit orbit:
  - c₁ = −4.1 ± 4.2 and c₂ = +0.4 ± 3.1 (×10⁻³ µm⁻¹ yr⁻¹, yr⁻²), both consistent with zero;
  - T CrB's c₁ = 19.2 ± 2.0 and c₂ = 13.9 ± 1.8 are excluded at 5.1σ and 3.8σ.

  A drift in the chromatic calibration would affect any source of a given colour, whether or not its own colour
  changes. So EG And does test the "calibration drift for red sources" explanation, and argues against it at T CrB's
  colour. Caveats: EG And is 2.4 mag brighter (different gating and window configuration, calibrated separately)
  and has only 68 transits.
- **Control stars by colour.** Four controls with BP−RP 0.5–1.65 show nothing; the BP−RP 2.99 control shows half T CrB's
  amplitude but is itself a variable M giant (its own colour changes); EG And at 2.26 shows nothing. The signal is not
  monotonic in colour, as a simple colour-dependent calibration drift would be.
- **Possible test:** within 4° of T CrB only 8 stars have BP−RP 2.0–2.7 and G 8–9.6, and 7 of them are flagged
  variable. A real test needs a wider sample of colour-stable red giants at T CrB's colour and magnitude (new DR4
  epoch-astrometry download).

## Is the chromatic term chromatic? ν_eff predicted from the XP spectra (6 Dec 2026, after the freeze)

`scripts/nu_eff_from_xp.py` → `results/nu_eff_from_xp.json`.
- **Method.** Each transit's effective wavenumber is computed as the photon-weighted mean 1/λ over the G passband of
  its XP-model SED (giant + blackbody + nebular + lines, E = 0.10). The pipeline assumed a constant 1.3305 µm⁻¹.
- **Predicted ν_eff:** mean 1.409; 5–95 % range 1.382–1.433; σ = 0.016 µm⁻¹. The giant alone gives 1.332 and the
  blackbody alone 1.716.
  - The absolute scale of this simple definition is not guaranteed to match the pipeline's.
  - The predicted variation tracks the hot fraction: bluest in 2016 (Δν ≈ +0.09), lower in 2015 (+0.06) and
    2018–2020 (+0.07).
- **Fit comparison** (orbit, FoV and floors at the baseline best fit):
  - χ²: no chromatic term 598; quadratic Δν(t) 198; constant + scaled predicted Δν 367.
  - The coefficient on the predicted variation is −0.41 ± 0.18: wrong sign, and small.
  - Predicted Δν alone, with one free scale, gives a coefficient of 0.65 ± 0.05 and χ² 403. This comes almost
    entirely from the constant offset.
- **The fitted Δν(t) does not follow the spectra.** By year it is +0.015, −0.005, +0.004, +0.037, +0.10, +0.14
  (2015–2020). It anti-correlates with the predicted variation (ρ = −0.66) and is about 5× larger.
- **Interpretation:**
  - The *constant* part is genuinely chromatic, and consistent in size and direction with three independent
    numbers: the predicted offset (T CrB's composite light is bluer than the assumed ν_eff), our constant fit
    (+0.046) and Gaia's catalogue pseudocolour (|−0.038|).
  - The *time-dependent* part has the colour-factor signature but is not explained by T CrB's measured spectral
    changes. It is an empirical correction for an error that projects onto the transits like a colour error (∝ c_k)
    and grows with time to 2019–2020.
  - Candidate causes: a drift in the chromatic calibration for red sources around G ≈ 9 (the BP−RP 2.99 control
    at G = 9.15 shows the same rising pattern; EG And at G = 6.3 does not), or another image-shape effect that
    projects like the colour factor (e.g. growing charge-transfer inefficiency).
  - The inclination test is unaffected: the injection tests used an error of exactly this c_k × f(t) form.

## CORRECTION: sign convention of the colour factor (6 Dec 2026)

**What DR4 defines.** The DR4 data model
(gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html)
defines `colour_factor_al` as the derivative of the measured centroid w with respect to the ν_eff used to extract it.
So the published centroid is off by −c_k (ν_true − ν_used). Our model adds +c_k Δν, so **our Δν = ν_used − ν_true:
the opposite of the physical sign.** None of the fits is affected, only the interpretation.

**Corrected statements:**
- **No discrepancy with Gaia's pseudocolour.** Physically, our constant gives ν_true − ν_used = −0.046 ± 0.009 µm⁻¹,
  against Gaia's −0.038 ± 0.003: both say T CrB is effectively redder than assumed. The data model also says
  ν_eff,used is a weighted mean of the BP/RP value and the default 1.43, which would bias it blue.
- **The fitted shift does track T CrB's colour in pattern.** In physical terms it is bluest around 2016, when T CrB
  was bluest. The statements in the two sections above ("does not track", "anti-correlates", "wrong sign") are
  wrong, and so is the same claim in the post-freeze §4.2 rewording and in the tutorial's chromatic figure caption.
- **What remains true:**
  - The fitted change is several times larger than the colour change implies. BP−RP ranges over ≈ 0.35 mag
    (≈ 0.04 µm⁻¹), and the XP-predicted σ is 0.016 µm⁻¹, while the fitted shift spans ≈ 0.15.
  - The fitted shift also drifts strongly redward in 2018–2020, which BP−RP and the XP spectra do not show.
  - So part of the term is T CrB's colour, and part is an extra drift of unknown origin.
- **The XP-predicted variation enters with the right sign.** With the quadratic present, its free scale (physical
  convention) is +0.53 ± 0.29: consistent with the prediction of 1 at 1.6σ, and with 0 at 1.8σ.

**Combined model, XP-predicted shift (fixed, no free parameters) plus quadratic, at the best fit:**
- ln L improves by +0.8 over the quadratic alone.
- i 67.87 → 66.88°; α 0.483 → 0.467 mas; λ 0.93 → 1.14; Ω 354.9 → 353.8°.
- (Imposing the XP shift with the wrong sign lowers ln L by 11.)

## nu_eff definition check (6 Dec 2026, post-freeze, local)

- Gaia's definition (Lindegren et al. 2021, A&A 649, A2, Sect. 2.3): nu_eff = <1/lambda>, weighted by the *detected
  photon flux*, computed by PhotPipe "directly from the sampled and calibrated mean BP and RP spectra". So: photon
  <1/lambda> over the BP+RP responses, not over the G passband.
- Synthetic nu_eff on the 52 family giants against Gaia's colour relation (EDR3 eq. 3), photon <1/lambda>:
  G passband: offset +0.093, rms 0.0046, slope 1.128.  BP+RP (DR4 passband file): offset +0.030, rms 0.0012, slope 1.001.
- The relation itself matches the DR3 catalogue for red 5-p stars (bp_rp 1.9-3.1: median residual -0.000/-0.003, MAD
  0.007/0.006; output/gaiadr3/astrometry.csv). DR4 nu_eff_used_in_astrometry is shrunk towards 1.43 (red stars +0.11,
  blue -0.08 vs the relation; most DR4 sources have pseudocolours), so it is not a clean XP value.
- Direct test on T CrB: DR3 nu_eff_used = 1.2982 (from DR2-era XP, 2014.6-2016.4). BP+RP synthesis over the same
  window = 1.3292, i.e. +0.031: the same zero-point offset as the giants. Calibrated zero point: subtract 0.030.
- T CrB, BP+RP synthesis (calibrated): all-epoch mean 1.311, std 0.015, 5-95% 1.284-1.333. Gaia's astrometric
  pseudocolour is 1.2927 +- 0.0027; our fitted constant implies ~1.284. The XP level is ~0.02-0.03 higher.
- The earlier scale-1 test (Delta lnL = -11.1 vs scale 0) used the G-passband definition and is superseded.
- Which zero point? DR4 pseudocolours are, by construction, on the DR4 astrometric (LSF-calibration) scale. In
  output/gaiadr4/astrometry.csv (12531 pseudocolours; our pipeline's target sample, not a clean stellar sample) they
  sit above the EDR3 relation by +0.023 +- 0.003 (bp_rp 1.9-2.5) and +0.032 +- 0.005 (2.5-3.1), and by -0.013 to
  +0.016 for bluer stars. So the DR4 scale at T CrB's colour may be close to our *uncorrected* synthesis rather than
  to the DR3 scale. The zero point is uncertain by ~0.03, comparable to T CrB's constant term; XP fixes the
  variations (slope 1.00), not the level. T CrB's own pseudocolour (1.2927) is below both scales (1.311 / 1.341).

## Chromatic-model comparison with the XP-predicted shift (6 Dec 2026, post-freeze, local)

Full joint fits (emcee 48 x 8000, tau <= 123; fixed P, free lambda, FoV offset and floors, E(B-V) = 0.10 XP fractions).
XP shift = Gaia's colour_factor_al x (nu_XP,k - <nu_XP>), unit scale, BP+RP photon <1/lambda> (nu_eff_from_xp.py ->
results/nu_eff_xp_bb_E0.10.csv; joint_fit.py --chrom-xp). Profile lnL at the best fit (linear terms at their best values);
k counts all parameters including the linear ones. Tags: chromnone_fdxp_fov, chromxp0_fdxp_fov, chromxp2_fdxp_fov.

| Model | lnL - baseline | dAIC | i [deg] | alpha [mas] | lambda | chromatic coefficients (1e-3 um^-1) |
|---|---|---|---|---|---|---|
| 1 no colour term | -92.5 | +179 | 63.7 +3.4/-4.0 | 0.446 +- 0.032 | -0.09 +0.85/-1.02 | - |
| 2 XP (s=1) + free constant | -58.1 | +112 | 62.1 +3.1/-3.4 | 0.450 +- 0.027 | 1.28 +0.47/-0.61 | c0 +43.0 +- 4.7 |
| 3 XP (s=1) + quadratic | +1.2 | -2.4 | 66.9 +2.0/-2.2 | 0.469 +- 0.020 | 1.02 +0.40/-0.48 | +8.9 +- 6.2, +23.6 +- 1.9, +8.2 +- 1.7 |
| baseline: quadratic only | 0 | 0 | 67.8 +1.9/-2.0 | 0.481 +- 0.020 | 0.84 +0.41/-0.52 | +0.7 +- 6.3, +19.2 +- 2.0, +13.9 +- 1.8 |

- The XP-predicted shift is real and has the right sign and scale: with no free parameter it improves the fit over
  no time dependence by Delta lnL = +34 (model 2 vs 1), and adding it to the quadratic gives +1.2 at no cost.
- It explains about a third of the time-dependent signal; the quadratic is still needed on top (Delta lnL = +59 for
  2 more parameters, model 3 vs 2; c1, c2 at 12 and 5 sigma). Something other than T CrB's colour, as seen by XP,
  drives most of the drift.
- The constant in model 2 (+0.043, our sign: nu_used - nu_true) puts the astrometric mean nu_eff at ~1.288, close to
  Gaia's pseudocolour (1.293) and 0.02-0.05 below the XP level on either zero point: hence the free constant.
- Orbit parameters with the XP shift + quadratic move by <= 0.5 sigma from the baseline (i -0.9 deg, alpha -0.012,
  lambda +0.18). Model 3 is the more complete model at no extra cost; not adopted (frozen) pending a decision.

## What the "chromatic" time term really is (6 Dec 2026, post-freeze, local)

**Within-transit test** (`scripts/ccd_chromatic.py` -> `results/ccd_chromatic.{csv,json}`; figure
`figures/diag_ccd_chromatic.png`, `scripts/fig_ccd_chromatic.py`). colour_factor_al varies by ~5 mas/um^-1 across
the AF CCDs of one transit (e.g. +3.2 ... -1.2). The slope of the CCD centroids against it measures Delta nu per
transit, independent of the orbit, the astrometric parameters and any time function.
- Mean Delta nu = +0.0227 +- 0.0019. Year means 0.029, 0.015, 0.015, 0.025, 0.031 (2015-19).
- XP prediction on Gaia's (DR3) scale, zero free parameters: 0.035, 0.006, 0.009, 0.019, 0.025. chi2 419 vs 435 for
  a fitted constant; offset +0.0045 +- 0.002; scale 0.70 +- 0.14. The raw synthetic scale is excluded (offset 0.035).
  So the CCD data confirm the 0.030 zero point and the XP colour term with s = 1.
- No large drift at CCD level: the quadratic in time gives (0.6 +- 1.4, 3.6 +- 1.0) e-3 against the joint fit's
  (23.6, 8.2) e-3. EG And control: +0.0006 +- 0.0024.

**What the per-transit colour factor encodes.** Its mean over the CCDs: 56% of its variance is the field of view
(median +1.48 PFoV, -0.40 FFoV), 65% FoV + CCD row (transit_id bits 12-14), plus gate (gate 4: -0.16).
- Model-2 residuals (XP + constant) vs cf x tau: Spearman rho 0.45.
- Per-year slope against cf: -50, +4, -62, -8, +72 e-3. FoV mean residuals: 2015 PFoV -0.07 / FFoV +0.16 mas;
  2019 +0.13 / -0.13 mas.
- Model 3's quadratic implies Delta nu from -0.008 to +0.123 (mean +0.030). That would be a 0.13 um^-1 (~0.5 mag in
  BP-RP) reddening by 2020, which XP and the CCD slopes exclude.

**Colour-free alternative**, full joint fits (emcee 48 x 8000, tau <= 130). XP colour term fixed: s = 1, zero point
0.030, no colour parameter; `--chrom-xp ... --xp-zero 0.030`. Per-FoV along-scan offset plus polynomial drift in
time: `--al-drift N` (replaces --fov-offset).

| Model | lnL - baseline | k | dAIC | dBIC | i [deg] | alpha [mas] | lambda |
|---|---|---|---|---|---|---|---|
| 4 XP fixed + per-FoV quadratic drift | +5.5 | 21 | -7.0 | +0.3 | 65.3 +2.1/-2.2 | 0.463 +- 0.021 | 1.05 +0.37/-0.49 |
| 5 XP fixed + per-FoV linear drift | -1.4 | 19 | +2.8 | +2.8 | 65.3 +2.2/-2.5 | 0.450 +- 0.021 | 0.79 +0.46/-0.58 |
| 3 XP variation + cf quadratic | +1.2 | 19 | -2.4 | -2.4 | 66.9 +2.0/-2.2 | 0.469 +- 0.020 | 1.02 +0.40/-0.48 |
| baseline (cf quadratic) | 0 | 19 | 0 | 0 | 67.8 +1.9/-2.0 | 0.481 +- 0.020 | 0.84 +0.41/-0.52 |

- Model 4 drift coefficients (uas): offsets PFoV +4 +- 11, FFoV -30 +- 18; linear PFoV +50 +- 6, FFoV -49 +- 8;
  quadratic PFoV +16.5 +- 4, FFoV -0.3 +- 6.
- The linear drifts are equal and opposite: the two telescopes drift apart along scan by ~0.1 mas/yr for T CrB.
  That looks like a residual, source-dependent basic-angle-type drift. The mechanism is not identified; T CrB is
  bright, gated and red.
- Orbit parameters agree with the baseline to within about 1 sigma.

## Adopting the colour-free drift model: propagation, and the drift order (6 Dec 2026, post-freeze, local)

**Code.**
- `joint_fit.colour_factor(tr, weighted=True)`: uses the 1/sigma^2 CCD weights of the transit abscissa. It is used
  for the fixed XP term; the free colour terms of the frozen version keep the plain mean.
- `model_from_json()` rebuilds a saved model.
- New options `--al-drift N` and `--ba-drift N`. The latter fits per-FoV offsets plus a drift of the FoV
  difference.
- Downstream scripts now default to `xpfix_aldrift2_fdxp`: derived, tab_params, fig_orbit, fig_corner, fig_rv,
  fig_rvs, rvs_veiling, lever_arm_lambda. eclipse_geometry reads i and f/sin^3 i from the derived summary.
- EG And: `control_egand.py --variants drift2_Pfix,drift2_Pfree`; `tab_control.py` uses them.
- Appendix tests: `drift_tests.py` -> `results/drift_tests.json`, `drift_injection.csv`;
  `tab_drift_tests.py` -> `overleaf/tab_controls.tex`, `tab_injection.tex`. `chrom_tests.py` (frozen) is untouched.

**Full fits.** Weighted cf, emcee 48 x 8000, tau <= 130. lnL is relative to the frozen baseline (k = 19).

| Model | lnL | k | i [deg] | alpha [mas] | lambda |
|---|---|---|---|---|---|
| no systematics | -102.8 | 15 | 62.7 | 0.431 | -0.1 |
| XP fixed only | -74.9 | 15 | 63.3 | 0.444 | 0.63 |
| per-FoV quadratic drift, no XP | -3.7 | 21 | 66.9 | 0.472 | 0.65 |
| XP + per-FoV linear | -2.5 | 19 | 65.7 | 0.450 | 0.76 |
| **XP + per-FoV quadratic (adopted "model 4")** | +5.3 | 21 | 65.7 +2.1/-2.2 | 0.464 +- 0.021 | 1.01 +0.40/-0.51 |
| XP + per-FoV cubic | +29.0 | 23 | 67.2 +1.9/-2.0 | 0.474 +- 0.019 | 0.59 +0.44/-0.56 |
| fixed lambda (quadratic) | | | 65.2 | 0.456 | (fixed) |

The cubic is strongly preferred over the quadratic (+23.7 for 2 parameters).

**Fast linear model, drift order.** chi2 at a common floor of 0.067 mas:

| Per-FoV polynomial order | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| chi2 | 265 | 211 | 188 | 181 | 179 |
| i [deg] | 66.8 | 67.2 | 66.6 | 66.3 | 66.2 |

- Per-FoV offsets in yearly bins give i = 65.6; half-year bins give 67.1.
- The drift is almost purely antisymmetric: per-FoV offsets plus a 4th-order drift of the FoV difference (6
  parameters, floor 0.069) match the full per-FoV quartic (10 parameters, floor 0.069). This is a basic-angle-type
  signature.
- The inclination is stable at about +-0.5 deg across drift descriptions; lambda is not (0.6-1.0).

**Derived, at the quadratic-drift baseline** (frozen in parentheses):
- f(m)/sin^3 i = 0.442 (0.422).
- M_WD = 1.14 / 1.30 / 1.42 (1.11 / 1.27 / 1.38) for M_RG = 0.69 / 0.93 / 1.12.
- M_RG for M_WD = 1.37: 1.04 +- 0.06 (1.10 +- 0.05).
- lambda from the size: 1.18 +- 0.24 (0.98); combined 1.15 +- 0.21 (0.95), 2.2-3.1 sigma below the WD value
  (3.3-4.2).
- Shortfall: 0.138 +- 0.026 AU (0.112).
- Parallax: 1.109 +- 0.019 mas, 902 pc.
- Eclipses: the WD is eclipsed for i >= 70.2-71.5 deg (Roche) or 70.7-72.7 deg (sphere). A 58 Rsun rim is hidden for
  i > 61.9-62.6 deg, and 4-9% of it is hidden at 65.7 deg. A 40 Rsun rim is uneclipsed below 65.2-66.2 deg.
- EG And (drift model): i = 72.5 +- 3.6, alpha = 0.560, P free 480.7 +- 1.2.
- RVS veiling unchanged (beta = 1.07).

**Appendix tests** (fast linear model, XP shift removed):
- Drift: Delta chi2 = 205 for 6 parameters.
- Phase-locked colour terms: 0.2 for 2 (p = 0.91) and 2.7 for 4 (p = 0.61). Alone, they give 80 for 4 parameters,
  and the floor only reaches 0.113 (0.084 with the drift).
- A free cf quadratic on top of the drift: 9.2 for 3 (p = 0.03).
- Controls: the four bluer stars show no drift (Delta chi2 2.7-7.0 for 6) and no colour error. The red M giant shows
  the drift (151; P +25, F -16 uas/yr) but no colour error (-1.6 +- 1.4 e-3).
- Injection at T CrB's geometry: without drift terms, i is biased by -1.1 to -2.6 deg; with them, +0.5 to +0.8 deg.

**Full fits of higher-order drifts** (`--al-drift 4`; `--ba-drift N` = per-FoV offsets + order-N drift of the FoV
difference). lnL and BIC relative to the frozen baseline; "marg" is the analytically marginalised lnL.

| Model | k | lnL | dBIC | marg | i | alpha | lambda_resp | lambda_size | combined (sigma below WD) | M_RG for 1.37 |
|---|---|---|---|---|---|---|---|---|---|---|
| per-FoV quadratic | 21 | +5.3 | +0.8 | 350.4 | 65.7 | 0.464 | 1.01 | 1.18 | 1.15 +- 0.21 (2.2-3.1) | 1.04 |
| per-FoV cubic | 23 | +29.0 | -35.3 | 361.7 | 67.2 | 0.474 | 0.59 | - | - | - |
| per-FoV quartic | 25 | +40.2 | -46.5 | 360.8 | 66.6 | 0.472 | 0.22 | 1.06 | 0.95 +- 0.20 (3.3-4.2) | 1.07 |
| BA3 | 20 | +26.4 | -47.2 | 374.1 | 66.5 | 0.468 | 0.57 | 1.12 | 1.03 +- 0.20 (3.0-3.9) | 1.06 |
| **BA4** | 21 | +37.3 | -63.2 | **378.2** | 66.0 +1.7/-1.8 | 0.468 +- 0.018 | 0.21 +0.48/-0.60 | 1.11 | 0.98 +- 0.20 (3.1-4.0) | 1.05 |
| BA5 | 22 | +43.4 | -69.9 | 377.3 | 65.7 | 0.468 | 0.50 | 1.11 | 1.02 +- 0.19 (3.1-4.1) | 1.04 |

- i (65.7-67.2), alpha (0.464-0.474), the masses and lambda_size (1.06-1.18) are robust to the drift description.
- The response lambda is not (0.2-1.0). A smooth drift can trade against the smooth rise and fall of f_hot.
- BA4 has the same parameter count as the per-FoV quadratic, is better by Delta lnL = +32, and has the highest
  marginalised likelihood.

## ADOPTED: XP chromatic shift + field-of-view drift BA4 (6 Dec 2026, post-freeze, local, not committed)

Baseline tag `xpfix_badrift4_fdxp`:
`joint_fit.py --fix-P 227.5494 --fd-xp results/xp_hotfrac_bb_E0.10.csv --fov-floors --free-lambda
 --chrom-xp results/nu_eff_xp_bb_E0.10.csv --xp-zero 0.030 --ba-drift 4 --nsteps 8000`.

**Baseline values.**
- alpha 0.468 +- 0.018 mas; i 66.0 (+1.7/-1.8); Omega 357.1 +- 1.3; lambda (response) 0.21 (+0.48/-0.60).
- Parallax 1.045 (raw), 1.100 +- 0.016 corrected; d = 909 +- 13 pc; 0.074 +- 0.025 mas (2.9 sigma) below the
  catalogue.
- f/sin^3 i = 0.439; M_WD = 1.13 / 1.30 / 1.41; M_RG for M_WD = 1.37: 1.05 +- 0.05.
- lambda_size 1.11 +- 0.22 (2.2-3.1 sigma below the WD value); combined 0.98 +- 0.20 (3.1-4.0 sigma).
- Floors 0.055 / 0.084 mas.

**Companion fits.**
- Fixed lambda: i = 65.4.
- BA4 without the XP shift: i = 66.1.
- Corrections sequence: none 62.7, XP only 63.3, FoV terms only 66.1, both 66.0.

**Appendix tests** (fast linear model; `drift_tests.py`).
- On T CrB the fast model gives i = 66.3, against 66.0 from the full fit.
- FoV terms: Delta chi2 = 355 for 6 parameters.
- The XP shift, given the FoV terms: 73 for 0 parameters. The residual correlation with cf then drops to rho = 0.02.
- A free cf quadratic on top: 9.4 for 3 (p = 0.024), with di = +1.3.
- Phase-locked terms: 1.6 / 2 and 3.6 / 4 (p = 0.46 for both). Alone they give 115 for 4 parameters, floor 0.113.
- Gate-4 offset: 2.1 (p = 0.15).
- Controls:
  - The four bluer stars: Delta chi2 2.5-7.8; floors unchanged.
  - The red M giant: Delta chi2 125; rms 35 uas against 95 for T CrB; same sense; within-transit colour error zero.
  - Spurious alpha 0.005-0.034 mas.
- Injection: without the FoV terms, i is biased by -0.7 to -1.4 deg at T CrB's geometry; with them, by <= 0.3 deg.

**EG And** (`ba4_Pfix` / `ba4_Pfree`): i 74.3 +- 2.7, alpha 0.562, P free 480.4 +- 1.2, floors 0.057 / 0.116.

**Lever arm, robustness.** lambda_response is 0.57 (BA3), 0.50 (BA5), 1.01 (per-FoV quadratic) and 0.22 (per-FoV
quartic). lambda_size is 1.06-1.18 across the same models.

**Paper.**
- The local Overleaf copy is fully updated: new Fig. 4 (`fig_systematics.py`), and §4.2 and Appendix B rewritten.
- The build is clean (17 pages; abstract 249 words).
- The co-author log is `overleaf/CHANGES_SINCE_FREEZE.md`.
- Not rerun: the physical-disc check (Mdot). It was computed at the old i, d and M_WD.

**Physical-disc check rerun at the BA4 geometry** (6 Dec): `xp_physfit.py --disc-mode physical --incl 66.0
--dist 909 --mwd 1.30` (tag `phys`; also `phys_m113` and `phys_m141`).
- chi2/pix 10.30, f_hot 17.6 % (both unchanged).
- Median Mdot 6.3e-7 (16-84 %: 4.0-8.9e-7) for M_WD = 1.30; 7.1e-7 and 5.6e-7 for M_WD = 1.13 and 1.41.
- RVS veiling beta = 1.31 +0.15/-0.16.
- Paper: "(6-7) x 10^-7", M_WD = 1.30, beta = 1.31.

## What Gaia's own papers say about the field-of-view drift (7 Dec 2026)

**Mora et al. 2026** (arXiv:2612.07907, basic-angle monitoring):
- The basic angle varies at the mas level: a 6-h oscillation, seasonal changes, source density, and jumps that
  cluster after refocusing and decontamination.
- Variations over weeks to years come from stellar data (ODAS/AGIS). Local variations are deferred to Hernandez et
  al. 2026.
- Everything in it is common to all sources. Our bluer controls, which share T CrB's scanning law, show no drift, so
  a global basic-angle error is excluded.

**Hernandez et al. 2026** (arXiv:2612.03167, DR4 astrometric solution):
- Sect. 2.3: in DR4, chromaticity is mostly absorbed by the ELSF/PSF calibration; `colour_factor_al` = C_w comes
  from there.
- The remaining linear and quadratic chromaticity is in the AGIS calibration: Table 3, effect 5, "AL large-scale
  colour". It is fitted per FoV x CCD x gate/WC x ~62-d granule, with Psi1 = nu - 1.43 and separate quadratic terms
  for the red and blue sides.
- App. B.2 / Fig. 26: the linear colour coefficients are similar across CCDs and partitions within a FoV, evolve in
  time and differ between FoVs. A colour error in this term is therefore FoV-dependent, time-variable and uniform
  across a transit's CCDs, so the within-transit test cannot see it. This is our drift's signature.
- Eq. 4: nu_used is a weighted mean of the Cycle-3 PhotPipe nu_eff and 1.43. Inverting it for T CrB
  (nu_err = 0.0025) gives a Cycle-3 PhotPipe nu_eff of 1.3304, so the shrinkage is negligible. Our raw synthesis is
  +0.012 relative to it over 2014.6-2017.4 (+0.031 relative to DR3).
- Sect. 8: DR5 is expected to improve the modelling of "colour- and AC-rate-related biases", including
  time-segment-specific ELSF components.

**Tests** (`scripts/fov_mechanism_test.py` -> `results/fov_mechanism_test.json`; fast model, XP shift removed;
chi2 at the BA4 floor of 0.069):
- Offsets only: 466.
- BA4: 187.
- Per-FoV coefficient x (nu_true - nu_used) from XP: 462. With coefficients linear in time: 234. This works only
  because the mean colour offset is nearly constant, so the term acts as a linear drift.
- Per-FoV coefficient x (G - <G>): 464; with time-linear coefficients: 433.
- On top of BA4: colour coefficients 2.4 for 2 parameters, magnitude 1.6 for 2.
- So the drift does not track T CrB's colour or brightness variations. It is a smooth FoV-difference drift.

**Drift amplitude vs assumed colour** (nu_used - 1.43):

| Star | nu_used - 1.43 | Drift rms |
|---|---|---|
| Bluer controls | +0.198, +0.073, +0.042, -0.035 | 4-7 uas (none) |
| Red M giant | -0.182 | 35 uas |
| T CrB | -0.100 | 95 uas |

Only stars on the red side drift. The amplitude is not monotonic in colour, however.

**Working hypothesis.** The drift is a residual error in DR4's colour calibration, which is FoV- and time-dependent
(AGIS effect 5 and/or the ELSF colour model), for sources whose spectra are poorly described by the single nu_eff
parametrisation calibrated on ordinary stars. Lindegren et al. 2021 warn that it may fail for atypical spectra.
- T CrB is a composite: M giant, a 9000 K continuum and emission lines. Its within-transit chromatic error
  (+0.023 relative to nu_used, which is PhotPipe's own value for T CrB) also shows that the LSF chromaticity "sees"
  a different colour from PhotPipe's nu_eff.
- The red M giant has an unusual molecular-band spectrum and a smaller effect.
- Not proven. A test would be the drift in other composite or peculiar sources (symbiotics, other M giants) with
  DR4 epoch astrometry.

## Ca II triplet emission in the RVS epoch spectra (7 Dec 2026)

**What was checked.** The claim from another session: "a 4-5 sigma Ca II emission excess on 2017-09-29, red peak at
about +100 km/s".

**Method.**
- `rvs_caii_epochs.py`: each epoch is put in the giant's rest frame and fitted, outside Ca II/P14/P17/N I, as
  p0 + p1 x + p2 D (a diluted median). The Ca II residual is integrated over +-250 km/s for all three lines.
- `rvs_caii_vs_fhot.py`: regression on the nearest XP f_hot.
- `rvs_caii_centroid.py`: emission-weighted centroid of the stacked profile.
- Figures: `figures/diag_rvs_caii_2017.png`, `diag_rvs_caii_vs_fhot.png`, `diag_rvs_caii_profiles.png`,
  `diag_rvs_caii_centroid.png`.

**Strength.**
- Formal errors (~1.3 km/s) are far below the epoch-to-epoch scatter (robust rms 25.5 km/s). Formal z-scores of
  ~40 are therefore meaningless.
- 2017-09-29 has two transits, with excesses of 55 and 62 km/s (robust z 1.9 and 2.1). It is not unique: 2016-05-31,
  2016-02-22 and 2016-06-09 are similar.
- Gaia gives no valid RV for either 2017-09-29 spectrum, so the orbit RV was used for the shift.
- The excess tracks f_hot: r = 0.89 over 88 epochs, slope 569 km/s per unit f_hot.
- 2017-09-29 has f_hot = 0.30 (up from 0.21 on 2017-09-03) and its excess is as predicted (residual z 0.3 and 1.0).
  The largest residuals are 2017-08-03 and 2017-12-08 (z 2.5-2.9), consistent with chance among 88 epochs.
- It is the brightest Gaia G of the mission (~8.55), and falls in AAVSO's seasonal gap.

**Shape.**
- On 2017-09-29 the emission is cleanly double-peaked, at -10 and +90 km/s relative to the giant, symmetric about
  +40 km/s. The WD's velocity relative to the giant then is +36.5 km/s (q = 0.72).
- Other high-f_hot epochs show broader, more single-humped excess, centred at 0 to +60 km/s.

**Motion.** The emission centroid follows the WD's velocity relative to the giant: Spearman 0.73, p = 1e-7, 40
epochs with excess > 10 km/s. The slope is 1.4 and the offset +24 km/s (redder than the WD at intermediate phases);
the phase sampling is clumpy.
- The Ca II emission therefore arises on the WD side, plausibly in the disc.
- Peak separation of ~100 km/s at i = 66 deg corresponds to v ~ 55 km/s, i.e. the outer disc near the WD's Roche lobe
  (~80 Rsun for M_WD = 1.3).
- This is not in conflict with lambda ~ 1: the lines are ~2 % of the G light, and Ca II is a small part of that.

**The paper's trailed figure** averages observed spectra in 25 phase bins across years, so this does not show.

**Status.** Not in the paper. It is in the tutorial (section 2.5 callout, two figures).

## Is λ ≈ 1 an artefact? Robustness tests (9 Dec 2026)

**Why test.** [Motivation referring to another system's unpublished analysis removed from this release.] `scripts/lambda_tests.py` (`results/lambda_tests.json`) uses a fast profile likelihood
of the adopted model (XP shift, BA4, per-FoV floors, P fixed). It reproduces the MCMC: λ_response = 0.22
(−0.38–0.70).

| Test | Result |
|---|---|
| Injection–recovery (T CrB's epochs, scan angles, f_hot, floors; 300 each) | injected 0 / 0.5 / 1.0 / 1.6 → recovered 0.05 / 0.46 / 0.96 / 1.56 (16–84 %: −0.64–0.50, 0.04–0.90, 0.58–1.30, 1.34–1.84). **No pull towards 1.** |
| Same, with noise in the fitted f_hot (σ = 0.0125, an upper limit from transit pairs < 0.5 d apart; real rms 0.045) | 0 / 1.0 / 1.6 → 0.02 / 1.02 / 1.52: negligible attenuation. If λ = 1, a recovered value ≤ 0.22 occurs in 3.7 % of realisations; if λ = 1.6, in none. |
| Profile of the real data | Δχ² = 0.15 at λ = 0, 2.9 at λ = 1, 12.6 at λ = 1.6 |
| Orbit amplitude in the low- and high-f_hot halves (geometry fixed) | ⟨f_hot⟩ 0.175 vs 0.244. Ratio 0.91 ± 0.055; predicted 1.00 / 0.92 / 0.85 for λ = 0 / 1 / 1.6. **Uninformative**: the f_hot range is too small. |
| Brightness-only response, 1 + k (x − ⟨x⟩) (no XP, no K) | k = 0.46 (0.06–0.84), i.e. λ ≈ 0.52 (0.07–0.88). λ = 1 at Δχ² 1.8, λ = 1.6 at 12.7. **Compromised for T CrB:** the giant's ellipsoidal variation (≈ 10 % in G) is as large as the whole x range (rms 0.10), and the test assumes a constant giant flux. |
| Size: f_hot needed for λ = 1.6 | (1 − a_phot/a_giant) = 0.232, so λ = 1.6 needs ⟨f_hot⟩ = 0.145, against 0.21 measured (1.45× lower). The RVS veiling would then read β ≈ 0.7, against 1.07 (+0.14/−0.13) measured (dilution-corrected 1.16). Excluded at ≈ 2.5–3σ. Variants: physical disc f_hot 0.176 → λ_size 1.32; E(B−V) 0.08–0.12 → 1.06–1.15; no parallax zero point → 0.91. |

**Conclusions for T CrB.**
- The method is not biased towards λ = 1 (injections), and noise in f_hot does not explain the low response.
- **"Not at the WD" is moderately robust.** The size test gives 2–3σ including the f_hot systematics, which the
  veiling test bounds. The response gives ≈ 3σ. The two are largely independent, so the paper's combined 3.1–4.0σ
  ("optimistic") stands.
- **"At the centre of mass" is not established by T CrB alone.**
  - The response prefers the giant side (0.22; λ = 1 is 1.7σ away). The size gives 1.11 ± 0.22. They differ by
    ≈ 1.6σ.
  - λ ≈ 1 is their weighted mean. Each alone allows 0.2–1.3.
  - T CrB's f_hot changes too little for a decisive response test.
- **Wording to check in the paper** (in co-author review; not edited):
  - The Summary (main.tex ~ l. 904) says the two independent measurements "both place the light-weighted centre of
    the hot light near the centre of mass". Strictly, the response only says "not at the WD", and leans to the
    giant side.
  - The abstract's "place the hot light near the centre of mass rather than on the WD" is fine if read as the
    combined value. The body (l. 721, 789) already says "light-weighted centre".
  - Suggested rewording for the Summary: "the size and the response of the orbit both place the light-weighted
    centre of the hot light well away from the WD; combined, near the centre of mass."
- [A comparison with another system's unpublished analysis is removed from this release.]

**Mass-ratio dependence (CK, 9 Dec).**
- The measured λ (size and response) is independent of q. Only the WD reference value is not: λ_WD = 1 + q =
  M_tot/M_WD.
- With f(m)/sin³i = 0.439: λ_WD = 1.40 / 1.50 / 1.61 / 1.71 for M_RG = 0.35 / 0.5 / 0.7 / 0.9 M☉.
- λ_WD = 1.2 would need M_RG ≈ 0.13 M☉ with M_WD ≈ 0.63, which is impossible for the giant, and for a recurrent
  nova with an 80-yr cycle, which needs M_WD ≳ 1.2.
- So the WD exclusion does not hinge on q within plausible masses. Its strength is set by the λ errors (2–3σ for
  each T CrB estimate), not by q.

## ADOPTED: revision after an external audit (15 Dec 2026, after submission)

An independent audit of the released repository (another AI system, commissioned by CK) raised six analytical points.
Each was re-checked here; the paper (Overleaf) and `CHANGES_SINCE_FREEZE.md` record what changed.

**Baseline tag `xpfix_badrift5_fdxp_q`:**
`joint_fit.py --fix-P 227.5494 --fd-xp results/xp_hotfrac_bb_E0.10.csv --fov-floors --free-lambda
 --chrom-xp results/nu_eff_xp_bb_E0.10.csv --xp-zero 0.030 --ba-drift 5 --nsteps 8000` (201 transits; see below).
- i 64.6 (+1.6/-1.7); alpha 0.464 +- 0.016 mas; Omega 357.5 +- 1.2; lambda_resp 0.55 (+0.38/-0.48).
- Parallax 1.045 raw, 1.101 +- 0.015 corrected; d = 908 +- 12 pc; 0.073 +- 0.024 mas (3.0 sigma) below the catalogue.
- f/sin^3 i = 0.454; M_WD = 1.16 / 1.32 / 1.44; M_RG for M_WD = 1.37: 1.01 +- 0.05. Floors 0.052 / 0.066 mas.

1. **Gate-10 transit 2015.40 (tid 31823143558222120).** Leave-one-out over all 202 transits (best fits from the
   old optimum): removing it raises lnL by 12.3 (next 2.0) and moves i by -1.30 deg (next 0.51; rms 0.15). Only
   gate-10 transit. Its colour factor (-2.7) and missing BP are NOT unusual (cf spans -5.8..+4.4; 72 transits lack BP;
   every transit has gate changes). Excluded by default in `joint_fit.load()` (EXCLUDE_TRANSITS) and in
   `chrom_tests.load_tcrb()`; `--keep-all-transits` restores 202. Scatter-weighted errors (max(sig, sig_scatter))
   only partly down-weight it (i 65.6 with it, 64.8 without).
2. **Drift model by BIC/AIC from the maximum likelihood** (`results/rev_model_comparison.json`; all 201 transits):
   dBIC rel. BA4: per-FoV quadratic +65.1, cubic +29.6, quartic +16.2; BA3 +17.6; BA5 -5.1; BA6 +0.2.
   AIC also prefers BA5 (-8.7). The old "marg" column (flat-prior marginal likelihood, logp_best) is not a valid
   model-comparison criterion. Spread across the six alternatives: i 64.7-66.4, alpha 0.464-0.471,
   lambda_size 1.11-1.21, lambda_resp 0.31-0.96. Fixed lambda: i 64.1.
3. **lambda (derived.py):** exact posterior tail probabilities (sample by sample against lambda_WD).
   Old chain reproduces the audit: corr(size, resp) 0.156; P(size < resp) 0.025; size 2.02/2.34/2.65 sigma.
   New: lambda_size 1.18 (+0.21/-0.19), P(>= WD) 4.5/1.7/0.9 % (1.7-2.4 sigma); lambda_resp: P < 0.03 %;
   size - resp = 0.64 (+0.50/-0.41), corr 0.13. The Gaussian combination is no longer used.
4. **Ca II (rvs_caii_centroid.py):** giant-frame rank correlation cannot separate gas at rest (moves as -v_RG in the
   giant frame) from gas moving with the WD. Barycentric: epochs rho 0.69 (n 40); bursts (gap > 5 d) rho 0.68,
   p = 0.015 (n 12), slope 1.84 (16-84: 1.35-2.42); expected 1 (WD), 0 (at rest), -1.39 (giant).
5. **UV error scaling (uv_reddening.py --err-scale):** 1.25 / 2.5 / 4 -> 22 / 25 / 28 accepted fits, medians
   0.102 / 0.101 / 0.100 (visits weighted equally 0.116 / 0.102 / 0.104).
6. **Parallax zero point:** ESA's calcZ (A48_CY31) for T CrB gives Z = -0.0558 mas, formal eZ = 0.0016 mas;
   modelling errors (not included) are "considerable" per its documentation. Not propagated; stated in a footnote.
7. **Minor:** Omega/omega wrap periodically (no walls); lambda lower bound -4; gaiaxpy paths from the package;
   rvs_veiling P14/N I masks now in vacuum (no pixel changed: beta 1.074 unchanged; the audit's 1.13 does not
   reproduce); fig_systematics shows bins with < 3 transits as open symbols; DR4_CATALOGUE_CHECK.md V745 Sco fix.
8. **Fast-model tests with BA5 (drift_tests.py):** drift dchi2 434 (7 terms); fixed XP shift dchi2 88; free cf
   quadratic 11.8 for 3 (p = 0.008, di +1.2); phase harmonics 6.4 for 2 (p = 0.04) and 6.5 for 4 (p = 0.17),
   di +0.15/+0.25. Injection: with the FoV terms, i bias -0.1..-0.5 deg independent of k; without, -0.7..-1.0 for k = 1-2.


## Referee revision (28 Dec 2026)

Work done for the revision; see `overleaf/CHANGES_SINCE_FREEZE.md` for the text changes.

- **Masses from the CHARA diameter** (`giant_radius.py`). theta = 2 varpi a_RG (1+q) r_L(q) for a Roche-filling giant; per-epoch
  correction of the limb-darkened-disc diameters of Norris et al. (2026) from simulated visibilities at our i and Omega (1.04-1.10 near
  quadrature, 0.98 near conjunction). H band: theta_vol = 0.677 +- 0.04 mas, R = 66 +- 4 Rsun, M_RG = 0.74 (+0.13/-0.12),
  M_WD = 1.19 (+0.10/-0.09), P(M_WD > 1.35) = 5 per cent. K band 2023: 0.99, 1.36. Hour angles of the observations are assumed.
- **Light centre of the distorted giant** (`giant_photocentre.py`): di = +0.5 to +0.6 deg (T ~ g^0.08), +0.2 (g^0.25); d(lambda_size) < 0.1.
- **Inclination robustness** (`inclination_robustness.py`): FoVs alone 67.2 / 65.0; halves 63.8 / 65.7; one year out 63.7-66.3; visit
  bootstrap +2.1/-2.3; injecting per-FoV cubic/quartic drifts biases the baseline fit by -1.4 to -1.5 deg (-0.3 with its own shape). Adopted syst. +-1.5 deg.
- **Jumps at decontaminations/refocus** (`drift_steps.py`; El-Badry et al. 2026, OpenOrbit App. C): i = 64.9-65.4 deg, all worse than the
  polynomial (dBIC >= 19); jumps on top of poly5: -214 +- 90, -1 +- 67, -116 +- 83 uas (dchi2 = 7.4 for 3).
- **Ca II** (`caii_phase.py`, `fig_caii.py`): bursts were mis-grouped because the epochs were not time-sorted (fixed also in
  `rvs_caii_centroid.py`); free phase: maximum at 0.85 +- 0.03, i.e. it lags the WD by 0.10 +- 0.03.
- **CCD selection** (`ccd_selection_test.py`) rerun with the current baseline: di = -0.4 deg, lambda_response 0.54 -> 1.04.

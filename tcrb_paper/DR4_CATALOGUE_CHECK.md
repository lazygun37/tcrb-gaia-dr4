# What Gaia DR4 itself publishes for T CrB (checked 3 Dec 2026)

**Question.** Does the general DR4 release (catalogue tables, documentation, DPAC papers) already contain an orbit, a VIM solution or anything else that overlaps with our analysis (`RESULTS.md`)?

**Short answer.**
- **No orbit of any kind.** T CrB is in none of the 15 non-single-star tables, `RvsTwoBodyOrbit`, or the Performance Verification orbit tables.
- **No VIM solution** in `NssVimFl`.
- **Nothing in the documentation or DPAC papers** mentions T CrB.
- **Closest overlap:** the variability pipeline's long-period-variable (LPV) model, which fits T CrB's epoch RVs with a 227.7 d sinusoid of 23.9 km/s. That is in effect the giant's RV curve, published as a variability model.
- **One diagnostic flags the astrometric periodicity:** `SpuriousSignal` detects it at 226 d.

## 1. Catalogue scan

Script: `scripts/catalogue_scan.py`. Rows found are saved in `data/catalogue_scan/`.

- All 132 products on the DR4 bulk-download server were listed, apart from the Solar_system and Simulation folders.
- Each product was searched for source_id 1220110705972528512 by reading only the row groups whose source_id range covers it.
- **Not checked by source_id (25 products):**
  - 3 Auxiliary products are not source-indexed (BamObservation, OnboardDetectionAfXp, OnboardDetectionRvs).
  - 22 have no `source_id` column (maps, neural-network tables) or use non-HEALPix crowded-field regions.
  - The ones with other id columns were checked by hand: `AlertsMixedinSourceids`, `ScienceAlerts`, `GbmsMultiples` and `CrowdedFieldSourceEnvironmentMatch` have no T CrB match. T CrB also has no Gaia Science Alert.

**T CrB is in 35 of the 107 products that could be checked.**

| Kind | Products |
|---|---|
| Source-level | GaiaSource, GaiaSourceWithRv, All-source Astrometry/Flags/Photometry/Rvs, Dr3Neighbourhood, SpuriousSignal, ResidualImage |
| Astrophysical parameters | ApChem, ApClass, ApEmission, ApRvs, ApXp, ApXpSupp, McmcSamplesGspPhot |
| Spectra | RvsMeanSpectrum, XpContinuousMeanSpectrum, XpSummary |
| Variability | VariSummary, VariClassifierResult (4 classifiers), VariClassifierFeature, VariGvdClassifierFeature, VariUnsupervised, **VariLongPeriodVariable**, VariRadVelStatistics, VariEpochFlags (227) |
| Epoch data | EpochAstrometryGoldenSample (230), EpochImageGoldenSample (230), EpochPhotometry (227), EpochPhotometryCcdGoldenSample (227), XpEpochSpectrumGoldenSample (227), XpEpochCrowdingGoldenSample (197), RvsEpochParametersSingle (89), RvsTransitDescription (135) |

**Not in:**
- **Non-single stars (all 15 tables):** NssTwoBodyOrbit(+Supp), NssMultipleOrbits(+Supp), NssNonLinearSpectro, NssAccelerationAstro(+Supp), NssMasses(+Supp), NssMultiplicity, NssResolvedPair(+Supp), **NssVimFl**, NssEpochFlags, OpticalPair. For NssVimFl this was checked directly: the one file covering T CrB's sky region (region 2013) holds a single VIM solution, for 1224912891725625984.
- **Spectroscopic orbits:** RvsTwoBodyOrbit, RvsEpochParametersDouble.
- **Performance Verification:** all orbit and multiple-system tables (RvCombinedOrbitalSolutions, RvConstrainedSingle/MultipleSystems, BhTwoBodyOrbit, ResolvedPairOrbit, the NssOrbitalAlternativeValidationCriteria tables, Gbms).
- **Variability classes:** VariEclipsingBinary, VariCompactCompanion and the other class-specific tables.
- **Other:** ApHot, ApXpEpoch, ApRvsEpoch, BrightSource tables, crowded fields, extragalactic tables.

## 2. What the T CrB rows say

**GaiaSource**
- `non_single_star` = 0 (this column is in `AllSourceFlags`), RUWE = 1.85, astrometric excess noise = 0.24 mas. The DR4 parallax of 1.118 mas comes from a single-star solution, which absorbs part of the orbit; our baseline orbit fit gives 1.050 ± 0.018 (1.106 after the parallax-bias correction Z = −0.056 mas, which applies to both).
- Paper Table A1 is generated from these rows by `scripts/tab_catalogue.py`. It also lists the single-star astrophysical parameters: GSP-Phot (T_eff 3685 K, log g 1.26, [M/H] +0.80, A₀ = −0.10, distance 810 pc), GSP-Spec calibrated (3422 K, 1.15, −0.04), and FLAME radius/luminosity/mass from XP (46 R☉, 351 L☉, 1.19 M☉) and from RVS (69 R☉, 588 L☉, 1.02 M☉). All of these are contaminated by the hot light and use the single-star parallax.
- `nu_eff_used_in_astrometry` = 1.3305 μm⁻¹, the fixed value whose time-dependent error we model (`RESULTS.md` §2a).
- Mean RV −14.49 ± 2.16 km/s (`all_source_rvs`, renormalised GoF 316). This is biased: the systemic velocity is −28.2.
- `rv_used_in_astrometry` = −4.46 km/s (the DR3 value). Its effect via perspective acceleration is negligible.
- `phot_variable_best_class` = SYST.

**VariLongPeriodVariable.** This is the relevant overlap: a multi-frequency harmonic model of the epoch G/BP/RP photometry and of the epoch RVs.
- **RV:** dominant term P = 227.68 ± 0.36 d, amplitude 23.87 ± 0.09 km/s, mean −28.21 ± 0.05 km/s.
  - P/2 harmonic: 0.68 ± 0.06 km/s.
  - Further terms at 136, 433 and 216 d, each about 0.4–0.5 km/s (jitter or pulsation).
  - This matches our Gaia RVS orbit (K = 24.21 ± 0.09 km/s, γ = −28.20). It is a sinusoid fit, not an orbit solution: no T₀ is reported as such, and there's no mass function and no combination with the astrometry.
  - The significant P/2 harmonic in the RVs is worth a look. For a Keplerian orbit it would imply e ≈ 0.03, against Hinkle+25's e = 0.007, so it is more likely tidal or irradiation distortion of the giant's line profiles.
- **Photometry:** dominant term 114.06 d, the ellipsoidal half-period. Amplitudes are 0.122 mag (G), 0.107 (RP) and 0.122 (BP), plus 57, 75, 55, 38 and 27 d terms.
- `chemical_type` = O; `score_lpv` = 4.

**VariClassifierResult.** Best class SYST with probability 0.92 (one-versus-rest classifier); prob_lpv = 0.96. **`used_in_training` = True:** T CrB is one of the classifier's labelled symbiotic training stars.

**SpuriousSignal.** Gaia's diagnostic table for periodic signals:
- `astro_circ_freq` = 0.004425 d⁻¹, i.e. **P = 226.0 d**, with log₁₀ FAP = −31.6. This is a circular-orbit-like periodicity detected in the epoch astrometry (173 observations), and it is a diagnostic, not a solution.
- `phot_g_freq` = 0.008756 d⁻¹ (P = 114.2 d, log₁₀ FAP = −52), the ellipsoidal signal.
- There is some scan-angle dependence in photometry and astrometry (3–5σ).

**ApEmission.** The emission-line classifier (ESP-ELS) labels T CrB a T Tauri star (0.67; dMe 0.22). This is a misclassification, but it shows Hα emission was detected. No activity index or Hα EW is given in this table.

**VariRadVelStatistics.** 86 RVs, range −52.7 to −2.8 km/s, standard deviation 16.1 km/s.

## 3. Documentation and papers

This was done by a sub-agent on 3 Dec 2026; its working copies are in the session scratchpad.

- **DR4 online documentation:** all 921 HTML pages were searched for "T CrB", "T Coronae", the source_id, "recurrent nova" and "symbiotic". There are no hits for T CrB. "Symbiotic" appears only as the SYST classifier class and a citation of Merc et al. 2026.
- **ESA DR4 pages:** release pages, 20 DR4 story pages, image galleries. Nothing.
- **DPAC/Gaia Collaboration DR4 papers on arXiv:** full text of about 30 papers (2612.026xx–2612.04xxx plus earlier DR4 papers), including the epoch RVS/RV paper (2612.04042), the RV time-series statistics paper (2612.02866), the variability classification paper (2612.02893) and Merc et al. on symbiotic candidates (2612.03528). None mentions T CrB.
- **Not yet checkable:** DPAC papers announced on the DR4 papers page but not yet on arXiv. The most relevant is "Single-lined spectroscopic binaries and multiple systems" (combined astrometric + spectroscopic orbits). The others are "Astrometric binaries", "Processing of emission-line stars", "Long-period variables" and "Content and properties". Their pipelines' documentation chapters don't mention T CrB, and the catalogue has no NSS solution for it, so these papers are unlikely to feature it, but this is unverified.
- **Non-DPAC papers:** no DR4-based T CrB paper on arXiv as of 3 Dec 2026. The latest T CrB papers (2609.28191, 2609.06201) predate DR4. (2610.37414, listed here originally, is about V745 Sco, not T CrB; corrected 15 Dec 2026.)

## Implications for the paper

1. Ours would be the first orbit of T CrB from Gaia: astrometric, combined with RVs, with a mass function and inclination. DR4 has no NSS solution, probably because of the chromatic excess noise (RUWE 1.85) or because the source failed NSS acceptance criteria.
2. We should cite the DR4 LPV RV model as an independent Gaia-pipeline measurement of the RV semi-amplitude (23.87 ± 0.09 km/s, compared with our K = 24.21 ± 0.09). We should also mention the `SpuriousSignal` 226 d astrometric periodicity flag.
3. Worth looking into: the P/2 RV harmonic of 0.68 km/s.
4. Recheck the unreleased DPAC papers (especially the SB1/combined-orbit paper and the LPV paper) when they appear on arXiv.

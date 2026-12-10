# T CrB as seen by Gaia DR4: analysis code and data

Everything needed to reproduce the paper "The orbit of the recurrent nova T Coronae Borealis as seen by *Gaia* and analysed with *Claude*" (Knigge et al.,
in prep.). `RESULTS.md` is the running record of all results, tests and decisions (newest material at the end of
each section); `DR4_CATALOGUE_CHECK.md` documents what the DR4 catalogue itself contains for T CrB.
The paper source lives in a separate Overleaf git repository (cloned locally as `overleaf/`, not tracked here).

Run everything from the repository root with `PYTHONPATH=.` and the miniforge Python (`~/miniforge3/bin/python`;
numpy, scipy, pandas, astropy, matplotlib, emcee, corner, GaiaXPy 3.0.0). Figures are written to `figures/` and,
when `overleaf/` exists, also to `overleaf/figures/`; LaTeX tables are written to `overleaf/`.

## Data (`data/`)

| Path | Content | Source |
|---|---|---|
| `EpochAstrometryGoldenSample.parquet`, `RvsEpochParametersSingle.parquet`, `RvsEpochSpectrumGoldenSample.parquet`, `XpEpochSpectrumGoldenSample.parquet`, `EpochPhotometryCcdGoldenSample.parquet`, `RvsTransitDescription.parquet` | T CrB's DR4 epoch data | `scripts/fetch_dr4.py` (DR4 bulk server) |
| `catalogue_scan/` | T CrB's rows in every DR4 product that contains it | `scripts/catalogue_scan.py` |
| `controls/`, `cone4deg_*.parquet` | control stars near T CrB (epoch astrometry; cone for templates) | `scripts/chrom_tests.py`, `scripts/fetch_templates.py` |
| `templates/` | epoch XP spectra and photometry of the giant template stars | `scripts/fetch_templates.py` |
| `omega_test/`, `omega_test_candidates.parquet` | six DR4 AstroSpectroSB1 binaries for the Ω-convention test | `scripts/omega_convention_test.py` |
| `control_egand/` | EG And: DR4 epoch astrometry, RVS RVs, gaia_source and NSS rows | `scripts/control_egand.py` |
| `hinkle2025_*.{txt,csv}`, `rv_hermes_planquart2025.csv` | literature RVs (Hinkle et al. 2025 compilation; HERMES) | ApJ 983, 76 machine-readable table |
| `passbands/` | official DR4 G/BP/RP passbands v3.5 | ESA (cosmos.esa.int/web/gaia/dr4-passbands) |
| `xpcal/` | T CrB's calibrated mean XP spectrum and sampling | GaiaXPy |

Not tracked (regenerable or public; see `.gitignore`):
- `data/xpcal/xp_response_dr4.npz` (8.7 MB): run `python tcrb_paper/scripts/xpfwd.py build`.
- `data/hst/` (22 MB): HST/STIS E140M/E230M coadds of programme 16486, visits 02 and 52, from MAST.
- `data/nss_two_body_region20.parquet` (19 MB): DR4 NssTwoBodyOrbit for the sky region around T CrB.
- AAVSO and ASAS-SN light curves in `../lightcurves/raw/T_CrB/`: `scripts/fetch_aavso_tcrb.py` (full AAVSO record,
  public VSX interface), `../lightcurves/fetch_aavso.py` and `../lightcurves/fetch_surveys.py` (ASAS-SN Sky Patrol).
- MCMC chains of non-baseline fits (`results/chain_*.npy`, `results/derived_*.parquet`): rerun `joint_fit.py`
  with the tag's options (see `results/joint_<tag>.json` and `logs/<tag>.log`).

## Main analysis

| Step | Script | Output |
|---|---|---|
| Joint astrometric + RV fit (baseline tag `fixP_chrom2_fdxp_fov`) | `joint_fit.py --fix-P 227.5494 --chrom 2 --fd-xp tcrb_paper/results/xp_hotfrac_bb_E0.08.csv --fov-offset --fov-floors --free-lambda --nsteps 8000 --tag fixP_chrom2_fdxp_fov` | `results/joint_<tag>.json`, `chain_<tag>.npy`, `derived_<tag>.parquet` |
| Derived quantities (zero-point-corrected parallax, masses, lever arm λ from size and response) | `derived.py` | `results/derived_summary_<tag>.json` |
| λ across chromatic models (free-λ fits with quadratic, yearly and cubic chromatic terms) | `lever_arm_lambda.py` | stdout |
| Gate changes vs the chromatic term | `gate_test.py` | `results/gate_test.json` |
| Giant template family (nearby unreddened M giants, DR4 XP) | `giant_family.py` | `data/templates/giant_family.npz` |
| Hot-light fraction from the epoch XP spectra (forward model; giant colour fitted, blackbody hot continuum) | `xpfwd.py`, `xp_physfit.py --disc-mode bb --E 0.08 --tgrid 3000,3500,4000,4500,5000,5500,6000,7000,8000,9000,10000,12000,15000,20000,30000,50000 --tag bb_E0.08` | `results/xp_hotfrac_bb_E0.08.*` (input to the joint fit) |
| Giant-template systematics (each nearby giant as the template; RVS-weighted) | `xp_physfit.py --giant-star`, `rvs_veiling.py --tag starsbb`, `giant_systematics.py` | `results/giant_systematics.json` |
| RVS veiling test of the XP decomposition (line-depth scale vs predicted 860-nm hot fraction) | `rvs_veiling.py` | `results/rvs_veiling.{json,csv}` |
| Physical (viscous) disc: systematics check and implied accretion rate | `xp_physfit.py` (default `--disc-mode physical`) | `results/xp_physfit_phys*.json` |
| UV reddening from the 2175 Å bump | `uv_reddening.py` | `results/uv_reddening*.{json,csv}` |
| Eclipse geometry, XP conjunction check | `eclipse_geometry.py` | `results/eclipse_geometry.json` |

## Tests and checks

| Test | Script | Output |
|---|---|---|
| Chromatic model: control stars, injection–recovery, phase terms | `chrom_tests.py` | `results/chrom_tests.json`, `results/chrom_injection.csv` |
| Excess-noise diagnostics; field-of-view systematics | `noise_diag.py`, `fig_bursts_diag.py` | `results/transit_residuals_*.csv`, `figures/diag_bursts.*` |
| AGIS CCD selection | `ccd_selection_test.py` | `results/ccd_selection_test.json` |
| Ω sign convention vs DR4 combined orbits | `omega_convention_test.py` | `results/omega_convention_test.csv` |
| End-to-end control on EG And | `control_egand.py` | `results/control_egand.json` |
| DR4 catalogue content | `catalogue_scan.py` | `data/catalogue_scan/`, `DR4_CATALOGUE_CHECK.md` |
| Is λ ≈ 1 an artefact? (injection–recovery incl. noisy f_hot, low/high-f_hot halves, brightness-only response, size systematics) | `lambda_tests.py` | `results/lambda_tests.json` |

## Paper figures and tables

| Paper | Script | File |
|---|---|---|
| Fig. 1 light curve | `fig_lc.py` | `figures/lightcurve.pdf` |
| Fig. 2 radial velocities | `fig_rv.py` | `figures/rv.pdf` |
| Fig. 3 RVS spectra | `fig_rvs.py` | `figures/rvs_spectra.pdf` |
| Fig. 4 astrometric orbit | `fig_orbit.py` | `figures/orbit.pdf` |
| Fig. 5 posterior | `fig_corner.py` | `figures/corner.pdf` |
| Fig. 6 UV reddening | `fig_uv.py` | `figures/uv_reddening.pdf` |
| Fig. 7 XP decomposition | `fig_xp_fwd.py` | `figures/xp_decomposition.pdf` |
| Table 1 fitted parameters | `tab_params.py` | `overleaf/tab_params.tex` |
| Table A1 DR4 catalogue values | `tab_catalogue.py` | `overleaf/tab_catalogue.tex` |
| Tables B1, B2 chromatic tests | `tab_chrom_tests.py` | `overleaf/tab_controls.tex`, `overleaf/tab_injection.tex` |
| Table C1 EG And control | `tab_control.py` | `overleaf/tab_control.tex` |

Table 2 (literature reddening) is written directly in the paper source; its sources are listed in `RESULTS.md`.

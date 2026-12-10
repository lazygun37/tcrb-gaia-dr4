# The orbit of the recurrent nova T Coronae Borealis as seen by *Gaia*: code, data and transcript

Analysis code, data extracts and results for Knigge et al., *The orbit of the recurrent nova T Coronae Borealis as seen by Gaia
and analysed with Claude* (submitted to MNRAS). Everything for the paper is in [`tcrb_paper/`](tcrb_paper/README.md),
which describes the data, the scripts and how to rerun them.

| Path | Content |
|---|---|
| `tcrb_paper/` | scripts, DR4 data extracts, MCMC chains of the baseline fit, derived tables, figures, and `RESULTS.md` (the running record of all results, tests and decisions) |
| `tcrb_paper/transcript/` | how the paper was produced: the complete transcript of the Claude Code sessions (`tcrb_transcript.html`, a single self-contained page; download it and open it in a browser) and a short summary written by Claude (`SUMMARY.pdf`) |
| `tcrb_paper/tutorial/` | an illustrated primer on Gaia epoch astrometry and the models used in the paper, written for the co-authors |
| `dr4triples/` | the parts of our wider Gaia DR4 pipeline that the paper's scripts use (orbit-fitting maths, DR4 bulk-server access, epoch-data loaders) |
| `output/gaiadr4/dayzero/epoch/T_CrB_transits.csv` | T CrB's DR4 epoch-astrometry transits as extracted by the "Day 0" pipeline |
| `lightcurves/fetch_aavso.py`, `bin/export_sessions.py` | helpers used by `tcrb_paper/scripts/fetch_aavso_tcrb.py` and `tcrb_paper/transcript/build_transcript.py` |

Run scripts from the repository root with `PYTHONPATH=.`, e.g. `PYTHONPATH=. python tcrb_paper/scripts/joint_fit.py --help`.
Figures go to `tcrb_paper/figures/`; the table scripts (`tab_*.py`) write LaTeX to `tcrb_paper/overleaf/` (the paper source, not included here), so create that folder first if you want to rerun them. The scripts need Python 3.10+ with numpy, scipy, pandas, pyarrow, astropy, matplotlib, emcee, corner, pyyaml, requests and
GaiaXPy 3.0.0.

This repository was extracted from the private project repository on 9 December 2026; the paper's analysis history
is recorded in `tcrb_paper/RESULTS.md` and in the session transcript rather than in this repository's git history.

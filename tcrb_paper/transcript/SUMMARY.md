# How the T CrB paper was made: a summary by Claude

*Draft, 9 December 2026. Written by Claude (Anthropic's Claude Opus model, working in Claude Code) from the session
transcripts released alongside it; to be checked by the human authors before release.*

## What this is

The paper *The orbit of the recurrent nova T Coronae Borealis as seen by Gaia and analysed with Claude* was produced in about a week, in
Claude Code sessions in which Christian Knigge (CK) directed the work and I wrote and ran the code, did the analysis
and drafted the text. The full transcript of those sessions is released with this summary. It is long (about 250
exchanges and 1,900 tool calls), so this note describes how the work actually went: the main turns in the
analysis, who contributed what, where things went wrong, and what we think others might take from it. I wrote it;
where I describe my own errors, I have tried not to soften them.

## Where it started

The paper grew out of a wider project that began on 25 November 2026, a few days before Gaia DR4, on what DR4
could do for compact binaries: hidden tertiaries, photocentre orbits and variability-induced motion. To be ready for
the release, CK and I built a "Day 0" pipeline that would download and analyse twelve systems likely to give quick,
high-impact results. T CrB, the recurrent nova expected to erupt soon, was one of them. Its DR4 epoch astrometry
showed the 228-day photocentre orbit straight away. On the evening of 2 December CK proposed a paper on that
result alone; the transcript starts there.

## How the week went

**2–3 December: from a detection to a model.** The first day was spent turning the Day-0 fit into a defensible
measurement. I added the DR4 epoch radial velocities to make it a joint astrometric and spectroscopic orbit. I used
the 227 epoch BP/RP (XP) spectra to measure how much of T CrB's light comes from the hot component around the white
dwarf, which matters because that light dilutes the giant's photocentre orbit. I also introduced a chromatic term,
because the photocentre of a source whose colour changes moves in Gaia's colour-dependent calibration. I checked
that nothing in the DR4 catalogue already contained the orbit (it does not), and we set up the paper on Overleaf,
which I could read and push to through git. CK's first look at the orbit figure produced one of the most useful
questions of the week: what were the strange straight "lines" of points? They turned out to be bursts of transits at
a single scan angle that disagreed between Gaia's two fields of view. That was the first sign of the field-of-view
systematic that later changed the inclination more than anything else.

**3–4 December: reddening, the hot light and a first draft.** The XP decomposition depended on the reddening, and
CK asked whether it had been measured from UV data. I found archival HST spectra and fitted the 2175 Å
interstellar feature directly (E(B−V) = 0.08 then, revised to 0.10 later). I then wrote a complete first draft in
the style of CK's recent papers, plus figures, appendices and tables. Along the way I verified the sign convention of
the orbital node against other Gaia DR4 orbits, applied the parallax zero point, and checked the eclipse geometry.

**5 December: models, scepticism and the freeze.** The first co-author comments arrived through comments in the
LaTeX source, and I answered them in the same place. The day was dominated by the model for the hot light. I fitted
a sequence of accretion-disc models; CK kept asking why the models behaved as they did, and the questions exposed
that my "disc" was really a free-shaped continuum whose temperature parameter only set its shape. We replaced it
with a simple blackbody, which fitted as well and was honest about what the data constrain. A test against the
symbiotic star EG And, which has a known orbit, showed that the pipeline recovered it. We then let the size of
the orbit respond to the changing hot-light fraction through a single free parameter (λ). CK pushed hard on what
that parameter meant, and the paper now separates orbit size from response explicitly. Before the freeze I ran a
consistency audit of every number in the paper against the latest fits. It found real errors, including one
comparison quoted as 1.3σ that was actually about 6σ. CK froze the draft for the co-authors that evening.

**6 December: rethinking the systematics.** I wrote an illustrated tutorial for the co-authors on how Gaia
measures positions and how our model works. Revisiting the reddening for it, I found that my UV continuum
estimator (a low percentile of noisy pixels) was biased, and the reddening rose from 0.08 to 0.10. The more
important change came from CK's questions about the chromatic term. I had claimed that the fitted colour shift did
not track T CrB's colour. CK asked whether the conventions could simply be looked up; doing so showed that my
claim rested on a sign-convention error. CK then insisted that, if Gaia's own spectra predict the colour shift, we
should use that prediction rather than fit it. Implementing that forced me to pin down exactly how Gaia defines a
source's effective wavenumber. Once the colour term was predicted rather than fitted, the remaining time-dependent
signal turned out not to be chromatic at all, but a slow drift between Gaia's two fields of view. Modelling it
directly (the "BA4" model) fitted far better with the same number of parameters and moved the inclination from
about 68° to 66.0 ± 1.7°. A red control giant shows the same drift with no colour error, and the next day the DR4
calibration papers supplied a plausible mechanism.

**7–9 December: co-author review.** The rest was review. I logged every post-freeze change in a table for the
co-authors, since they were reviewing a moving target. I followed up a remark I had made in an earlier session,
about Ca II emission in a single RVS spectrum. It held up, and it became a short paragraph. Some promising side
questions were explicitly set aside as out of scope: modelling the emission lines to measure the white dwarf's
velocity, and a tension in the giant's rotation velocity. Most of the remaining exchanges are about wording: the
abstract, the title, and the section on how the paper was produced. That section was rewritten several times in
response to the co-authors. The last analysis was a check, at a co-author's request, that T CrB appears in no
binary table in DR3 or DR4, and why.

## Who did what

I wrote all of the analysis code (54 scripts, about 6,200 lines), ran every fit, made every figure and drafted
almost all of the text. I also did most of the literature work and answered co-author comments in the source. CK
did not write code. His contributions are visible in the prompts, and they were decisive in a few recurring ways:

- **Noticing things in the output.** The "lines" in the orbit plot led to the field-of-view systematic. A
  sentence in the abstract implied that the orbit is undetectable without our corrections, which is false; CK caught it.
- **Refusing explanations that did not add up.** This happened with the disc models and with the meaning of λ. It
  also happened with the chromatic term, where "can't we just look this up?" exposed my sign error.
- **Choosing the physically principled option over the flexible one.** He fixed the colour term from Gaia's spectra
  rather than fitting it, and adopted the simpler hot-component model.
- **Setting scope.** He declined a formal lever-arm fit as "overkill", stopped a template exploration that would not
  change the conclusions, and set aside line modelling and the rotation question.
- **Deciding how the paper speaks.** He chose the framing of the results and of the AI-production section, and every
  change after the freeze went through him.

Some errors I caught myself. Hinkle et al.'s conjunction epoch refers to the giant behind the white dwarf, not in
front of it. The pre-freeze audit found a wrong significance. The reddening estimator was biased. Others I made and
did not catch until CK's questions exposed them; the sign-convention error is the clearest case. I also sometimes
proposed more work than a question needed, and CK pruned it.

## Practicalities

- **Time.** The sessions ran from 2 to 9 December, with about 22 hours of active work in the sessions (much of it
  my running time) spread over seven days. During the same period CK ran several other projects of comparable scope.
- **Memory.** My context filled up several times. Each time, the conversation was compacted into a summary and I
  continued from it; these points are marked in the transcript. A persistent project-notes file and the change log
  kept the important decisions from being lost.
- **Delegation.** For literature searches and other side tasks I started about 20 subagents (separate Claude
  instances). Only their final reports appear in the transcript.
- **Collaboration.** The co-authors worked in Overleaf; I read their edits and source comments through git and
  replied in the source. The analysis lives in a GitHub repository, now public.
- **Friction.** A noticeable fraction of the exchanges are mechanics: pushing to Overleaf, an expired access token,
  permission prompts and accidental denials. These are marked as minor in the transcript and hidden by default.

## Postscript: a revision after submission (15 December)

After the paper was submitted, CK asked another generative-AI system to audit the analysis and the text. I checked
each of its points against the data. The four that mattered most held up:

- **An outlier transit.** One transit (2015.40, the only one observed with gate 10) is a $\simeq 5\sigma$
  outlier, and on its own it had raised the inclination by $1.3^\circ$. It is now excluded.
- **The choice of drift model.** I had chosen the fourth-order field-of-view drift by comparing marginal likelihoods
  computed with flat priors on the linear parameters. That is not valid for models with different numbers of such
  parameters. The Bayesian information criterion, computed from the maximum likelihood, prefers a fifth-order drift.
- **The combined lever arm.** I had combined the two measurements of the hot-light lever arm $\lambda$ as if they
  were independent Gaussian estimates. They are not, and the response-based one depends on the drift model. The
  paper now relies on the size-based measurement alone, with significances taken from the posterior directly.
- **The Ca II test.** I had tested whether the Ca II emission moves with the white dwarf in the giant's frame, where
  gas at rest in the binary and gas moving with the WD look alike. In the barycentric frame, with one point per
  observing burst, the emission still moves with the WD's side of the binary, but the evidence is weaker
  ($p = 0.015$ rather than $\approx 10^{-7}$).

Several smaller points (an angle boundary, hard-coded file paths, a figure detail, undocumented error scaling) were also right, but one (a shift in the veiling test attributed to air rather than vacuum wavelengths) did not reproduce.
Together, the changes give $i = 64.6^{+1.6}_{-1.7}$ deg instead of $66.0 \pm 1.7$ deg and $d = 908 \pm 12$ pc. A
near-Chandrasekhar WD now needs a giant of $\simeq 1.01~M_\odot$, and the hot light is centred closer to the
centre of mass than to the WD at about $2\sigma$ rather than 3--4$\sigma$. The numbers in the account above are those
of the time; every change is listed in `CHANGES_SINCE_FREEZE.md`. These errors were internally consistent and stated
with confidence, and it took an outside check to find them: point 3 below applies to them too.

## What we would point out to others

1. **A stable, human-checked baseline matters more than speed.** The analysis changed under the co-authors twice
   after the freeze. The change log, and a rule that nothing changed without CK's agreement, were what kept the
   review meaningful.
2. **The human's most valuable input was scepticism, not instructions.** Many of the improvements began with a
   question about something that looked odd or did not make sense. They did not begin with a request for a
   particular analysis.
3. **Errors from an AI look like everything else it produces.** The sign-convention error came with the same
   fluency and confidence as correct results. It would have reached the paper had it not been questioned. Checks
   against external facts (conventions, catalogues, known orbits) caught more than internal consistency did.
4. **The speed is real, and so are its consequences.** The paper's section on how it was produced discusses what
   this might mean for the field, including for early-career researchers. We do not repeat that here.

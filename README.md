# HR 8799: does Gaia DR4 support the fifth companion proposed from DR3?

> **Status (20 December 2026): draft, not peer reviewed, and not checked by any astronomer.** The analysis code and text were produced with AI systems. Please treat the numbers as provisional. Corrections are welcome: open an issue.

## BLUF

Lagrange et al. (2026, [arXiv:2609.20996](https://arxiv.org/abs/2609.20996)) proposed from Gaia DR3 that the star HR 8799 has a fifth companion, most likely of about 10-15 Jupiter masses (MJ) at 2-3 au. Gaia DR4, released in December 2026, contains the individual measurements, so the idea can be tested directly.

**DR4 disfavors that companion if it is dark, orbits in the plane of the four known planets and has a low eccentricity (e <= 0.2).** This held in all six cases of the first table below (nominal errors, a star of 1.47 solar masses). In the least favorable of them the largest mass still allowed is 8.2 MJ. It does not hold under every assumption: see "What weakens it".

**It does not rule out every inner companion.** Orbits tilted to the known planets are disfavored only under extra conditions, listed below.

The draft note is [note/note.pdf](note/note.pdf).

## Results

"Penalty" is how much worse the best fit (chi-squared) gets when the companion is added. "Limit" is the largest mass with a penalty of at most 25. These are not confidence limits. Both columns allow Gaia's candidate signal near 471 days to be a free Kepler orbit.

**Same plane as the known planets, e <= 0.2**

| Data | Penalty at 10 MJ / limit, free drift | Penalty at 10 MJ / limit, drift tied to Hipparcos |
|---|---|---|
| All 59 transits | 98 / 5.2 MJ | 142 / 4.5 MJ |
| All, noise correlated over 60 days | 73 / 6.3 MJ | 129 / 5.0 MJ |
| Gaia's original orbit filter: no saturated CCD measurements, 34 transits | 39 / 8.2 MJ | 83 / 6.0 MJ |

**Any tilt, drift tied to Hipparcos**

| Data | Companion e <= 0.2 | Companion e <= 0.6 |
|---|---|---|
| All 59 transits | 39 / 8.3 MJ | 20 / 10.8 MJ |
| All, noise correlated over 60 days | 29 / 9.3 MJ | 16 / 11.8 MJ |
| Gaia's original orbit filter | 5 / above 15 MJ | 1 / above 15 MJ |

## What weakens it

- **Tilted orbits are not excluded in general.** With a free drift they fit up to about 12.6 MJ. The table above needs a drift that has been constant for about 25 years. Another body between about 1.3 au and planet e could break that.
- **Error size.** With all errors doubled, the same-plane penalty of 98 becomes 24.5, just under the threshold.
- **Changing drift.** If the drift may also change with time (two cubic terms), the same-plane penalty falls to 24, just under the threshold. The data do not require such terms.
- **Time span.** The first and second halves of the data exclude nothing on their own.
- **Star mass.** For 1.71 solar masses the limits are weaker. Leaving out the single most influential transit as well gives a penalty of 24.
- **Not blind.** The same-plane, low-eccentricity restriction was chosen after the first results were known, because it matches the assumptions of the original proposal. The original, broader test failed its own threshold. The note says this in full.
- **One data set.** Every analysis here uses the same Gaia measurements.

## Prior work

- **Lagrange et al. 2026** proposed the companion, from the data public at the time, and showed that such a companion in the planets' plane can be dynamically stable.
- **Gaia Collaboration, Sozzetti et al. 2026** ([arXiv:2612.15775](https://arxiv.org/abs/2612.15775)) were the first to analyze the DR4 epochs of this star. They report the 471-day candidate (about 5 MJ, 1.3 au) and a drift, and plot it against the earlier contours. This repository does not judge whether that candidate is real.
- **Ormel et al. 2026** ([arXiv:2611.04332](https://arxiv.org/abs/2611.04332)) suggested fitting the DR4 epochs.
- **Hinkley et al. 2011** ([arXiv:1102.3914](https://arxiv.org/abs/1102.3914)) gave imaging limits of about 11-13 MJ at 2-3 au, for an assumed age of 30 Myr.

A literature search up to 20 December 2026 found no earlier published test of the 10-15 MJ companion against the DR4 epochs. Very recent or unindexed work may have been missed.

## How it was checked

- **Second analyses.** A different AI model (GPT-6.3 Astra) worked on the data three times with its own code. The last time it saw a description of the method and not the code. Its report is [independent-check/REFEREE.md](independent-check/REFEREE.md), verdict "holds with caveats". It found 63.9 where this analysis has 63, and two problems, both now corrected or disclosed.
- **Comparison stars.** Twenty stars of similar brightness with no known companion gave no false signal. Of 16 known companions, 11 were recovered under the fixed rule ([analysis/CONTROLS.md](analysis/CONTROLS.md)).
- **Known shortfall.** In 1,000 injection tests the fitted size was within 2 sigma of the truth 892 times, below the target of 950. The formal errors on fitted sizes are too small.
- **Still running.** N-body simulations of whether the surviving tilted orbits are stable. The rules were fixed beforehand ([BRIEF-stability.md](analysis/strengthen/BRIEF-stability.md)). No result is claimed yet.

## Guide

| Path | Contents |
|---|---|
| `note/` | Draft note (text, figure, PDF) |
| `analysis/` | Main analysis. `dr4_fit.py` reads the epochs and removes the known planets; `engine.py` finds the lowest penalty for a given mass and distance |
| `analysis/strengthen/` | Plans written before the later tests, their outputs, and a summary in `RESULTS-noise-drift.md` |
| `analysis/papers/` | The public Gaia DR4 epoch file for HR 8799 |
| `independent-check/` | The second analysis: report, code and logs. `bash reproduce.sh --verify` repeats its checks; `data/` holds copies of the two input files it reads |

To repeat the main steps (Python 3 with NumPy, SciPy and Matplotlib), run these inside `analysis/`:

```bash
python3 dr4_fit.py        # epochs, basic fits
python3 joint.py          # main same-plane test
python3 leave_out.py      # leaving out transits
python3 filters_exact.py  # Gaia's flag rules
python3 hip_joint.py      # drift tied to Hipparcos
python3 ecc_inner_cop.py  # same plane, eccentric inner signal
python3 ecc_inner.py      # any tilt, eccentric inner signal
```

Some scripts start 12-14 processes. `recon.py`, which rebuilds the DR3 posterior, needs an image of Figure 3 of Lagrange et al. (2026). It is not included for copyright reasons, so `designA.py`, `dr3cons.py`, `inject.py` and `figure2.py` cannot be rerun without it; their outputs are stored. The comparison stars' epoch files are not included either; `fetch_epochs.py` downloads them from the ESA archive. Several scripts rewrite their stored outputs (for example `dr4_mass_limits.json`, `hip_joint.json`), so a rerun leaves the git tree changed, usually only in the last digits.

**Rerun from a fresh copy (20 December 2026,** Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, Linux aarch64, 4 cores, on a second machine): `independent-check/reproduce.sh --verify` passed (largest chi-squared difference from direct least squares 9e-12 over 91 fits; both lower-bound checks covered). `dr4_fit.py`, `hip_joint.py` (all 12 rows within 0.1 of the stored values) and `leave_out.py` (all penalties within 0.5) ran without errors. The other scripts have not been rerun from a fresh copy.

## Cite and license

See [CITATION.cff](CITATION.cff). Code: Apache-2.0. Note text and figure: CC BY 4.0 ([LICENSE-note](LICENSE-note)). The Gaia epoch file is ESA's public data and is not covered by these licenses. This work uses data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC).

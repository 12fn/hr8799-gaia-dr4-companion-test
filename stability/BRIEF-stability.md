# HR 8799: can a steeply tilted inner companion survive? (brief for the second machine, written 2026-12-20 before any integration)

**Why.** The DR4 epochs disfavour a coplanar 10-15 MJ companion at 2-3 au, but tilted orbits with e <= 0.2 escape. `tilted_orbits.csv` lists every one found on a grid in the note's weakest
model (free acceleration plus a free 435-507 d orbit, 1.47 Msun, penalty <= 25). At 8 MJ and above, all 484 are tilted by at least 49 deg from planets b-e; at 10 MJ and above, at least 62 deg.

**Expectation, stated first.** Planets b-e should drive Kozai-Lidov cycles in such a companion. Rough timescale from planet e alone: about 1e5 yr, far shorter than the system's age and than GR precession (about 1e8 yr).
Quadrupole estimate of the peak eccentricity: 0.80 at 62 deg, 0.97 at 80 deg. At 2-3 au even that may not eject anything, so "unstable" is NOT assumed. Only near-polar orbits should approach the star.

**Inputs.**
- `tilted_orbits.csv`: elements of the STAR's reflex orbit (w_star, Omega 0-180, i; M0 at 2017.5). The companion has w_star+180 with the same Omega, or equally w_star with Omega+180. Astrometry cannot tell these
  apart, so run both (I1 and I2 are their tilts to b-e).
- Planets b-e: `bench_lib.py` and Zurlo et al. 2022 (arXiv:2207.10684), Table 7, Model 1. Reference plane i = 26.873, Omega = 62.185 deg.
- The companion sits inside b-e, so their fitted orbits assume star plus companion as the central mass. Keep that total at 1.47 Msun, use Jacobi elements for b-e, and report how much this matters.
- Check elements and signs by reproducing one `penalty` value from the sky positions before integrating.

**Runs, in order.**
1. Control A: b-e alone. Control B: the same masses and distances, coplanar, random phases. If B is often unstable, our set-up is at fault, not the tilt: stop and tell me.
2. All rows with mass >= 8 MJ, both nodes, to 1 Myr; those that survive to 10 Myr; a random 50 of those to 40 Myr. Then the 5-7 MJ rows, as many as time allows.
3. WHFast with a step of at most 1/20 of the inner period is not safe at high eccentricity. Use an adaptive integrator (IAS15, or TRACE or MERCURIUS once checked against IAS15 on 20 runs). Record the energy error.

**Fixed outcomes, per run.** Broken: ejection, collision with the star (1.44 Rsun) or a planet, or any planet b-e leaving its published distance range by more than 10% for good. Strained: companion periastron below 0.05 au
(tides would matter and are not modelled), or rms tilt among b-e above 10 deg. Otherwise intact. Also record the share of time with e <= 0.2, the range of e and tilt, and b-e's eccentricities.

**What we may claim, fixed now.** "Stability closes the tilt escape above mass M" only if at least 95% of rows at every mass >= M are broken by 10 Myr for both nodes AND at least 90% of control B survive. If most are intact, say so:
the escape stays open and the note keeps its present conditions. A small share of time at e <= 0.2 is worth reporting, but it is an argument about likelihood, not an exclusion.

**Limits to state.** e <= 0.2 today was our own restriction; tilted orbits with larger e were not mapped here and may also survive the epochs. The map is a grid (7.5 deg in Omega, 0.1 in cos i), so it can miss narrow islands.

## AMENDMENT 1 (2026-12-20 ~16:35 UTC, made BEFORE any main-run results; only geometry check and control A had started)
Reason: inserting a fifth planet into the Zurlo four-planet solution can break the b–e resonance chain by itself (Lagrange 2026), so tilted runs could look unstable for reasons unrelated to the tilt.
1. **Control B** now starts from Lagrange et al.'s own five-planet solution (arXiv:2609.20996, Extended Data Table 4; Jacobi, coplanar, arbitrary epoch), with b–e and the companion exactly as published. It should survive.
2. **Control C:** the same b–e as control B, with the companion's phase and distance changed to match the table rows, still coplanar. Its breakage rate is the baseline for this set-up.
3. **Tilted runs** use the same b–e as control C, and their breakage is compared with C at equal mass and distance. "Broken" counts as a tilt effect only where C survives in at least 90% of cases.
4. Record separately (i) loss or star collision of the companion and (ii) disruption of b–e. Only (i) is clearly caused by the tilt. If only (ii) occurs, the resonance was lost and re-tuning b–e might restore it, so the escape cannot be claimed closed.
The 95% and 90% thresholds and the claim wording stay unchanged. Results already obtained on the Zurlo set-up (control A, and any Zurlo-based control B) are kept and reported too.
Prior work to credit: Lagrange 2026 (coplanar five-planet N-body, 360 Myr, chaos maps for 10–18 MJ at about 2–3.3 au; p. 17 "We assume that all orbits are in the Laplace plane"; p. 5 a 10–15 MJ planet near 3 au is consistent with stability); Ormel 2026 p. 12 (planet f "dynamically decoupled", not simulated); Thompson 2023 (arXiv:2210.14213 §4.7, MEGNO for 3.75 MJ at 4–5 au, including one non-coplanar orbit surviving 0.75 Myr).

## CLARIFICATION 2 (2026-12-20 ~17:45 UTC, BEFORE any tilted run; controls A, B and part of C done, all intact)
1. **Equal run lengths.** A tilt effect at 10 Myr or 40 Myr must be judged against control C run to the same length. Before any claim at 10 or 40 Myr, run a random sample of control C that long: at least 60 runs to 10 Myr and 20 to 40 Myr, with the same 90% survival bar.
2. **Report by tilt group.** Report every outcome in three groups of mutual inclination to the b–e plane: 39–141 deg, below 39 deg, and above 141 deg. About 5% of row-and-node cases are retrograde and within 39 deg of the plane, down to 17.5 deg, where Kozai–Lidov cycles are weak. The fixed rule is unchanged: at least 95% of ALL rows broken, with the C bar met, before saying the escape is closed. If only the 39–141 group breaks, say exactly that and nothing more.
3. **Larger eccentricity (after the main campaign).** tilted_orbits_e02_06.csv has 13,869 orbits with companion e of 0.2–0.6 (2,312 rows at 8 MJ and above). Run a random sample of about 300 rows at 8 MJ and above with the same method, rules and groups. Every such row sits at the e = 0.6 edge, and larger eccentricities were not mapped; state that.

## POST-HOC FOLLOW-UP (written 2026-12-21 ~02:10 UTC, AFTER the main results; cannot change the verdict "the escape stays open")
Chosen after seeing the results, to characterize the retrograde group (initial tilt > 141°, all 46 intact at 1 Myr).
1. Run the 40 retrograde (>141°) cases whose 10 Myr outcome is undetermined to 10 Myr.
2. Then take 20 retrograde 10 Myr survivors to 40 Myr: every survivor at 9 and 10 MJ first, then fill to 20 with 8 MJ survivors drawn at random with numpy default_rng(seed=20261221) applied to the sorted list of 8 MJ survivor run ids. The seed is recorded here before any run. Compare with the 20 existing coplanar C controls at 40 Myr.
3. Same integrator, outcome definitions (broken / strained / intact; (i) loss of f, (ii) b–e disruption) and reporting. Report every outcome, including breaks. Label all of it POST HOC in RESULT.md, in a separate section. Do not alter the main tables or the verdict.
Also add to RESULT.md: all 15 rows at >= 11.5 MJ broke on both nodes by 10 Myr while their coplanar controls survived, mostly by b–e disruption (which resonance retuning might avoid), so this is not closure; and the retrograde 10 Myr survivors' share of time at e <= 0.2 (a likelihood point only).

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

## Amendment 1 (2026-12-20, before any main-run result; after the prior-work check)
Lagrange et al. 2026 warn that inserting a planet breaks the b-e resonance chain. So: control B = their own five-planet solution (Ext. Data Table 4) as published; control C = the same b-e with a coplanar companion at the table's
distances and phases; tilted runs use the same b-e and are compared with C at equal mass and distance. A tilt effect needs C to survive in at least 90% of cases. Loss of the companion and disruption of b-e are recorded separately; only the first
is clearly due to tilt. Thresholds and claim wording unchanged.

## Clarification 2 (2026-12-20, after controls A-C at 1 Myr, before any tilted run)
A tilt effect must be judged against control C at the same length. Before any claim at 10 or 40 Myr, run a random sample of control C to that length (at least 60 to 10 Myr, 20 to 40 Myr) and apply the 90% bar there. Thresholds unchanged.

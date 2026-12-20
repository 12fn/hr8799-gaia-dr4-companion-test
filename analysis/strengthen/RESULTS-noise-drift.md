# HR 8799 strengthening: saturation, drift, noise and the inner signal (2026-12-20, version 2)
Dark companion at 2-3 au, star 1.47 Msun. Penalty = extra chi-squared; threshold 25. Limit = mass (MJ) where the penalty reaches 25. Plans: PLAN-noise.md. Rounds 1, 3, 4 and 5 had their variants fixed before running; round 2 was exploratory. All of it came after the first analysis of the same data.
Version 2: long-baseline lever arm corrected from 13.875 to 13.125 yr (limits change by 0.1 at most), eccentric inner signals added, and the tilted claim narrowed.

## Main claim: orbit in the plane of planets b-e, e <= 0.2. It holds in all cases below at nominal errors.
Penalty at 10 MJ / limit, with Gaia's 435-507 d signal as a free Kepler orbit (e up to 0.95):
| Data | Free drift | Drift tied to Hipparcos |
|---|---|---|
| all 59 transits | 98 / 5.2 | 142 / 4.5 |
| all, noise shared over 60 d | 73 / 6.3 | 129 / 5.0 |
| Gaia's original filter (34 transits, no saturated CCDs, no 2016.964) | 39 / 8.2 | 83 / 6.0 |
Circular inner signal, free drift: all 111 / 4.7; preceding field of view (almost unsaturated) 43 / 7.7; following field (mostly saturated) 31 / 9.2; supplementary filter 114 / 4.6; original filter 51 / 7.1.
With errors doubled (penalty / 4) and free drift, the first row gives 24.5, just below 25.

## Tilted orbits: conditional
Free drift: not excluded (10 MJ costs 13). Drift tied to the 25-year Hipparcos-Gaia baseline (it must then be constant, 0 +- 0.003 mas/yr^2 per axis), penalty at 10 MJ / limit:
| Data | Inner circular, companion e <= 0.2 | Inner e <= 0.95, companion e <= 0.2 | Inner e <= 0.95, companion e <= 0.6 |
|---|---|---|---|
| all | 63 / 6.6 | 39 / 8.3 | 20 / 10.8 |
| all, noise shared over 60 d | 46 / 7.7 | 29 / 9.3 | 16 / 11.8 |
| original filter | 15 / 12.6 | 5 / above 15 | 1 / above 15 |
By the rule fixed beforehand the tilted result is NOT robust. It holds for e <= 0.2 with all data and a constant drift. It fails for e up to 0.6 with an eccentric inner signal, and it fails with Gaia's original filter.

## Independent check (the second machine, own code, blind to ours; ../../independent-check/REFEREE.md): HOLDS WITH CAVEATS
63.87 / 6.44 for the tied tilted case (ours 63 / 6.6); coplanar 154 / 4.2 (160 / 4.1); inner e <= 0.95: 41 (ours 39). A numerical lower bound of 51 over the whole box for a circular inner signal, so no tilted orbit was missed in that model.

## Limits of all this
- A body between about 1.3 au and planet e can give a drift that is not constant; the Hipparcos tie then does not apply.
- The searches are numerical: apart from the bounded case above, a deeper minimum could be missed. Only one simple form of correlated noise was tried.
- A drift that changes with time (two cubic terms) brings the coplanar penalty to 24, just under the threshold; each half of the data alone excludes nothing.
- Coplanar orbits with e > 0.2 were run only with a circular inner signal (limit 5.9 for e <= 0.6, free drift, all data).

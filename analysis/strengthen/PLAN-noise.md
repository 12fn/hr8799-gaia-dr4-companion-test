# Noise and saturation test: variants fixed before running (2026-12-20)
Reason: one transit (2016.964) carries much of the result, and 6 of its 9 CCDs have the saturation flag (832). Across the star the flag falls mainly on alternate transits, so it may follow the field of view.
Variants (jitter refitted in each; same box 2-3 au, 10-15 MJ, e<=0.2; the three models of the note; penalty threshold 25 as before):
 A  current selection (all CCDs used by Gaia's main solution, sky mapper left out; an earlier version of this line wrongly said AF1)
 B  Gaia's original orbit filter as described to us from DR4 documentation 11.1.3: drop gate-4 CCDs flagged 832, then drop transits with fewer than 5 CCDs left (the documentation calls this filter a mistake for bright stars)
 C  drop every CCD flagged 832 (or 832 plus other bits), keep transits with at least 3 left
 E  only transits with 3 or more CCDs flagged 832, all their CCDs (nearly the complement of B)
 F  all transits, but separate jitter for transits with 3 or more flagged CCDs
 G  as A plus a constant offset between the two groups of F
Reading: all variants are reported, whatever they show. If B and E each pass 25 without the other, the result does not rest on saturated data. If only E passes, it does, and the note must say so.

## Second round, written after seeing the first (so exploratory)
 S  Gaia's supplementary orbit filter as documented: flags 0 and 8192 always, plus 832 (AF2-9) and 9024/9040 (AF1) at gate 4; at least 5 CCDs per transit. Their 3-sigma clipping is not reproduced.
 O  the original run's filter for gate-4 stars: flags 0 and 8192 only; at least 5 CCDs.
 (variant B above only dropped flag 832, so it was an approximation of O). The sky mapper is left out; AF1 is included, as in the note. (An earlier version of this line wrongly said AF1 was left out.)
 Models: none, drift, inner signal only, both. Any tilt is now tested in all four. Drift: the Hipparcos-Gaia baseline limits it only if it is constant over about 25 years.

## Third round: larger eccentricity and correlated noise (fixed before running)
 Data: A (all). Models: 'both' with free drift, and 'both' with the Hipparcos row (0.039 mas/yr).
 Eccentricity: e up to 0.2, 0.4, 0.6; any tilt and coplanar; 5-15 MJ.
 Correlated noise: jitter variance 0.066^2 shared between transits as exp(-|dt|/tau), tau = 0.1, 1, 10, 60 days (successive fields are 0.07-0.18 d apart). Report the likelihood of each tau without a companion, so a tau the data reject is visible. e <= 0.2.
 Reading: the limit quoted afterwards is the weakest among tau values within 4 of the best -2lnL.

## Fourth round, after the second machine's referee (fixed before running)
 Inner signal as a full Kepler orbit (435-507 d, e up to 0.5 or 0.95, any phase, size and orientation), drift tied to the long baseline (lever arm corrected to 13.125 yr). Any tilt; companion e up to 0.2 and up to 0.6.
 Data: A; O (Gaia's original filter); A with noise shared over 60 d. Masses 7-15 MJ, distances 2, 2.05, 2.1, 2.5, 3 au. Check: A, e <= 0.2, inner e <= 0.95, 10 MJ should give about 41 (the second machine).
 Reading: the tilted result is called robust only if 10 MJ stays above 25 in the combination, not just one change at a time.

## Fifth round (fixed before running)
 The main coplanar claim with the inner signal as a full Kepler orbit (e up to 0.5 or 0.95), companion e up to 0.2, 1.47 Msun; drift free and tied; data A, O, A60; masses 4-12.5 MJ. The coplanar claim stands only for the cases where 10 MJ stays above 25.

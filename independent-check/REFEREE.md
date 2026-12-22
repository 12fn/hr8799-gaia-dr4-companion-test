# HR 8799 constant-drift test

**Verdict — HOLDS WITH CAVEATS.** With the 435–507 d signal represented by a free projected sinusoid, my best 10 MJ orbit costs **63.87** in χ². It is almost edge-on and sits at **2 au, e = 0.2**. I also obtained a conservative numerical lower bound of **51.16** for the penalty over the entire 10–15 MJ box in this model. I found no tilted solution below 25 with the baseline tied and the adopted transit errors.

**The meaning of “free” matters.** A fully eccentric Keplerian for the short-period signal gives a counterexample to the *number* 63. I get **41.04** at inner eccentricity 0.95, still with the tested companion at e = 0.2. The threshold conclusion survives my searches, but a 6.6 MJ limit requires specifying the nuisance orbit and the weights. The method file supplies neither in enough detail for an exact replication.

| Quantity, all 59 transits unless noted | Claimed | Independent |
|---|---:|---:|
| Tied drift, any orientation, Δχ² at 10 MJ | 63 | **63.87** |
| Tied drift, any orientation, mass at 25 | 6.6 MJ | **6.44 MJ** |
| Tied drift, coplanar, Δχ² / mass at 25 | 160 / 4.1 | **153.88 / 4.19** |
| Free drift, any orientation, Δχ² / mass at 25 | 13 / 12.6 | **13.06 / 12.76** |
| Free drift, coplanar, Δχ² / mass at 25 | 111 / 4.7 | 106.30 / 4.87 |
| Free drift, coplanar, preceding field only | 43 / 7.7 | 41.74 / 7.85 |
| Free drift, coplanar, following field only | 31 / 9.2 | 28.78 / 9.43 |
| After b–e, east and north, mas/yr | (−0.020, −0.004) | (−0.0253, −0.0037)¹ |
| Marginal uncertainties, mas/yr | (0.039, 0.039) | (0.0392, 0.0394)² |
| Acceleration scale from the tie, mas/yr² | 0.003 | 0.00297 |
| Lever to 2017.5 | 13.9 yr | 13.875 yr with DR3, **13.125 yr with DR4** |

¹ Instantaneous-velocity approximation with my b–e propagation and measured Gaia slope. The finite-window alternative is below. ² From supplied component uncertainties, assuming independence. The primary comparison uses a circular inner orbit with free period, phase, shape on the sky and amplitude. My coplanar assumption is `i = 25°, Ω = 60°`.

## Rebuilding the two proper-motion rows

Coordinates are east (α cos δ locally) and north. Define the anomaly as Gaia slope **minus** long-baseline motion. For endpoints H and G, set $B=G-H$, $T=2017.5$, $t=\mathrm{year}-T$ and $L=T-(G+H)/2$. A trajectory $x_0+v t+g t^2/2$ has secant slope $v-Lg$. Its instantaneous slope at T exceeds that secant by $+Lg$. A positive east acceleration therefore contributes **negative** east motion to the baseline row at fixed v, and **positive** curvature at both ends of the Gaia time series.

The [Hipparcos catalogue epoch](https://hipparcos-tools.cosmos.esa.int/pstex/sect2_01.pdf#page=7) is 1991.25. [Gaia's DR4 documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/ssec_cu3ast_results_overviewData.html) places DR4 at 2017.5 and DR3 at 2016.0.

| Endpoint pair | B (yr) | Midpoint | L (yr) | 0.039/L (mas/yr²) |
|---|---:|---:|---:|---:|
| H to DR3 | 24.75 | 2003.625 | 13.875 | 0.00281 |
| H to DR4 | 26.25 | 2004.375 | 13.125 | 0.00297 |

Let $D[f]=(f(G)-f(H))/B$, $q$ be the star's b–e reflex, $u$ the trial stellar reflex and $s$ the inner signal. In absolute units the row is $\mu_{HG}=v_{\rm abs}-Lg+D[q]+D[u]+D[s]$. I center the Gaia observations by removing $\mu_c t$ and $q(t)-q(G)-(\mathrm{year}-G)\dot q(G)$, using $\mu_c=(108.244,-49.970)$ from `pma.txt` as a numerical origin. Then the two fitted rows are

```math
v-Lg+D[u]+D[s]=\mu_{HG}-\mu_c+\dot q(G)-D[q]=-\Delta\mu_{\rm rem}.
```

For the DR4 case the right side is **(+0.02395, +0.00418)** mas/yr. Using the supplied residual gives (+0.020,+0.004). The design for $[x_E,x_N,v_E,v_N,\varpi,g_E,g_N]$ is $[0_{2\times2},I_2,0_{2\times1},-L I_2]$ with the orbital secants added to the model. For each Gaia scan $\ell=(\sin\theta,\cos\theta)$, the row is $[\ell,t\ell,f_{\rm AL},t^2\ell/2]$ plus the projected orbits. The velocity is fitted jointly. A five-parameter Gaia slope fitted to curved motion is not generally the instantaneous velocity at T. The epoch rows account for this distinction. I never add that Gaia slope as another independent observation.

Using the quoted residual and 13.875 as a direct sensitivity test with the DR4 orbit endpoints gives **63.90 / 6.44** for any tilt and **154.31 / 4.18** for the coplane. Using the actual DR3 baseline motion and DR3 endpoint gives **64.22 / 6.42** for any tilt. The epoch mismatch is real and numerically minor here.

## Independent proper-motion accounting

I used the [DR4 epoch field definitions](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and [local-plane equations 4.140–4.144](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html). I added the barycentric correction to TCB nanoseconds since J2010, used the supplied AL parallax factors and kept only `used_by_agis_al`. The 517 CCDs span 2014.847–2020.041. Inverse variances use the squared centroid error plus squared AGIS source excess noise. The five-parameter CCD fit yields parallax 24.45470 mas and motion (108.24260, −49.96955) mas/yr. Subtracting (108.509, −49.683) gives **(−0.26640, −0.28655)**, close to the supplied (−0.265, −0.287).

I parsed only the four-planet numerical lists in `data/bench_lib.py`. I converted the ZU elements to Jacobi Cartesian states, shifted to the center of mass and integrated Newtonian gravity for five bodies forward and backward (DOP853, 1.47 solar masses, 0.00095458 solar masses per MJ). The lists omit the element epoch and sky orientation. I assumed J1998.83, i = 25°, Ω = 60° east of north, and the same plane for all four. These are reconstruction choices. The supplied data cannot uniquely establish them.

| Stellar quantity from ZU | East | North |
|---|---:|---:|
| H position (mas) | −4.16810 | −3.92514 |
| G position (mas) | 1.13724 | −4.22319 |
| Secant (mas/yr) | 0.20211 | −0.01135 |
| G velocity (mas/yr) | −0.03895 | −0.29418 |
| Velocity minus secant (mas/yr) | −0.24105 | −0.28282 |
| G acceleration (mas/yr²) | −0.02939 | 0.00169 |

Using the supplied Gaia anomaly with this independent prediction leaves (−0.02395, −0.00418). Using my CCD anomaly leaves (−0.02534, −0.00373). Passing the b–e track through the actual CCD five-parameter fit, including the fitted G position in the secant, predicts (−0.23360, −0.28303) and leaves **(−0.03280, −0.00353)**. This is an alternative catalogue diagnostic. The joint fit already models b–e at each epoch. As a separate check, estimating the missing plane and epoch from the DR3 *prediction* and acceleration alone yielded (24.52°, 62.31°, 1999.05), a DR4 instantaneous residual (−0.0200, −0.0075), and tied penalties 63.93 and 154.48. The assumed GM variant in `baseline.log` gives (−0.0235, −0.0157).

Direct subtraction of the two **supplied** DR4 vectors gives exactly (−0.020, −0.004). Quadrature of (0.024, 0.018) and (0.031, 0.035) gives (0.03920, 0.03936). Using only long-baseline errors (0.023, 0.017) with planet errors gives (0.03860, 0.03891). I used 0.039 per axis. Neither the underlying Hipparcos positions and window weights nor the b–e parameter covariance are provided, so the long motion and planet uncertainties themselves remain inputs.

## Orbit search and sign checks

I compressed each transit by taking the same inverse-variance mean of the CCD observations, times and astrometric design rows. The orbits are evaluated at that mean time. I used independent transit variances $1/\sum w_{\rm CCD}+(0.070\ \mathrm{mas})^2$. The additional floor is my approximation to the stated Gaia-only acceleration precision. Median error is 0.0876 mas. The five-parameter χ² is 56.53 for 54 degrees of freedom. Before b–e subtraction my free acceleration is (−0.0036 ± 0.0178, −0.0179 ± 0.0179) mas/yr², compared with (−0.0063 ± 0.0163, −0.0241 ± 0.0172) in `pma.txt`. I cannot infer the exact transit reduction. I used no extra clipping.

For companion mass $m$ in solar units, I solve $E-e\sin E=M_0+nt$ with $n^2=G_{\rm N}(1.47+m)/a^3$. Rotate $(\cos E-e,\sqrt{1-e^2}\sin E)$ by the **companion's** ω to get $(U,V)$. The **star's** angular displacement in east and north is

```math
u=-24.455\,a\,\frac{m}{1.47+m}
\begin{pmatrix}
\sin\Omega & \cos\Omega\cos i\\
\cos\Omega & -\sin\Omega\cos i
\end{pmatrix}
\binom{U}{V}\ {\rm mas}.
```

I used a two-body dark-companion reflex superposed on the b–e trajectory, with no dynamical or stability prior on the trial. I fixed the distance scale at the CCD parallax rounded to 24.455 mas and fitted the annual parallax coefficient independently. The star is opposite the relative separation. At i = 0 the position angle increases. I checked the formula against separate 3-D rotations and zero barycentric mass moment at the saved solutions. Adding π to ω flips both the epoch signal and its secant. A consistent sign reversal of just the trial orbit can always be absorbed in ω, so agreement of minima alone would not validate the sign. Reversing the known planets instead would leave about (−0.507, −0.569) mas/yr.

For every trial I profiled out position, velocity, parallax, two accelerations and four inner sky coefficients by weighted least squares. I searched 435–507 d continuously in both the null and companion fits. With a circular inner signal the four columns are east and north times sine and cosine. With eccentricity free I used the Kepler coordinates, searching the inner mean anomaly and eccentricity too. I subtract the separately minimized no-companion χ² with exactly the same nuisance freedom.

I used scrambled Sobol starts augmented at boundaries, continuous L-BFGS-B refinement with analytic derivatives, all phases and nodes, and cos i from −1 to +1. Main 10 MJ searches used 1,536 starts each. In the tied circular case 422 converged within 0.0001 of the best any-tilt fit. A separate NumPy implementation with differential evolution found 63.86624 twice. I also searched ten contiguous 0.1 au strips. The best strip outside 2.0–2.1 cost 77.80. Some single differential-evolution runs missed the lower coplanar or eccentric solutions. The table uses the best verified fits.

| 10 MJ model | χ² null | χ² with companion | a (au) | e | i | Ω | ω | M at 2017.5 | Inner days |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Tied, any | 28.840 | 92.706 | 2.000 | .200 | 91.281° | 36.430° | 184.313° | 122.780° | 474.019 |
| Tied, coplanar | 28.840 | 182.715 | 2.000 | .200 | 25° | 60° | 101.611° | 129.024° | 507.000 |
| Free, any | 27.435 | 40.495 | 2.000 | .200 | 100.646° | 284.145° | 122.531° | 48.725° | 499.067 |
| Tied, inner e = .95 allowed | 27.977 | 69.022 | 2.000 | .200 | 89.475° | 351.861° | 205.593° | 106.986° | 476.749 |

The best tied circular trial has period 849.34 d and stellar semimajor axis 0.31556 mas. The free fit uses extra acceleration (+0.14918, −0.05563) mas/yr². Sustaining that acceleration would shift the slope relative to the baseline by (+1.96, −0.73) mas/yr. The tied fit instead uses (−0.00387, −0.00680). Its row prediction in mas/yr is

```math
(-0.02960,-0.04396)+(0.05083,0.08920)+(-0.01147,-0.01544)+(0.00061,-0.00817)
\simeq(0.01037,0.02163).
```

These terms are $v,-Lg,D[u],D[s]$ in order. The rows cost only 0.32 in the final χ². The large penalty arises because fitting those rows prevents the epoch model from using the large free acceleration.

## Mass limits versus sky inclination

I reoptimized the orbit as mass changed and solved Δχ² = 25 by bracketing. The node is free in every row below. These are sky inclinations, with distinct senses of rotation on either side of 90°. The fixed-plane fit above additionally fixes Ω. All masses are MJ.

| i | Tied Δχ² at 10 | Tied limit | Free Δχ² at 10 | Free limit | Tied limit with inner e ≤ .999 |
|---:|---:|---:|---:|---:|---:|
| 0° | 165.86 | 4.04 | 113.55 | 4.73 | 4.29 |
| 25° | 147.73 | 4.27 | 98.18 | 5.12 | 4.57 |
| 45° | 116.06 | 4.79 | 70.03 | 6.12 | 5.21 |
| 60° | 93.15 | 5.33 | 46.89 | 7.47 | 6.13 |
| 75° | 74.67 | 5.99 | 27.33 | 9.61 | 7.41 |
| 80° | 69.33 | 6.21 | 22.38 | 10.49 | 7.80 |
| 85° | 65.61 | 6.37 | 18.42 | 11.36 | 8.05 |
| 90° | 63.94 | 6.44 | 15.54 | 12.10 | 8.13 |
| 95° | 64.48 | 6.40 | 13.75 | 12.60 | 8.02 |
| 100° | 67.16 | 6.27 | 13.07 | 12.76 | 7.73 |
| 105° | 71.66 | 6.05 | 13.46 | 12.57 | 7.41 |
| 120° | 92.67 | 5.24 | 20.32 | 10.82 | 6.14 |
| 135° | 119.48 | 4.51 | 33.14 | 8.98 | 5.24 |
| 155° | 157.13 | 3.93 | 51.24 | 7.55 | 4.61 |
| 180° | 179.03 | 3.71 | 61.81 | 6.97 | 4.35 |

The largest limits found in the continuous search occur near 90.8° tied and 99.8° free. A separate mass scan from 0.5 to 17 in 0.5 MJ increments, with extra evaluations at and ±0.02 around the crossings, found no additional reversals in the principal profiles. The threshold is the stipulated decision rule. I assign no frequentist coverage to it.

## Adversarial variants

| Change from the primary tied fit | Any-tilt Δχ² | Limit (MJ) |
|---|---:|---:|
| Double only the baseline uncertainty | 63.04 | 6.50 |
| Ignore both short-period orbital secants in the row | 64.20 | 6.43 |
| Use the implied Hipparcos position directly | 64.04 | 6.43 |
| Alternate GM planets | 63.65 | 6.46 |
| Centroid-only CCD weights, 0.075 mas floor | 65.57 | 6.39 |
| AGIS weights, 0.080 mas floor | 53.51 | 7.00 |
| Inner e ≤ .20 | 59.01 | 6.70 |
| Inner e ≤ .95 | 41.04 | 8.07 |
| Inner e ≤ .999 | 40.40 | 8.13 |

The Hipparcos-position test treats Gaia's tangent point as the measured G position and uses $-x_0/B$ and $-u(H)/B,-s(H)/B$ in place of the endpoint differences. It avoids treating a fitted Gaia position as an independent epoch. Exact mission-window averaging and cross-covariances are unavailable. Doubling **all** errors divides the main penalty by four to **15.97**. Neither a time-variable extra acceleration nor correlated transit errors are constrained by the numerical bound below.

I repeated the eccentric test using the **quoted** residual and 13.875-year coefficient. At inner e = .95 the 10 MJ companion has a = 2, e = .2, i = 89.548°, Ω = 352.116°, ω = 205.637°, M = 107.001°. The inner orbit has P = 476.734 d and M = 4.78246 rad. This gives **69.1775 − 27.9452 = 41.23**. With inner e allowed up to .999 the result is **40.59 / 8.11**. Thus the size of the discrepancy under this reading of “free” has little to do with the endpoint convention. See [quoted_eccentric.py](quoted_eccentric.py), [parameters](quoted_eccentric.csv) and [linear fits](quoted_eccentric.log).

For the primary DR4 .95 example the inner mean anomaly at 2017.5 is 4.78232 rad and the fitted inner stellar semimajor axis is 0.672 mas. Allowing .999 raises it to 4.59 mas, and .9999 lowers the penalty only to 40.39. These are stress tests of a flexible nuisance signal. They impose no physical mass, stability or periastron prior on that signal. Even a cap of .50 gives 51.37. A circular or low-eccentricity prescription should be explicit before quoting the tighter mass limit. No claim about Gaia's supplementary or original selection is needed for this all-transit test.

## Check for a missed narrow minimum

I used a second route to rule out a sub-threshold orbit for a circular inner term. [cover.py](cover.py) covers continuous parameter cells and relaxes the orientation constraints. It tests a lower bound, independently of the optimizer's choice of basins. This is a double-precision numerical certificate with conservative analytic variation bounds. It does not enclose machine rounding in interval arithmetic.

1. Whiten all rows and orthogonally remove the seven fixed astrometric columns. Let $y$ be the remaining data, $C$ the four inner sine/cosine columns and $O$ the four columns for the trial Kepler coordinates, scaled to the stellar amplitude at 10 MJ. The vectorized sky matrix $x$ has squared norm $1+\cos^2 i\ge1$ because its singular values are 1 and $|\cos i|$. The minus sign can be absorbed in $x$. For masses $m=10$–15 MJ define $`a'=a[(M_*+m_{10})/(M_*+m)]^{1/3}`$ using consistent units. At this same frequency the actual reflex amplitude is at least the 10 MJ amplitude at $a'$. Thus allowing **any** $`\|x\|\ge1`$ and expanding $a'$ to [1.997854, 3] au covers the entire mass range.
2. Put $D=[O,1.8y]$ and let $P_C$ project onto the inner columns. Every fit has
   ```math
   \chi^2\ \ge\ (1+1/1.8^2)\,\sigma_{\min}^2((I-P_C)D),
   ```
   since the last coefficient is $-1/1.8$. This relaxation need not attain a physical orbit.
3. For cell-center matrices $C,D$, let $\delta_C,\delta_D$ bound their changes in operator norm, and $\epsilon=\delta_C/\sigma_{\min}(C)$. The sine of the largest subspace angle is at most $\epsilon$ since a vector $Cb$ is within $`\delta_C\|b\|`$ of the new column space. Splitting $D$ into its projected and orthogonal parts gives the cell lower bound on the singular value
   ```math
   \sqrt{1-\epsilon^2}\,\sigma_{\min}((I-P_C)D)-\epsilon\|P_C D\|_F-\delta_D.
   ```
   I tested the equivalent positive-definiteness condition by elimination with a small additional safety margin.
4. For inner frequency half-width $\Delta n_i$ the unit-vector change is at most $|t|\Delta n_i$. For the test orbit, constants disappear into position and an orthogonal rotation by $-M_0$ preserves singular values. Write $b=\sqrt{1-e^2}$ and use the upper e in the cell. Bounds on the rephased $(\cos E,b\sin E)$ derivatives in $e,M_0,n$ are respectively $1/(1-e)+e/b$, $e/(1-e)+1-b$, and $|t|/(1-e)$, from Kepler's equation. Multiply by half-widths (maximum frequency departure for n), account for the amplitude variation in a, and sum. For a resulting bound $r_j$ at scan j the squared operator change is bounded by the largest eigenvalue of $\sum_j r_j^2\ell_j^T\ell_j/\sigma_j^2$. Include each secant axis using $(r_G+r_H)/B$ before whitening. Orthogonal projection cannot increase these bounds.

The calculation uses 128 inner frequency intervals and recursively splits the outer $(a',e,M_0)$ cells. [DR4](cover.log) closed all cells after 50,771 outer checks. [The quoted-row variant](cover_quoted.log) took 50,653. Both establish total χ² above 80 numerically. Subtracting the respective feasible null values gives **Δχ² > 51.16** and **> 51.19**. This leaves a gap to the best fit near 64. It suffices for the threshold test and does not establish the exact minimum or cover eccentric inner signals.

## Reproduction

I used the method text and the three named inputs. I did not look for or read the authors' fitting routines. I wrote and ran the reduction, propagation, searches and checks here. Run `bash reproduce.sh` for the full calculation or `bash reproduce.sh --verify` to reuse [limits.csv](limits.csv) and repeat the checks. The script uses up to four CPUs, Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and a C++17 compiler. It can use the local virtual environment.

- [measurements.py](measurements.py), [known.py](known.py) and [baseline.py](baseline.py) produce the [astrometry and planet diagnostics](baseline.log).
- [model.py](model.py) implements the NumPy model. [profile.cpp](profile.cpp), [compile.sh](compile.sh), [search.py](search.py) and [limits.py](limits.py) implement the fast evaluator and searches. Blank fixed angles in [limits.csv](limits.csv) are optimized. Fixed angles are in degrees, fitted angular elements in radians, periods in days, and `lim_` columns are at the threshold.
- [audits.py](audits.py) records [full fitted coefficients, row pulls, sign and derivative checks, strip searches and differential evolution](audits.log). [check_results.py](check_results.py) re-evaluates all 91 rows by direct least squares and writes [mass profiles](profiles.csv). The largest [discrepancy](checked.log) was below $9\times10^{-12}$ in χ².
- [referee-probes](referee-probes/) retains preliminary weight and singular-value experiments. Run these from the workspace root with `PYTHONPATH=.` and the same thread limits. The two final covering runs use [cover.py](cover.py).

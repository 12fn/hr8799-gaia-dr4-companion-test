# Control-star rule (written 2026-12-20 01:03, before any control star's astrometric quality or residuals were requested)

1. Pool: Gaia DR4 `gaia_source`, G 5.60-6.30 and BP-RP 0.10-0.65 (HR 8799: 5.93, 0.37). 987 stars.
2. Parallax above 5 mas (within 200 pc).
3. 45-75 astrometric matched transits in DR4 (HR 8799: 59).
4. No companion known BEFORE DR4. Remove a star if any of these holds: DR3 `non_single_star` > 0; Hipparcos-Gaia proper-motion
   anomaly S/N above 3 (Kervella et al. 2022); in the NASA Exoplanet Archive; a WDS entry closer than 5 arcsec;
   a SIMBAD double, spectroscopic-binary or eclipsing-binary type.
5. DR4's own RUWE, excess noise and orbit tables are NOT used to select, because that would pick quiet stars. They are reported.
   DR3 RUWE is not used either; it is reported.
6. Sort by |G - 5.93|. Take the first 20. No replacements after residuals are seen. A star whose epoch file cannot be fetched
   is recorded and the next one is used.

## Tests fixed for the controls (2026-12-20 01:07, still before any control data were requested)

- Pool ids come from DR3 (G 5.3-6.6, indexed there) and are then looked up in DR4, because the DR4 magnitude query times out. The cuts use DR4 values.
- Same noise recipe as HR 8799: main-field CCDs used by AGIS, one value per transit, jitter fitted to the 5-parameter model.
- "False signal": a free-inclination circular orbit with P = 2.3-5.0 yr (2-3.3 au around HR 8799) that improves chi-squared by more
  than 25 AND has a photocentre semi-major axis above 0.25 mas.
- Recovery: add the 11.46 MJ, 2.28 au signal (0.41 mas) at 20 random phases to each star; count recoveries within 2 sigma.

## Positive controls: rule written 2026-12-20 01:09, before any DR4 data for these stars were requested

Question: does a real 0.15-0.8 mas orbit of a star this bright survive in DR4 epoch data?
1. Source: NASA Exoplanet Archive `ps` default parameter sets, companions found by radial velocity.
2. Host G magnitude 4.5-7.2; period 250-1900 d (at least one full cycle in DR4).
3. Minimum photocentre size from published numbers alone, (m sin i / M*) x a x parallax, between 0.15 and 0.8 mas.
4. EVERY star that meets this is tested and reported, whatever the outcome. None is dropped after looking.
5. Test: hold period, eccentricity and periastron time at the published RV values; fit the 5 standard parameters plus the four
   orbit-shape terms. "Survives" = chi-squared improves by more than 25 AND the size is at least the RV minimum minus 2 sigma.
   Independent check: the periastron angle from astrometry should match the RV value (modulo nothing; the sign is physical).

## Amendment 2026-12-20 01:16, still before any control star's epochs or DR4 quality values were requested

SIMBAD and CDS are offline today. The SIMBAD type test in rule 4 is replaced by three catalogues on the Harvard VizieR mirror:
SB9 spectroscopic binaries (B/sb9), the Eggleton & Tokovinin (2008) multiplicity catalogue (J/MNRAS/389/869, more than one
component), and the GCVS eclipsing types (B/gcvs). The Kervella PMa S/N is the standard EDR3 column (snrPMaH2EG3b; HR 8799 has 4.68).
Stars with no Hipparcos number are dropped, because the PMa test cannot be applied.
controls fetched 2026-12-20 01:21 (list fixed in controls.json, sha256 below)

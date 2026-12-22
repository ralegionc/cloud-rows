# Round 4 pre-registration: when do rolls form, and what sets their shape?

Date: 2026-12-22. Written and committed before any round 4 quantity (surface fluxes, Obukhov length, sounding winds, shear, new labels) was computed. Rounds 1 to 3 results are known to the author, including the round 3 event table (wavelengths and depths). That is stated here because H4c reuses those events.

## What is known going in

- Labels so far (round 3, top 3 per event by classifier score): COMBLE has 17 street patches (S or S?) and 16 cell patches (OC or CC); EUREC4A has 29 street patches, 88 unorganised cumulus (CU) and 1 cell patch. All cells are in COMBLE. A pooled roll vs cell test would therefore be a campaign comparison, and it is not run.
- Round 3 depths: Heffter inversion base h_m exists for 7 of 11 COMBLE street events and for all EUREC4A circles.

## Theory and prior thresholds

Rolls are expected when convection is moderate and the wind is strong enough: -zi/L below about 20 to 25 (Grossman 1982; Weckwerth et al. 1997, 1999) and a mean boundary-layer wind above about 5.5 m/s (Weckwerth et al. 1997). Cells (or random convection) are expected when -zi/L is large or the wind is weak (LeMone 1973; Etling and Brown 1993). Theory and observations also suggest the aspect ratio grows with instability and falls with shear (LeMone 1973; Etling and Brown 1993; Atkinson and Zhang 1996). Along a cold-air outbreak, rolls near the ice edge give way to open cells downstream as the layer deepens and -zi/L rises.

## Quantities (fixed now)

- **L (Obukhov length)** from ERA5 at the patch centre and nearest hour: u* = friction_velocity; kinematic buoyancy flux w'thv' = H / (rho cp) + 0.61 T E / rho, where H = -mean_surface_sensible_heat_flux and E = -mean_surface_latent_heat_flux / Lv (ERA5 fluxes are positive downward), rho = p_s / (R T2m), cp = 1005, Lv = 2.5e6. L = -u*^3 thv / (k g w'thv'), k = 0.4. Only unstable cases (w'thv' > 0) enter; stable or neutral patches are reported and excluded.
- **zi:** the measured depth of the matched event. h_m (Heffter inversion base) where it exists, otherwise the patch is excluded from the primary test. A sensitivity check uses the ERA5 inversion base (round 2 rule) where h_m is missing. For box tiles (no sounding), zi = ERA5 BLH, and the box tests say so.
- **U_BL:** the mean wind speed of the matched sounding between 100 m and zi (IGRA WSPD and WDIR; JOANNE u, v). For box tiles: ERA5 100 m wind speed.
- **Shear S:** the magnitude of the vector wind difference between 100 m and 0.9 zi, divided by the height difference (s^-1), from the matched sounding.
- **Labels:** street = S or S?; cell = OC or CC; unorganised = CU. Other labels (OT, ST, CE, CI) are not used.

## New sample (labelled blind before any quantity is computed for it)

1. **COMBLE random set:** every eligible COMBLE patch not yet labelled (276 patches over 48 events), because cells and streets are both needed there.
2. **EUREC4A random set:** 1 random unlabelled eligible patch per EUREC4A event (seed 2026124), about 52 patches.
3. **Box random set (H4b):** COMBLE box tiles (67 to 75 N, 5 W to 20 E, 128 km, Terra and Aqua) on 19 dates: the 11 round 3 box dates plus the 8 COMBLE dates that had a matched cell label in round 3. 5 random eligible tiles per date and sensor (seed 2026124), in addition to the round 3 top 4 tiles on the old dates.

Total about 520 new images, shuffled together, shown with no metadata, in the round 2 labelling scheme. No second-pass agreement check is added. The round 3 kappa (0.61) is cited.

## Hypotheses

- **H4a, occurrence rule (COMBLE, primary).** The pre-registered rule "roll if -zi/L < 25 and U_BL > 5.5 m/s, else cell" applied to all labelled COMBLE street and cell patches (round 3 plus the new random set). Score: balanced accuracy (BA), with a cluster bootstrap over days (2000 resamples). *Supported* if BA >= 0.65 and the CI lower bound > 0.5. *Failed* if the CI includes 0.5. *Weak* otherwise. Also reported: AUC of -zi/L alone (cells expected higher) and of U_BL alone (streets expected higher), and the best single threshold of -zi/L found post hoc, labelled as post hoc.
- **H4a-T, trades (secondary).** Same rule, streets vs unorganised cumulus (CU) in EUREC4A. Same reading. This asks whether the rule separates rolls from unorganised convection, which Weckwerth et al. also studied.
- **H4b, roll-to-cell transition along fetch (COMBLE box).** For every date with at least one street tile and one cell tile with valid fetch: the difference median fetch(cells) - median fetch(streets). *Supported* if the mean over dates is > 0 with a bootstrap CI over dates excluding 0. *Failed* if the CI includes 0 or the mean is <= 0. Same test for ERA5 -zi/L (BLH-based) and for ERA5 BLH (cells expected higher for both), reported with the same reading as H4b-zL and H4b-h. Minimum: 6 dates with both classes.
- **H4b-g, transition vs depth growth (exploratory).** Per qualifying date, the transition fetch (midpoint of the two medians) against the slope of ERA5 BLH on fetch over that date's tiles. Expected negative (faster deepening, earlier transition). With at most 19 dates, this is descriptive: Spearman rho and a bootstrap CI, no verdict.
- **H4c, aspect ratio vs instability and shear (measured depths only).** On round 3 street events with h_m (expected n of about 25: 18 EUREC4A, 7 COMBLE): OLS of ln AR (AR = wavelength / h_m) on ln(-zi/L) and S, with a campaign fixed effect. Bootstrap over days. *Supported* for instability if the ln(-zi/L) coefficient is > 0 with a CI excluding 0; *supported* for shear if the S coefficient is < 0 with a CI excluding 0. *Failed* if the CI includes 0 or the sign is wrong. Event -zi/L is the median over the event's verified patches. EUREC4A-only fits are reported with the same reading.

## Checks and minimum n

- **K10:** H4a needs at least 15 street and 15 cell patches with valid -zi/L and U_BL, over at least 5 days. H4a-T needs 15 of each class. Below that: underpowered, descriptive only.
- **K11:** If more than 40% of H4a patches are stable or neutral by ERA5 (w'thv' <= 0), the occurrence test is reported as void, because the rule assumes convection.
- **K12:** H4b needs 6 dates with both classes; H4c needs 20 events.
- **Power.** H4a with 20 per class: the standard error of BA is about 0.08, so BA must reach about 0.66 to clear 0.5. A failure does not rule out a moderate rule. H4c with n = 25 and two predictors has 80% power only for partial correlations of about 0.55 or more. A failure means "no strong effect", not "no effect".

## Order

1. Commit this file.
2. Draw the three random sets, make shuffled sheets and label them.
3. Fetch ERA5 fluxes and winds; parse sounding winds; compute L, zi/L, U_BL, S.
4. Run the tests, write up, commit locally. Do not push.

## Also in round 4 (not a hypothesis)

A one-page summary at the top of the README across all four rounds, with the strongest figure first.

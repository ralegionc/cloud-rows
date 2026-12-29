# Cloud Rows: technical write-up

For a plain-language introduction, start with the [README](../README.md).

*Formerly Cloud Street Atlas. The pre-registration files keep that name, because they are dated records.*

**Do cloud streets get wider when the boundary layer is deeper? An automated global search in MODIS imagery, with a pre-registered test.**

Cloud streets are rows of cumulus lined up along the wind, sitting on top of horizontal convective rolls in the boundary layer. Textbooks say the spacing between streets (the wavelength) is about 2 to 6 times the depth of the boundary layer. Most of that comes from case studies. This project tried to check it automatically, on a random global sample of satellite scenes. It finds every roll field it can with a 2D FFT detector, joins each one to ERA5 boundary-layer height (BLH), and tests five hypotheses written down before any result was seen ([PREREGISTRATION.md](../PREREGISTRATION.md)).

## At a glance: four pre-registered rounds

![Streets vs cells in the COMBLE cold-air outbreak](../figures/r4_headline.png)

*Left: near Andoya soundings, cloud streets sit at lower -zi/L and stronger boundary-layer wind than open or closed cells, roughly where the textbook rule says (green). Right: on 10 of 13 cold-air-outbreak days, cells sit further downstream of the sea-ice edge than streets, by 157 km on average (CI 34 to 300 km). This is the clearest result of the project.*

| Round | Question | What held | What failed |
|---|---|---|---|
| 1 | Does street wavelength scale with ERA5 boundary-layer height, worldwide? | Stripes line up with the 100 m wind (median 16 deg off) | Detector precision 47% (bar 70%), so every verdict is void; wavelength flat vs BLH |
| 2 | With a trained classifier and sonde-checked depths? | ERA5 inversion base beats BLH against radiosondes; depth deepens with ice-edge fetch | Classifier precision bar (K5); depth error as large as the depth spread, so the scaling test is blind |
| 3 | With depth measured in two field campaigns (COMBLE, EUREC4A)? | Trade-wind streets: aspect ratio 2.5, p10 to p90 1.6 to 2.8, matching satellite SAR (2.9) | Scaling with measured depth (slope -0.01); COMBLE one event short of its minimum |
| 4 | When do rolls form, where do they turn into cells, and what sets their shape? | Streets give way to cells downstream of the ice (H4b); the instability direction is right | The pre-registered roll rule (balanced accuracy 0.72, CI just touching 0.5); shape vs instability and shear |

**In one paragraph.** Cloud-street spacing does not track boundary-layer depth in any sample here: global, hand-verified or matched to campaign soundings. The trades show a tight aspect ratio near 2.5, but over a narrow depth range, so that is a level, not a scaling. What the data do reproduce is the physics of *whether* rolls form: streets come with moderate instability and strong wind, and in a cold-air outbreak they give way to cells with distance from the ice. The weak points are thumbnail labels by a single labeller (test-retest kappa 0.61), and a coastal land station standing in for the marine boundary layer in COMBLE.

## Bottom line, round 4 (pre-registered in [docs/ROUND4_PREREG.md](../docs/ROUND4_PREREG.md))

- **Streets give way to cells downstream of the ice edge (H4b supported).** On 13 COMBLE dates with both classes, cells sit a median of 157 km further from the ice edge than streets (CI 34 to 300 km; 10 of 13 dates).
- **The textbook roll rule points the right way but misses its registered bar (H4a failed, narrowly).** Near Andoya the rule "roll if -zi/L < 25 and wind > 5.5 m/s" scores a balanced accuracy of 0.72, but its CI (0.49 to 0.90) just includes chance. Cells have a median -zi/L of 46 against 14 for streets, and a weaker wind (7.8 against 11.3 m/s). Filling missing depths from ERA5 (sensitivity check) gives 0.74 (CI 0.54 to 0.88).
- **In the trades the threshold is too loose (H4a-T failed).** Streets vs unorganised cumulus gives balanced accuracy 0.64 (CI 0.47 to 0.77), because most cumulus also sits below -zi/L 25. -zi/L itself separates them well (AUC 0.78). The post hoc best cut is about 11, not 25.
- **The transition does not follow ERA5's -zi/L or BLH along the fetch (H4b-zL, H4b-h failed).** With ERA5 depth instead of measured depth, the rule no longer separates box streets from cells (balanced accuracy 0.52).
- **Aspect ratio does not rise with instability or fall with shear (H4c failed, both).** Over 25 events with measured depth, the ln(-zi/L) coefficient is -0.03 (CI -0.18 to 0.12). The shear coefficient has the wrong sign (+0.09 per 10^-3 s^-1, CI -0.03 to 0.20).

## Bottom line, round 3 (pre-registered in [docs/ROUND3_PREREG.md](../docs/ROUND3_PREREG.md))

Round 3 swaps reanalysis depth for depth measured in two field campaigns: radiosondes at Andoya during COMBLE (Norwegian Sea cold-air outbreaks, Dec 2019 to May 2020) and dropsonde circles from EUREC4A (trade cumulus east of Barbados, Jan to Feb 2020). ACTIVATE was the planned third campaign but was **dropped for access reasons**, because its data need a NASA Earthdata login.

- **No scaling with measured depth (H1c failed).** Over 29 matched events, with campaign fixed effects, the slope of ln wavelength on ln depth is -0.01 (CI -0.41 to 0.28), rho -0.02. The trades alone also fail (slope 0.17, CI -0.12 to 0.73, rho 0.38, n 18).
- **COMBLE fell one event short of its minimum (11 of 12),** so all COMBLE-only and COMBLE-vs-trades verdicts are "underpowered". The Andoya inversion base was missing for 36% of matched events, so the K9 rule switched COMBLE to the mixed-layer top. That depth is often only 100 to 700 m, which is implausibly shallow for a cold-air outbreak.
- **Trade streets have a tight, textbook aspect ratio (H2c supported for EUREC4A).** The median is 2.5, p10 to p90 is 1.6 to 2.8, and it sits right on the SAR value of about 2.9. The pooled H2c fails, only because the COMBLE mixed-layer depths make the ratio explode (p90 22).
- **Measured depth contrast is large enough this time (H8 premise holds).** The demeaned var(ln h) is 0.26, against the 0.13 bar. ERA5's inversion base reads about 35% low in the trades, with error variance 0.31.
- **The fetch test is underpowered (H5c).** 28 of 41 verified box fields traced back to the ice edge (the rest hit land first), just under the minimum of 30. The slope is -2.8% per 100 km (CI -6.0 to +4.4%).
- **Post hoc, using the Heffter inversion base wherever Andoya has one** (7 COMBLE events): pooled slope 0.17 (CI -0.12 to 0.61), rho 0.40 (CI -0.10 to 0.74). This is still a fail by the registered rule. COMBLE's aspect ratio becomes 3.5, and the CAO to trades ratio is 1.41 (CI 1.08 to 2.05). That fits the round 2 regime result, but it is not a registered test.

## Bottom line, round 2 (pre-registered in [docs/ROUND2_PREREG.md](../docs/ROUND2_PREREG.md))

- **The new classifier also failed its precision bar, so the registered round 2 verdicts are void as well.** It ranks candidates well on held-out labels (AUC 0.80 to 0.83). But the frozen threshold accepted only 3 of 180 held-out images, giving recall of 0.07 to 0.10, against a bar of precision 0.80 at recall 0.5. Real streets are rare among the detector's candidates: 9% strict and 28% lenient in a fresh set of 420 labels.
- **ERA5's inversion base beats ERA5 BLH against radiosondes.** Across 74 IGRA soundings near candidate patches, the median absolute log error is 0.37 against 0.59 (difference CI -0.40 to -0.02). In unstable cases it is 0.29 against 0.56. BLH reads about 19% low.
- **The flat wavelength vs depth relation survives on 122 hand-verified global fields (rho 0.06).** But the soundings show that ERA5's depth error is as large as the whole spread of depth across fields. The registered errors-in-variables correction is therefore undefined, and a robust version leaves the slope anywhere from -0.96 to 0.72. **This test cannot see scaling even if it is there.**
- **The ice-edge check gives half a known answer.** The boundary layer deepens with fetch from the OSI SAF ice edge (+12% per 100 km, CI 7 to 22%), as it should. Wavelength does not, at least not significantly (+3.6% per 100 km, CI -6.7 to +8.9%). Only one of the anchor case days shows wavelength rising with fetch (Bering Sea, 2013-04-07: rho 0.53, from 5 to 13 km over 110 to 555 km of fetch).
- **The aspect ratio depends on regime, not on depth.** Median aspect ratios on verified fields: cold-air outbreaks 7.0 [5.9, 7.6], trade-wind 6.0 [4.7, 7.4], continental 3.8 [3.4, 4.4]. CAO streets are wider at the same depth (6.2 km against 3.7 km, both at about 1 km depth). CAO against trade-wind, the registered comparison, is inconclusive (ratio 1.17, CI 0.90 to 1.55).

## Bottom line, round 1

- **The detector failed its own quality check, so every hypothesis verdict is void.** In a blind check, only 47% of detected patches (95% CI 38 to 58%) showed rolls by eye. The pre-registered minimum was 70%.
- **Taken at face value, wavelength does not scale with ERA5 BLH at all.** The log-log slope is 0.01 [-0.04, 0.07] across 317 roll fields. On the 59 roll fields I confirmed by eye, the rank correlation is 0.03. Wavelengths cluster at 3 to 6 km while BLH ranges from 0.3 to 2 km.
- **The aspect ratio lands in the textbook range** (median 4.5, 10th to 90th percentile 2.5 to 8.6). That is mostly because the wavelength barely varies, not because it tracks the boundary layer.
- **The known-answer check failed.** In the sea-ice-edge sample, wavelength did not grow with distance from the ice. The pooled correlation even had the wrong sign. The likely cause is the sample, not the physics: it was not restricted to off-ice flow (see below).
- **One check passed cleanly.** The detected stripes line up with the ERA5 100 m wind: median angle 16 deg against 45 deg for chance, with 75% within 30 deg. So the detector is finding wind-aligned structure, but too much of it is not cloud streets.

## Prior work

The ocean aspect-ratio question is largely answered already. **Stopa et al. (2022, GRL)** classified more than 600,000 Sentinel-1 SAR images of the ocean surface, paired roll wavelengths with ERA5 BLH, and found a lognormal aspect ratio with a mean of about 2.9. Sundermann et al. (EGU26-18004, abstract only) report wavelength growing with distance from the Arctic ice edge, using a Gabor-kernel index, and give no numbers. What was still open, and what this project aimed at: optical cloud streets (which need cloud to be visible), land as well as sea, and an automated, quantified ice-edge test. Verdict at the start: **partly scooped**.

## Data and method

| Step | What |
|---|---|
| Imagery | MODIS Terra true colour (NASA GIBS WMS), 2019 to 2023, 128 km patches at 0.5 km/pixel |
| Sampling | 800 random (date, UTC hour) draws, 40 patches each, placed where local time is 10:00 to 11:00 (Terra overpass), latitude -70 to 80, solar zenith <= 75 deg. 32,000 patches requested, 23,467 usable |
| Ice-edge sample | 300 draws (two runs, Deviation 2), open water within 600 km of the ERA5 ice edge, NH February to April and SH August to October |
| Cloud image | "Whiteness" = min(R,G,B) times a low-chroma weight. This removes ocean, vegetation and sand. Snow and sea ice are screened with ERA5 |
| Detector | 9 overlapping 64 km windows. A window counts when its whitened 2D spectrum has a radial hump (peak >= 3x a power-law background) along a coherent direction (C >= 0.6). **A roll field needs >= 5 windows agreeing** in wavelength (+-30%) and direction (+-20 deg). Wavelength window: 3 to 16 km |
| ERA5 | ARCO-ERA5 (public Google bucket), the hour matching the overpass, patch means of BLH, 10 m and 100 m wind, 2 m and skin temperature, SST, sea ice, snow depth |

The detector was tuned on a separate pilot of about 770 patches. That pilot showed that wavelengths below 3 km were MODIS scan striping, not clouds. It also showed that single-patch spectral scores were fooled by cirrus streaks, swath seams and coastlines. These changes are logged as **Deviation 1**, made before any outcome variable was loaded.

**Pipeline** (`src/`): `sample.py` fetches and scores patches. `join.py` adds the ERA5 fields. `analysis.py` runs the pre-registered tests and writes `results.json` and the catalogues. `blind.py` runs the blind precision check. `figures.py` makes the figures. `test_synthetic.py` checks wavelength recovery on synthetic rolls.

## Checks

| Check | Result | Pass? |
|---|---|---|
| K1 synthetic recovery (3 to 20 km) | median error < 1%. Window detector finds 3.5 to 16 km rolls 100% of the time | yes |
| **K2 blind precision** (100 detected + 50 rejected, shuffled, scores hidden) | **47% [38, 58]** of detected patches show rolls, against 26% of rejected near-misses | **no** |
| K3 orientation, roll axis vs 100 m wind | median 16 deg (chance 45), 75% within 30 deg | yes |
| K4 sample size | 317 global (need 300), 90 ice-edge (need 60) | yes |

The false positives are mostly rows of open or closed cells, popcorn cumulus with weak alignment over land, and wind-sheared cloud bands. These are wind-organised but are not two-dimensional streets. Roll fields made up 2.5% of eligible scenes.

## Hypotheses (all verdicts void, because K2 failed)

| | Hypothesis | Result | Verdict as registered |
|---|---|---|---|
| H1 | log wavelength scales with log BLH, slope CI > 0.3 and rho >= 0.3 | slope 0.01 [-0.04, 0.07], rho 0.00 | failed (void) |
| H2 | median AR in [2, 6], 10th to 90th percentile inside [1, 12] | median 4.5 [4.2, 4.8], 10th to 90th 2.5 to 8.6 | supported (void) |
| H3 | AR higher in cold-air outbreaks (sea, skin minus 2 m T >= 4 K) | only 4 CAO roll fields against 185 others | not testable |
| H4 | AR rises with skin minus 2 m T over sea | rho -0.13 [-0.26, 0.01] | failed (void) |
| H5 | wavelength grows with distance from the ice edge (draw fixed effects) | +0.5% per 100 km [-7, +12]. Pooled rho -0.34 | failed (void) |

![Wavelength vs BLH](../figures/scaling.png)

*Wavelength against ERA5 BLH. The fitted line is flat. The dashed lines mark aspect ratios of 2 and 6. Because the wavelength hardly changes, the aspect ratio is close to inversely proportional to BLH.*

![Aspect ratio](../figures/aspect_ratio.png)

## Why the H2 "pass" is not evidence

The aspect ratio is wavelength divided by BLH. The wavelengths sit in a narrow 3 to 6 km band, so the spread of the aspect ratio is mostly the spread of 1/BLH. The textbook-range median comes from typical 10:30 BLH values (about 0.9 km) meeting a typical street spacing (about 4 km), not from scaling. In the only BLH band where an aspect ratio of 2 to 6 fits inside the detector's 3 to 16 km window (1.5 to 2.7 km, 34 fields), the median is 2.3. That is close to the SAR value of about 2.9, but it is a small slice cut by the window.

## The ice-edge check, looked at after the fact

![Ice edge](../figures/ice_edge.png)

In the ice-edge sample, wavelength *does* rise with BLH (rho 0.34, and 0.47 for unstable cases with skin minus 2 m T >= 2 K). That is the relationship H1 was looking for, and it is absent globally. But BLH itself *falls* with distance from the ice edge here (rho -0.22). That fits a sample in which the flow is often along or toward the ice, not off it, so "distance from ice" is not fetch. A proper test needs a trajectory or an off-ice wind filter. That is a pre-registrable next step, not something to bolt on here.

## What I take from it

1. **A spectral detector cannot tell cloud streets from other wind-aligned cloud rows** at the precision needed (47%), even with a radial-peak test and 9-window agreement. Both share an orientation and a characteristic spacing. Separating them probably needs the along-roll length of individual bands, or a trained classifier with labelled data.
2. **The flat wavelength-BLH relation holds even on hand-verified rolls** (n = 59, rho 0.03). So it is not only contamination. Candidate explanations, all untested: ERA5 BLH at 10:30 local is a poor proxy for the depth of the layer that sets the rolls (especially over land in the morning); the visible street spacing is set by the cloud layer rather than the full boundary layer; detectable streets are a selected subset with similar spacing.
3. The SAR result (Stopa et al. 2022) remains the better-measured aspect-ratio distribution. This optical attempt neither confirms nor contradicts it.

![Orientation](../figures/orientation.png)
![Map](../figures/map.png)
![Gallery](../figures/gallery.png)

## Round 2

Round 2 went after the four weak points of round 1: detector precision, the quality of the boundary-layer depth, a proper fetch-based ice-edge check, and aspect-ratio uncertainty by regime. Everything was pre-registered on 2026-12-21 in [docs/ROUND2_PREREG.md](../docs/ROUND2_PREREG.md), with two dated deviations, both written before the affected outcome was computed.

### A. A classifier on top of the FFT detector (K5 failed)

I labelled 420 fresh candidates blind. These were patches with at least 4 of 9 agreeing sub-windows, stratified by sample, window agreement and surface type, and split 60/40 by draw into train and held-out before labelling. The label scheme separates streets from open and closed cells, gravity waves, swath striping and seams, coastlines and ice edges, cirrus and unorganised cumulus.

| Label | S street | S? probable | OT other | CU cumulus | CE coast/ice/land | CC closed cells | ST striping/seam | GW gravity waves | CI cirrus | OC open cells |
|---|---|---|---|---|---|---|---|---|---|---|
| count | 36 | 80 | 102 | 86 | 45 | 25 | 16 | 14 | 14 | 2 |

Features were the round 1 spectral scores plus:
- peak sharpness and width,
- the second harmonic,
- sub-tile axis spread and wavelength spread,
- roll axis to ERA5 100 m wind and 10 to 100 m shear angles, and wind speed,
- angle to the MODIS along-track direction and a notch test for striping,
- surface context.

Logistic regression beat gradient boosting in grouped CV on both tracks. So few strict streets made the registered strict bar near untestable, which led to Deviation R2-1, a lenient track (S or S?).

| Track | Held-out positives | Frozen threshold accepts | Precision | Recall | AUC | K5 |
|---|---|---|---|---|---|---|
| strict (S) | 10 / 180 | 3 | 0.33 | 0.10 | 0.83 | fail |
| lenient (S or S?) | 43 / 180 | 3 | 1.00 | 0.07 | 0.80 | fail |

![Classifier](../figures/r2_classifier.png)

The registered threshold rule (CV precision >= 0.85) pushed the cut into the last few percent of scores. After the fact, the lenient model reaches precision 0.85 at recall 0.25 and 0.63 at recall 0.5 on the held-out set. That is useful for ranking, but short of the bar. The largest weights go to coherence C, radial peakedness R and window agreement, plus wind speed and a small axis-to-wind angle. Because the wind angle is now an input, the round 1 orientation check is circular and was dropped. **With K5 failed on both tracks, all round 2 hypothesis verdicts are void.** The classifier accepts only 5 global fields anyway.

**Deviation R2-2** therefore added an exploratory track that does not use the classifier. It covers the 206 fields I judged to be streets by eye, blind to scores and ERA5: 116 round 2 labels, 60 round 1 labels, and 30 from the anchor case days. The registered computations run on these unchanged, labelled E1 to E5. Eye selection favours clear, wide streets, and that bias applies to everything below.

### B. Which boundary-layer depth?

ERA5 temperature on the 16 pressure levels from 1000 to 500 hPa gives an inversion base under the same Heffter-type rule applied to the radiosondes. The rule is the lowest layer above 100 m where d theta/dz >= 0.005 K/m and theta rises by >= 1 K. The radiosondes are IGRA v2 soundings within 200 km and 3 h of a candidate patch: 114 soundings at 96 stations, 74 with a valid inversion in all three profiles (K6 passed).

| ERA5 estimate vs sonde inversion base | MALE | 95% CI | median bias (ln) | rank corr. | MALE when skin - 2 m T >= 2 K (n = 32) |
|---|---|---|---|---|---|
| boundary_layer_height | 0.59 | 0.41 to 0.76 | -0.21 | 0.37 | 0.56 |
| inversion base from levels | **0.37** | 0.24 to 0.51 | -0.16 | 0.50 | **0.29** |

The inversion base is better (H7's numbers; the verdict is void only because of the K5 rule), so it became h for everything below. The error variance of ln h is 0.79, or 0.26 with a robust MAD estimate. Station-to-patch distance and timing are lumped in, so both are overestimates.

![Soundings](../figures/r2_soundings.png)

### C. Exploratory results on hand-verified fields

| | What was tested | Result | Read as if registered |
|---|---|---|---|
| E1 | ln lambda on ln h, global verified (n = 122) | OLS slope -0.01 [-0.11, 0.08], rho 0.06 [-0.13, 0.24]. Error variance (0.79) exceeds var(ln h) (0.29), so reliability < 0 and the Deming/attenuation correction is undefined. Post hoc with the robust error: reliability 0.11, corrected slope -0.08 [-0.96, 0.72] | failed (and underdetermined) |
| E2 | AR median in [2, 6] and p10 to p90 inside [1, 12] | median 4.6 [4.1, 5.2], p10 2.7 [2.6, 3.0], p90 13.8 [8.4, 16.6] | failed (upper tail above 12) |
| E3 | CAO median AR > trade-wind | 7.0 vs 6.0, ratio 1.17 [0.90, 1.55] | inconclusive |
| E4 | AR rises with skin - 2 m T over sea (n = 142) | rho -0.01 [-0.20, 0.16] | failed |
| E5 | ln lambda rises with OSI SAF fetch, day fixed effects (74 fields, 13 days or draws with >= 2) | +0.036 per 100 km [-0.067, 0.089]. Depth over the same fields: +0.119 per 100 km [0.070, 0.222] | failed (wavelength); depth behaves |

**Scaling.** Wavelength is flat in depth on the verified fields too. Over land alone the rank correlation is 0.34; over sea it is 0.01. The new point from round 2 is that the flat line does not mean much. Measured against soundings, ERA5's depth is noisier than the field-to-field depth contrast in this sample. Any true slope, even 1, would be strongly attenuated, and the robust correction gives a CI too wide to rule out much below 0.72.

![Scaling](../figures/r2_scaling.png)

**Aspect ratio by regime.** Spreads come with cluster-bootstrap CIs over draws and case days.

| Regime | n (draws) | p10 | median [95% CI] | p90 | median lambda | median h | sd ln AR (observed) | sd ln AR, robust error removed |
|---|---|---|---|---|---|---|---|---|
| CAO | 62 (27) | 4.3 | 7.0 [5.9, 7.6] | 11.1 | 6.2 km | 0.98 km | 0.40 | about 0 |
| trade-wind | 30 (30) | 3.4 | 6.0 [4.7, 7.4] | 13.9 | 4.0 km | 0.60 km | 0.58 | 0.24 |
| continental | 54 (47) | 2.7 | 3.8 [3.4, 4.4] | 6.4 | 3.7 km | 1.00 km | 0.35 | about 0 |
| other | 58 (50) | 3.1 | 5.8 [4.4, 6.8] | 18.4 | 4.0 km | 0.78 km | 0.71 | 0.47 |
| global random sample | 122 | 2.7 | 4.6 [4.1, 5.2] | 13.8 | | | 0.60 | 0.30 (p10 to p90 3.2 to 6.8) |

Most of the observed spread in aspect ratio is what ERA5's depth error alone would produce. After removing it, the global distribution narrows to about 3 to 7. Continental streets are the narrowest relative to depth. Post hoc, CAO over continental is 1.86 [1.45, 2.14], and the difference sits in the wavelength (6.2 against 3.7 km) at nearly equal depth. The SAR median of about 2.9 (Stopa et al. 2022) is lower than every regime here. This is consistent with optical streets being a visible, wider-spaced subset, and with the 3 km lower limit set by MODIS striping.

![Aspect ratio by regime](../figures/r2_aspect_regime.png)

**Ice-edge fetch.** Fetch is traced upwind along the ERA5 100 m wind from each verified field to the first OSI SAF ice cell (open or closed ice). For high-latitude fields this gave 74 valid fetches, 19 hit land first and 29 found no ice within 1000 km. The boundary layer deepens downstream, as expected. Wavelength does not follow, except on the clearest anchor day:

| Anchor day | Region | Verified fields with fetch | rho(fetch, lambda) | rho(fetch, h) |
|---|---|---|---|---|
| 2013-04-07 | Bering Sea | 16 | 0.53 | 0.65 |
| 2015-04-09 | Labrador Sea | 6 | -0.03 | 0.37 |
| 2020-03-02 | Labrador Sea | 5 | 0.10 | 0.97 |
| 2020-03-28 | Fram Strait | 2 | | |
| 2006-01-20, 2020-03-13 | Bering, Fram/Norwegian | 0 (no eligible candidates: cloud fraction > 0.9 or ice in the patch) | | |

![Fetch](../figures/r2_fetch.png)
![Anchor gallery](../figures/r2_anchor_gallery.png)

### What round 2 changes

1. **Detection is the bottleneck, and better features did not remove it.** Spectral, alignment and striping features lift held-out AUC to about 0.8, but streets are only 9 to 28% of candidates. A spectral first stage plus a small labelled set cannot reach 80% precision at useful recall. The next step is a larger labelled set, a few thousand images, and a shape-based model of individual bands: length, straightness, spacing regularity.
2. **The scaling question is limited by depth error, not just by the detector.** ERA5's inversion base is clearly better than its BLH, especially in unstable cases. But even it carries an error comparable to the depth contrast between fields. A real test needs sounding-quality depths at the roll fields: lidar or radiosondes at the site, or satellite cloud-top height for cloud-topped layers.
3. **Regime matters more than depth.** CAO streets are about 1.7 times as widely spaced as continental ones at the same ERA5 depth. That matches case-study reports of larger aspect ratios in CAOs, but here it is a post-hoc observation.
4. **The known-answer check is only half met.** The depth part is reproduced, the wavelength part is not. This points to noise in single-scene wavelengths (one 128 km patch, 3 to 16 km window) rather than to new physics. One clean case day (Bering 2013-04-07) shows the textbook downstream widening.

## Round 3

Pre-registration: [docs/ROUND3_PREREG.md](../docs/ROUND3_PREREG.md), committed before any result, with deviations R3-1 (NaN features imputed with round 2 medians; the refit classifier reproduces the stored scores exactly) and R3-2 (one field with no valid sub-window uses its full-patch wavelength). Results: `results_r3.json`, `catalogue_r3_events.csv`.

### Sample and selection bias

Each COMBLE sounding (385) and EUREC4A circle (85) is an event. MODIS Terra and Aqua patches on a 64 km grid within 150 km of the event, with the overpass within 3 h, were scored by the frozen round 2 classifier. The top 3 per event were labelled blind (328 images, shuffled, no metadata shown). An event counts if at least one of its patches is a street (S or S?). Its wavelength is the median over its verified patches.

**Selection bias, declared.** The sample is the streets the classifier ranks highest near a sounding, confirmed by one labeller's eye on 256 px thumbnails. It favours clear, regular, high-contrast streets and the classifier's idea of a street, which was trained on a global sample. It is not a random sample of roll events. Only 46 of 328 labelled images (14%) were streets, and 29 of 117 events had one.

**Labeller agreement.** A second blind pass on 120 of the images, reshuffled and renumbered, gave kappa 0.61 for street vs not street (90% raw agreement; 7 of 19 first-pass streets were downgraded, and 5 were upgraded) and 0.71 on the full label set. This is above the 0.4 "fragile" bar. **The second pass was done by the same model later in the same session, not a day later.** It is a test-retest check, not an independent labeller.

### Checks

| Check | Rule | Result |
|---|---|---|
| K8 minimum n | 12 events over 5 days per campaign, 25 pooled | COMBLE 11 over 11 days (**fails**), EUREC4A 18 over 10 days, pooled 29 |
| K9 depth switch | h_m missing for >30% of a campaign's events | COMBLE 36% missing, **switched to h_ml**; EUREC4A 0% |
| Agreement | kappa >= 0.4 | 0.61 |
| H8 premise | demeaned var(ln h) > 0.13 | 0.26 |

### Verdicts

| Hypothesis | Registered test | Result | Verdict |
|---|---|---|---|
| H1c scaling, pooled with campaign effects | slope CI low > 0.3 and rho >= 0.3 | slope -0.01 [-0.41, 0.28], rho -0.02, n 29 | **Failed** |
| H1c, EUREC4A | same | slope 0.17 [-0.12, 0.73], rho 0.38, n 18 | **Failed** |
| H1c, COMBLE | same | slope -0.03 [-0.50, 0.27], n 11 | Underpowered (K8) |
| H2c aspect ratio, EUREC4A | median in [2, 6], p10 to p90 inside [1, 12] | median 2.46 [2.05, 2.72], p10 to p90 1.6 to 2.8 | **Supported** |
| H2c, COMBLE | same | median 12.8, p10 to p90 4.6 to 52 (h_ml) | Underpowered (K8) |
| H2c, pooled | same | median 2.7, p90 21.9 | **Failed** |
| H3c CAO AR > trades AR | ratio CI excludes 1 | 5.2 [2.7, 13.9] | Underpowered (COMBLE below K8); descriptive only |
| H5c wavelength vs fetch, COMBLE box | slope > 0, CI excludes 0; min 30 fields over 5 dates | 28 fields over 8 dates; -2.8% per 100 km [-6.0, +4.4] | Underpowered |
| H8 depth contrast | var > 0.13 | 0.26 | **Premise holds** |

ERA5 against measured depth, per campaign (descriptive): in EUREC4A, the inversion base reads low by a median of 35% (log error variance 0.31) and BLH by 48% (variance 0.08). In COMBLE the comparison is with the mixed-layer top, so ERA5's inversion base is about 5 times higher. That says more about the Andoya mixed-layer estimate than about ERA5.

![Round 3 scaling](../figures/r3_scaling.png)

![ERA5 vs measured depth, and fetch](../figures/r3_era5_fetch.png)

### What round 3 changes

1. **The flat relation is not only a depth-error artefact.** With radiosonde and dropsonde depths, the trade-wind streets still span less than a factor of 2 in wavelength (3.2 to 5.1 km) while depth spans 1.2 to 2.3 km, and the within-campaign slope CI includes 0. A moderate slope (about 0.5) cannot be ruled out at n = 29. The power statement in the pre-registration said a failure near n = 25 would not rule out moderate scaling, and it does not.
2. **The trades give the clean known answer on aspect ratio.** EUREC4A streets sit at 2.5 times the measured inversion base, with almost no spread, in line with the SAR mean of 2.9. This is the first registered pass in three rounds.
3. **Andoya is the weak link.** It is a coastal land station. Its afternoon soundings often show a shallow surface mixed layer that is not the marine CAO layer the streets sit in. The registered K9 rule then made COMBLE's depths unusable. The Heffter inversion base, where it exists, gives sensible CAO aspect ratios (about 3.5), but only for 7 events.
4. **Fetch remains unresolved.** A third of the box fields trace back over Norway or Svalbard before reaching ice, and the rest do not show widening.

### Limitations, round 3

- One labeller; agreement is a same-session retest.
- COMBLE depths come from one coastal land station, up to 150 km and 3 h from the imaged streets.
- EUREC4A events cluster on 10 days, and neighbouring circles share streets, so the effective n is closer to the day count.
- ACTIVATE (the planned third campaign, with aircraft-measured depths over the US East Coast in CAO and other regimes) was dropped because it needs an Earthdata account.

## Round 4

Pre-registration: [docs/ROUND4_PREREG.md](../docs/ROUND4_PREREG.md), committed before any flux, wind or new label was computed. Results: `results_r4.json`, `catalogue_r4_events.csv`, `data/r4/patch_table.csv` (not in git).

### What was added

- **516 new blind labels** of random patches: every unlabelled COMBLE patch near a sounding (276), one random patch per EUREC4A circle (52), and 5 random ice-edge box tiles per date and sensor on 19 COMBLE dates (188). Random draws fix round 3's bias towards top-ranked streets. Labels are in `docs/r4_labels.csv`.
- **Obukhov length from ERA5** surface fluxes and friction velocity at each patch (0.5 deg box mean, nearest hour). Only 2% of COMBLE patches were stable or neutral (K11 limit 40%).
- **Boundary-layer wind and shear from the soundings**: mean wind speed between 100 m and the inversion base, and bulk shear between 100 m and 0.9 of it (IGRA WSPD and WDIR at Andoya, JOANNE u and v).

### Verdicts

| Hypothesis | Test | Result | Verdict |
|---|---|---|---|
| H4a roll rule, COMBLE | balanced accuracy >= 0.65, CI low > 0.5 | 0.72 [0.49, 0.90]; 22 street and 36 cell patches over 19 days | **Failed** (CI includes 0.5) |
| H4a-T roll rule, trades | same, streets vs CU | 0.64 [0.47, 0.77]; 35 vs 117 | **Failed** |
| H4b cells further downstream | mean date difference > 0, CI excludes 0 | +157 km [34, 300], 13 dates | **Supported** |
| H4b-zL cells at higher ERA5 -zi/L | same | -10 [-38, 12] | **Failed** |
| H4b-h cells under deeper ERA5 BLH | same | +90 m [-53, 220] | **Failed** |
| H4b-g transition vs depth growth | descriptive | rho -0.16 [-0.74, 0.59], 11 dates | No verdict |
| H4c aspect ratio rises with -zi/L | coefficient > 0, CI excludes 0 | -0.03 [-0.18, 0.12], n 25 | **Failed** |
| H4c aspect ratio falls with shear | coefficient < 0, CI excludes 0 | +0.09 [-0.03, 0.20] | **Failed** (wrong sign) |

Not registered, reported for context: the rule's balanced accuracy with ERA5 inversion base filling the missing Andoya depths is 0.74 [0.54, 0.88]. The best single -zi/L cut found post hoc is about 20 in COMBLE (balanced accuracy 0.74) and about 11 in the trades (0.76). The COMBLE value sits inside the literature range of about 20 to 25; the trades value is lower. Both are tuned on this sample.

![Trades regime diagram and aspect ratio vs instability and shear](../figures/r4_trades_shape.png)

### What round 4 changes

1. **The occurrence physics shows up even where the shape physics does not.** Cells (or unorganised cumulus) sit at higher -zi/L than streets and under weaker wind, in both campaigns: median -zi/L 46 against 14 in COMBLE, 18 against 10 in the trades. The registered rule misses its bar because the sample is small and clustered: many patches share one sounding, so the effective n is close to the 19 days. It is not because the direction is wrong.
2. **The 25 threshold is not universal.** In the trades, unorganised cumulus already lives below 25. A lower cut (about 10 to 20) separates better, which is below the literature range. This is a post hoc reading.
3. **The ice-edge transition is real in the imagery, but ERA5 does not explain it.** Cells lie further downstream, yet ERA5's BLH and -zi/L do not differ clearly between the two classes on the same day. Either ERA5's boundary layer is too smooth along the outbreak, or the switch is driven by something not in these variables (cloud-top cooling, precipitation, the mesoscale).
4. **Aspect ratio is not explained by -zi/L or shear in 25 events.** Most of its spread is the gap between the campaigns (COMBLE about 3.5, trades about 2.5). Within the trades, depth, instability and shear vary too little to move it.

### Limitations, round 4

- One labeller, on 256 px thumbnails. The round 3 retest kappa (0.61) is the only agreement measure.
- zi and the wind come from one sounding per event, shared by several patches, so patch counts overstate the information.
- L comes from ERA5 fluxes, not measured fluxes.
- Box tiles have no sounding, so H4b-zL and H4b-h use ERA5 depth.

## Outputs

- `catalogue.csv`: 317 detected global roll fields (date, hour, location, wavelength, axis, ERA5 fields, aspect ratio). **About half are not true streets** (K2).
- `catalogue_ice.csv`: 90 ice-edge roll fields with distance from the ice edge.
- `results.json`: every number in this README.
- `docs/blind_labels.csv`: the blind labels (1 = rolls visible).
- Round 2: `docs/ROUND2_PREREG.md` (pre-registration and deviations), `docs/r2_labels.csv` (420 fresh labels with the train/test split), `results_r2_k5.json` (classifier and K5), `results_r2.json` (soundings, E1 to E5, regimes, post-hoc sensitivity), `catalogue_verified.csv` (206 hand-verified roll fields with wavelength, ERA5 BLH and inversion base, aspect ratio, regime and ice-edge fetch).

## Limitations

- Terra only (10:30 local). At high latitudes the overpass time is uncertain, which blurs the ERA5 matching hour.
- The 3 to 16 km wavelength window truncates the aspect-ratio distribution at both ends.
- Labels are one person's judgement on 256 px thumbnails.
- Stability uses skin minus 2 m temperature. In round 1 the pressure-level read took about 35 s per hour; in round 2 it ran at about 2 s per hour and was used for the inversion base.
- Round 2 exploratory results rest on fields selected by eye. Anchor case days come from published imagery, which favours photogenic, clear-cut events.
- Radiosonde matches are up to 200 km and 3 h away from a candidate, so the depth error includes representativeness error.

## Reproduce

```
cd src
python test_synthetic.py
python sample.py global 800 ../data/global.csv --save-dir ../data/img_global --seed 1 --threads 6
python sample.py ice 150 ../data/ice.csv --save-dir ../data/img_ice --seed 2 --threads 3
python sample.py ice 150 ../data/ice2.csv --save-dir ../data/img_ice --seed 3 --threads 3
python join.py ../data/global.csv ../data/global_j.csv --only-candidates --threads 6
python join.py ../data/ice.csv ../data/ice_j.csv --only-candidates
python join.py ../data/ice2.csv ../data/ice2_j.csv --only-candidates
# pool the ice runs (draw ids of run 2 offset by 1000) into data/ice_pooled_j.csv
python analysis.py && python blind.py make && python figures.py
# round 2
python r2_label.py make            # blind sheets; labels typed into data/r2/labels.txt
python r2_label.py merge ../data/r2/labels.txt
python r2_features.py && python r2_classify.py
python sonde.py match && python sonde.py fetch
python profiles.py ../data/igra/era5_points.csv ../data/igra/era5_sonde_prof.csv
python r2_anchor.py && python join.py ../data/anchor.csv ../data/anchor_j.csv --only-candidates
# anchor sheets labelled into data/r2/anchor_labels.txt, then:
python r2_verified.py && python profiles.py ../data/r2/verified_points.csv ../data/r2/verified_prof.csv
python r2_analysis.py && python r2_figures.py
# round 3
python r3_sample.py                 # events, patch plan, imagery
python join.py ../data/r3/patches_in.csv ../data/r3/patches_j.csv --only-candidates --threads 4
python r3_select.py                 # score, top 3 per event, blind sheets
# labels typed into data/r3/labels.txt (raw copy in docs/r3_labels_raw.txt)
python r3_depth.py && python profiles.py ../data/r3/era5_points.csv ../data/r3/era5_events.csv 3
python r3_box.py                    # H5c box tiles, then join, score and label as above
python r3_analysis.py && python r3_figures.py
# round 4
python r3_box.py ../data/r4/box_dates.txt ../data/r4/box_new.csv   # extra box dates, then join.py
python r4_sample.py                 # random sets, blind sheets; labels into data/r4/labels.txt
python r4_wind.py                   # sounding wind and shear
python r4_era5.py ../data/r4/era5_points.csv ../data/r4/fluxes.csv
python r4_analysis.py && python r4_figures.py
```

Imagery: NASA GIBS / EOSDIS. Reanalysis: ERA5 (Copernicus Climate Change Service) via Google ARCO-ERA5. Soundings: IGRA v2 (NOAA NCEI), including Andoya during COMBLE. Dropsondes: JOANNE (George et al. 2021, EUREC4A). Sea-ice edge: EUMETSAT OSI SAF (OSI-402) via thredds.met.no.

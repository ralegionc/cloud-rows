# Cloud Street Atlas, round 2: pre-registration

Written 2026-12-21, before any round 2 label, classifier score, sounding, inversion estimate, sea-ice edge fetch or case-day image was looked at. What I already know from round 1: the detector's blind precision was 47% (K2 failed), so H1 to H5 were void. Unverified numbers were a flat wavelength vs BLH relation and a median aspect ratio of about 4.5. The only round 2 numbers seen before writing this were planning counts. There are 1,049 eligible candidates with n_agree >= 4 (833 global, 216 ice-edge), all with saved images. 96 of those candidates lie within 200 km and 3 h of an active IGRA radiosonde station. OSI SAF ice-edge files exist on thredds.met.no for 2006 and later.

## Part A. A classifier on top of the FFT detector

**Candidates.** These are eligible patches (same screen as round 1) with n_agree >= 4 in the 9-window test. That is one step looser than round 1's roll-field rule (>= 5), so the classifier has recall to work with.

**Fresh labelled set.** I draw 420 candidates that were not in round 1's blind set. The draw is stratified by sample (global or ice), n_agree (4, 5, 6 or more) and surface type (sea_frac >= 0.9, <= 0.1, or mixed coast). Cells get equal shares, capped by what each cell holds. Before labelling, each image goes to train (60%) or held-out test (40%), split by draw with a fixed hash. Images are shown in shuffled contact sheets, with no file names, scores or ERA5 values. Each gets one label:

- **S, street:** at least three roughly parallel, roughly evenly spaced cloud bands, spanning at least half the patch.
- **S?:** probably streets, but weak, partial or ambiguous.
- **OC:** open cells.
- **CC:** closed cells or stratocumulus without bands.
- **GW:** gravity waves, meaning wave bands across the flow, often near orography or in thin layers.
- **ST:** swath striping or other instrument artefacts.
- **CE:** coastline, sea-ice edge or a land surface pattern.
- **CI:** cirrus or thin high streaks.
- **CU:** unorganised cumulus.
- **OT:** other or unclear.

Positive means S only (strict). S plus S? is reported as lenient.

**Features**, all computed on CPU:

1. Round 1 features: C, A, R, contrast, mean, cloud fraction, n_valid, n_agree, and the ratio of the full-patch wavelength to the window wavelength.
2. Peak sharpness: the radial half-width of the whitened peak, and the ratio of the peak to the median of its annulus.
3. Harmonics: whitened power at twice the peak wavenumber, along the same direction, relative to the power-law background.
4. Sub-tile coherence: the circular spread of axes over valid windows, and the coefficient of variation of window wavelengths within the agreeing set.
5. Alignment: the angle between the roll axis and the ERA5 100 m wind, the angle to the 10 to 100 m shear vector, and the 100 m wind speed. Theory puts rolls within about 20 deg of the mean BL wind.
6. Striping: the angle between the wavevector and the MODIS along-track direction, plus the fraction of peak power that survives notching out wavevectors within 10 deg of along-track.
7. Surface context: sea_frac, distance to ERA5 sea ice, and sic_max.

**Model.** Logistic regression (standardised features) and a histogram gradient-boosting classifier are fitted on the training labels, plus the 150 round 1 blind labels used as extra training only. I pick the model with the higher grouped 5-fold CV average precision on the training set. The threshold is the lowest score at which CV precision is >= 0.85. Model and threshold are then frozen and scored once on the held-out set. There is no retuning after that.

**Consequence for K3.** Wind alignment is now an input, so the round 1 orientation check (K3) is circular. It is dropped as a check and reported only as a description.

## Part B. Boundary-layer depth

**ERA5 inversion base.** This uses ARCO-ERA5 temperature on pressure levels from 1000 to 500 hPa, plus surface pressure. Heights come from the hypsometric equation (dry air, ignoring virtual temperature, an error below 1%), and potential temperature theta from T and p. The inversion base is found with a Heffter-type rule. It is the bottom of the lowest layer above 100 m AGL and below 4 km where d theta / dz >= 0.005 K/m between consecutive levels, and where theta rises by >= 1 K from that base to the top of the stable layer. If no layer qualifies, it is NaN. The same rule is applied to the radiosonde profiles.

**Validation.** IGRA v2 soundings at 00 or 12 UTC, 2019 to 2023, from stations within 200 km and 3 h of a candidate patch. ERA5 BLH and the ERA5 inversion base are both taken at the station's grid point and launch hour. The metric is MALE, the median |ln(estimate / sonde inversion base)|. The **best BLH** is whichever of the two has the lower MALE, with a paired bootstrap CI on the difference. If the CI includes 0, I keep ERA5 BLH (the round 1 choice). The error variance sigma_h^2 = var(ln est - ln sonde) for the chosen estimate feeds the errors-in-variables step. Sonde errors and the station-to-patch mismatch are lumped into sigma_h, which makes it an overestimate, so the correction is an upper bound.

**K6.** At least 30 sonde matches with a valid inversion in the sonde and in both estimates. Otherwise I keep ERA5 BLH, and H1b is reported without the correction (void for the EIV part).

## Part C. Ice-edge fetch

The OSI SAF sea-ice edge product (OSI-402 family, daily 12 UTC, 10 km polar stereographic, NH and SH) is used for the day of the image, with ice meaning class >= 2 (open or closed ice). From the patch centre I step upwind along the ERA5 100 m wind direction at that patch, in 5 km steps, up to 1000 km. **Fetch** is the distance to the first ice cell. A patch is excluded if an ERA5 land cell (lsm > 0.5) comes first, or if no ice is found within 1000 km. If an OSI SAF file is missing, I fall back to ERA5 sic >= 0.15 and flag it.

**Anchor case days** come from the literature or published Terra imagery, fixed now:

| Region | Day | Source |
|---|---|---|
| Bering Sea | 2006-01-20 | NASA Earth Observatory, Terra |
| Bering Sea | 2013-04-07 | NASA Earth Observatory, Terra |
| Labrador Sea | 2015-04-09 | NASA Earth Observatory, Terra |
| Labrador Sea | 2020-03-02 | NASA Earth Observatory (VIIRS image, same day) |
| Fram Strait / Norwegian Sea | 2020-03-13 | COMBLE case (Geerts et al. 2022) |
| Fram Strait / Norwegian Sea | 2020-03-28 | COMBLE case, Fram Strait trajectories |

On each day I tile the region's open water with 128 km patches on a 1 deg latitude grid, at about 128 km longitude spacing. The boxes are Bering 54 to 64 N, 180 to 160 W; Labrador 52 to 66 N, 64 to 46 W; Fram/Norwegian 66 to 80 N, 10 W to 20 E. The ERA5 hour is the Terra local 10:30 time at each patch. Detector, screen and classifier are unchanged.

## Part D. Aspect ratio by regime

AR = lambda / h_best for classifier-accepted fields from the global, ice and anchor samples. Regimes are fixed here:

- **CAO:** sea_frac >= 0.9, dT = skt - t2m >= 3 K, |lat| >= 35.
- **Trade-wind:** sea_frac >= 0.9, |lat| < 30, not CAO.
- **Continental:** sea_frac <= 0.1.
- **Other:** everything else.

For each regime I report the median, IQR and p10 to p90, with cluster bootstrap CIs (over draws or case days, 2000 resamples). I also report an error-deflated log-AR spread: var(ln AR) minus sigma_h^2 minus the wavelength error variance. The wavelength error variance is the within-field variance of ln window wavelengths in the agreeing set, divided by n_agree.

## Kill criteria

- **K1, synthetic recovery:** as in round 1, rerun on the new code.
- **K5, precision:** held-out strict precision >= 0.80, and the 95% cluster-bootstrap lower bound >= 0.70. Recall on held-out true streets must be >= 0.5. If K5 fails, every round 2 hypothesis verdict is void, as in round 1.
- **K6, soundings:** see Part B.
- **K7, sample size:** at least 150 accepted global fields for H1b and H2b. At least 40 accepted fields with valid fetch, from at least 3 days or draws that each hold 3 or more, for H5b. At least 20 accepted fields per regime for any regime comparison. Below these, the hypothesis is reported as underpowered.

## Hypotheses

- **H1b, scaling with BLH error accounted for.** In the accepted global fields with h_best, the Deming slope of ln lambda on ln h is positive with a 95% CI lower bound above 0.3, and Spearman rho >= 0.3. The Deming error ratio is the wavelength error variance over sigma_h^2. *Supported* if both hold. *Weak* if the slope is > 0 but the conditions fail. *Failed* if the CI includes 0. I also report the OLS slope and the attenuation-corrected slope, OLS divided by the reliability 1 - sigma_h^2 / var(ln h).
- **H2b, aspect ratio:** median AR in [2, 6] and p10 to p90 inside [1, 12], on accepted global fields with h_best.
- **H3b, CAO wider:** CAO median AR > trade-wind median AR. The ratio of medians must exceed 1, with a CI that excludes 1.
- **H4b, stability:** in accepted sea fields, AR rises with dT (Spearman rho > 0, with a CI that excludes 0).
- **H5b, ice-edge known answer:** with day or draw fixed effects, the slope of ln lambda on fetch is > 0, with a CI that excludes 0. This pools the ice sample, global fields with valid fetch, and the anchor days. Per-anchor-day Spearman values are reported. Failure means a pipeline failure, not new physics. I also report h_best against fetch, since the BL should deepen downstream.
- **H7, which BLH.** In the sonde matches, the ERA5 inversion base has a lower MALE than ERA5 BLH (paired bootstrap CI on the difference excludes 0). This is motivated by reports that ERA5 BLH is poor in CAOs.

## Order of work

1. Draw and label the fresh set.
2. Compute features, fit and freeze the classifier, and score the held-out set (K5).
3. Score all candidates and the anchor-day patches.
4. Run the soundings and the ERA5 inversion base (K6, H7).
5. Compute fetch.
6. Test H1b to H5b.

Any deviation is added below with a date and the reason, before the affected outcome is looked at.

## Deviations

### Deviation R2-1 (2026-12-21, after labelling, before any feature, classifier score or outcome was computed)

The label counts came out as follows: S 36, S? 80, OT 102, CU 86, CE 45, CC 25, ST 16, GW 14, CI 14, OC 2. The held-out set holds only 10 strict streets. A classifier with recall >= 0.5 would therefore accept about 5 to 10 held-out images, and a lower bound of 0.70 on so few is close to unreachable even for a perfect classifier. Most of the visible roll fields went into S? (weak or partial streets, many of them cumulus rows over land), because I labelled strictly.

Changes:
1. **K5 strict stays exactly as registered** and is reported first.
2. I add a **lenient track** in which positive means S or S?. The lenient classifier is trained on lenient labels plus the round 1 blind "yes" labels, which were judged on a similar standard. Feature set, model choice rule, threshold rule (CV precision >= 0.85) and bar (held-out precision >= 0.80, lower bound >= 0.70, recall >= 0.5) are the same as the strict track.
3. The strict model uses only round 2 labels, because round 1 "yes" was not a strict judgement.
4. If strict K5 passes, the science runs on the strict classifier and the verdicts are as registered. If strict K5 fails and lenient K5 passes, the science runs on the lenient classifier, and every verdict is labelled *conditional on lenient labels*, not as a registered verdict. If both fail, everything is void.

### Deviation R2-2 (2026-12-21, after K5, before any round 2 science outcome was computed)

**K5 failed on both tracks.** The registered threshold rule (lowest score with CV precision >= 0.85) put the cut so high that only 3 of 180 held-out images were accepted, giving recall of 0.10 (strict) and 0.07 (lenient). The classifier ranks well: held-out AUC is 0.83 strict and 0.80 lenient, and lenient AP is 0.61 against a base rate of 0.24. But it cannot reach precision 0.80 at recall 0.5. As registered, **every round 2 hypothesis verdict is void**, and the classifier-accepted sample (5 global fields) is far below K7 anyway.

Before computing any wavelength, BLH, fetch or aspect-ratio outcome, I add an **exploratory track that does not use the classifier**. Its sample is the patches I judged to be roll fields by eye, blind to scores and ERA5:
- the round 2 labels S or S? (116),
- the round 1 blind "yes" labels (60),
- the anchor-day candidates (n_agree >= 4, eligible), which I label in the same blind way on shuffled sheets before their ERA5 outcomes are joined to anything I look at.

On this verified sample I run the H1b to H5b computations exactly as registered: same BLH choice rule, same Deming setup, same regimes, same fetch rule. Each result is labelled **exploratory (E1 to E5)**, never as a registered verdict. Selection by eye has its own bias (clear, wide streets are easier to see), and the write-up must say so. H7 does not depend on the classifier, but it is still void under the K5 rule, so its numbers are reported as description only.

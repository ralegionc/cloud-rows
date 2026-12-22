# Cloud Street Atlas, round 3: pre-registration

Written 2026-12-22, before any round 3 image was fetched or scored and before any round 3 profile was turned into a depth. It is committed to the local git repo before results.

## Why round 3

Round 2 showed that the scaling question is blocked by depth error as well as by detection. Against radiosondes, ERA5's error variance in ln(depth) was 0.79 (0.26 robust). That is larger than the field-to-field spread of ln(depth) in the verified sample (0.29), so a flat wavelength vs depth line says almost nothing. Round 3 replaces reanalysis depth with **measured depth from field campaigns** and matches each verified street field to a profile that is close in space and time.

## Campaigns and access

| Campaign | Regime | Profiles used | Access |
|---|---|---|---|
| COMBLE, Andoya, Norway | Arctic cold-air outbreak | IGRA v2 station NOM00001010 (Andoya, 69.31 N, 16.13 E), 2019-12-01 to 2020-05-31 | public NOAA NCEI. ARM's own COMBLE archive needs an account and is not used. Whether the IGRA record includes ARM's extra launches is not known; the IGRA record is used as is. |
| EUREC4A, Barbados | trade-wind | JOANNE Level 4 dropsonde circles (v2.0.0, Zenodo record 7692270): circle-mean temperature, humidity and pressure on a 10 m grid, 85 circles, January to February 2020 | public |
| ACTIVATE, US East Coast (optional add-on) | cold-air outbreak | King Air dropsondes and HSRL-2 mixed-layer heights | needs a NASA Earthdata login; no account was created |

**ACTIVATE rule.** If Earthdata credentials appear later (a .netrc on D: pointed to by NETRC), ACTIVATE is run as a pre-registered add-on with exactly the matching, selection and depth rules below. The dropsonde inversion base is computed with the same Heffter rule; HSRL mixed-layer height is a secondary depth. It gets its own minimum n (12 events over at least 5 days) and is reported per campaign and in a separate three-campaign pooled test. It never replaces the two-campaign primary result. If no credentials appear, the README says ACTIVATE was dropped for access reasons.

## Imagery and candidates

- MODIS **Terra and Aqua** true colour from NASA GIBS, same 128 km PNG patches at 0.5 km per pixel, same detector, cloud image and eligibility screen as rounds 1 and 2. Aqua is the same instrument on a 13:30 local orbit; adding it doubles the matching chances. The nominal image time is 10:30 (Terra) or 13:30 (Aqua) local solar time at the patch centre. GOES-16 is not used, because the detector is tuned to MODIS true colour.
- Patch grid: centres on a 64 km grid, half-overlapping. Exclude a patch if sea_frac < 0.5 (ERA5 land-sea mask over the patch).
- Each patch is scored with the **frozen round 2 lenient classifier** (p_lenient). This uses the same features, including ERA5 100 m wind, shear and context, read at the nominal image hour.

## Matching rule (fixed before looking)

An **event** is one profile: one Andoya sounding, or one JOANNE circle. A patch matches an event if all three hold:
- **space:** the patch centre is within **150 km** of the station (COMBLE) or of the circle centre (EUREC4A).
- **time:** the nominal image time is within **3 h** of the launch time (COMBLE) or of the circle mean time (EUREC4A).
- **date:** same UTC date as the profile, or within 3 h across midnight.

If a sounding has several patches, all are used. Overlapping events (circles on one flight, Terra and Aqua on the same sounding) are kept, and the event is the unit of analysis.

## Selection by blind hand verification (declared bias)

For each event, the eligible matched patches are ranked by p_lenient. The top **3** go to blind labelling (all of them if there are fewer than 3). Images are shuffled across both campaigns and shown with no scores, ids or ERA5 values. They are labelled with the round 2 scheme (S, S?, OC, CC, GW, ST, CE, CI, CU, OT). The two campaigns cannot be hidden from each other, since snow, sea colour and sun angle differ. A cap of **300 images per campaign** applies. If there are more, events are subsampled at random, with seed 2026122.

- A **verified field** is one labelled S or S? (lenient, as in round 2). Strict S only is reported as a sensitivity check.
- **Event wavelength** is the median lam_win over the event's verified fields. Events with no verified field drop out.
- **Selection bias, declared:** the sample is the fields the classifier ranks highest and that I then call streets by eye. It favours clear, regular, wide streets and says nothing about how common streets are.

**Verifier agreement.** A random 120 of the labelled images (or all, if fewer) are labelled again in a second blind pass, reshuffled with new ids. This is done by me (the same model) later in the same working session, not a day later, since I cannot wait a day. Agreement is Cohen's kappa on "S or S?" against the rest, and on the full label set. If the binary kappa is < 0.4, every round 3 result is labelled **fragile**.

## Measured depth

- **Primary depth h_m:** the same Heffter-type inversion base as round 2 (the lowest layer above 100 m and below 4 km where d theta/dz >= 0.005 K/m, with theta rising >= 1 K across the layer), applied to the sounding or to the circle-mean profile.
- **Secondary depth h_ml:** the mixed-layer top, meaning the lowest height above 100 m where virtual potential temperature exceeds its mean over the lowest 100 m to that height by 0.2 K.
- **K9:** if h_m is missing for more than 30% of matched events in a campaign, the secondary depth becomes primary for that campaign. This is decided on missingness only.
- **ERA5 comparison:** ERA5 BLH and the ERA5 inversion base are read at the profile location and hour. This gives the reanalysis error variance in each campaign, to compare with round 2's 0.79. It is description only.

## Minimum n and power (two-campaign case)

- **K8, minimum n:** at least 12 events with a verified field per campaign, spread over at least 5 distinct days, and at least 25 events pooled. Below this, the affected test is reported as underpowered, with descriptive numbers only.
- **Power:** with the Fisher z approximation at two-sided alpha 0.05, n = 25 pooled events gives 80% power only for |rho| >= 0.53 and 50% power at about 0.39. Per campaign, with n = 12, 80% power needs |rho| >= 0.73. A true slope of 1 gives rho of about 0.7 if the within-campaign sd of ln h is about 0.3 and the wavelength scatter is similar. If the within-campaign depth spread is only about 0.15 in ln units (plausible for the trade inversion), rho falls to about 0.45 and pooled power to about 60%. **A failed scaling test with n near 25 therefore cannot rule out moderate scaling.** This has to be said whatever the outcome.

## Hypotheses

- **H1c, scaling with measured depth (primary).** Pooled over the two campaigns, with campaign fixed effects: OLS slope of event ln lambda on ln h_m, with a cluster bootstrap over days (2000 resamples), plus the Spearman rho of campaign-demeaned values. *Supported* if the slope CI lower bound > 0.3 and rho >= 0.3. *Failed* if the slope CI includes 0 or the slope is <= 0. *Weak* otherwise. Per-campaign slopes and rho are reported with the same reading where K8 holds. The no-fixed-effects pooled slope is secondary, because it mixes regime with depth.
- **H2c, aspect ratio with measured depth.** Per campaign and pooled: AR = lambda / h_m, with the median and p10 to p90 and bootstrap CIs. *Supported* if the median is in [2, 6] and p10 to p90 lies inside [1, 12]. Comparison with the SAR median of about 2.9 is descriptive only.
- **H3c, CAO wider than trades.** COMBLE median AR > EUREC4A median AR, ratio CI excluding 1. *Failed* if the ratio is <= 1 or its CI lies below 1. *Inconclusive* otherwise.
- **H5c, fetch in COMBLE.** On every COMBLE date with at least one verified matched field, the box 67 to 75 N, 5 W to 20 E is tiled with 128 km patches (Terra and Aqua). The top 4 per date and sensor by p_lenient are blind-labelled together with the matched set, and they count against the 300 cap after the matched set. Fetch is traced upwind to the OSI SAF ice edge, same rule as round 2 but out to 2000 km, since Andoya lies about 1000 km or more from the Svalbard and Fram ice edge. Test: the slope of ln lambda on fetch, with date fixed effects and a cluster bootstrap over dates. *Supported* if it is > 0 with a CI that excludes 0. Known answer: a failure is a pipeline or sample failure. Minimum: 30 verified fields with valid fetch over at least 5 dates.
- **H8, the depth error really is smaller.** In each campaign, var(ln ERA5 inversion base - ln h_m) is reported. Round 3's premise holds if the matched-event spread of ln h_m (pooled, campaign-demeaned) exceeds 0.5 times the round 2 robust error variance (0.26), that is var > 0.13. If not, round 3 has the same flaw as round 2 (too little true depth contrast) and this is said up front.

## Order

1. Commit this file.
2. Fetch and score the patches.
3. Blind-label.
4. Run the second-pass agreement check.
5. Compute depths.
6. Run the tests.

Any deviation is dated below before the affected outcome is looked at.

## Deviations

(none yet)

### Deviation R3-1 (2026-12-22, technical, before any round 3 score or label)

Round 3 patches are not filtered to n_agree >= 4, so some have fewer than 2 valid sub-windows, and their sub-tile features (axis spread, wavelength spread) are undefined. The frozen logistic model cannot take NaN. These features are imputed with the round 2 training medians, and the number imputed is stored per patch. The model is the round 2 lenient model, refitted deterministically. Its scores match the stored round 2 scores exactly (max difference 0.0).

### Deviation R3-2 (2026-12-22, before any wavelength-depth outcome)

One of the 46 verified fields has no valid sub-window (n_agree = 0), so lam_win is undefined. Its full-patch peak wavelength (lambda_km) is used instead. Also recorded before outcomes: over all 470 profiles, the inversion base h_m is missing for 19% of Andoya soundings and 0% of JOANNE circles. The K9 switch is therefore decided on the matched verified events.

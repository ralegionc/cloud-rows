# Cloud Street Atlas: pre-registration

Written 2026-12-21, before any imagery was scored and before any ERA5 value was joined to an image.

## Question

Across the globe, does the spacing (wavelength) of cloud streets, which mark horizontal convective rolls, scale with ERA5 boundary-layer height (BLH)? What is the spread of the aspect ratio AR = wavelength / BLH? Theory and case studies give roughly 2 to 6, wider in cold-air outbreaks (CAOs).

## Prior work (searched 2026-12-21)

- **Stopa et al. 2022, GRL.** They classified more than 600,000 Sentinel-1 wave-mode SAR images over the open ocean and paired the roll wavelengths with ERA5 BLH. The aspect ratio was lognormal, with a mean of about 2.9 and a 5 to 95% range of about 1.1 to 5.8. Wang (2020 thesis, IMT Atlantique) reports similar numbers, mean about 3.4 and median about 2.8. **The ocean aspect-ratio question is therefore already answered for SAR rolls.** SAR sees rolls whether or not clouds form. It covers only the ocean, in 20 km vignettes, so the longest wavelengths are cut off.
- **Sundermann et al., EGU26-18004 (abstract only).** A Gabor-kernel index (COSI) applied to Arctic marine CAOs. It reports a "systematic increase" of wavelength with distance from the ice edge and defines the aspect ratio with cloud-top height, not BLH. It gives no numbers.
- Older case studies: Brümmer, Renfrew and Moore 1999 (Labrador Sea, 4 to 10 km); the Kelly 1984 review (aspect ratio 2 to 4); LeMone 1973 (aspect ratio rises with instability).

**Verdict: partly scooped.** What is still open, and what this project does:
1. Cloud streets seen in **optical** imagery, which form only when rolls are cloud-topped, over land as well as ocean and over a wider wavelength window (2 to 25 km). This is not the same population as SAR rolls.
2. An independent replication of the SAR aspect-ratio distribution with a different sensor and a different detector.
3. A quantified, automated version of the ice-edge fetch effect, which the EGU abstract reports only qualitatively.

## Data

- Imagery: MODIS Terra Corrected Reflectance (true colour), NASA GIBS WMS, 2019 to 2023. Each patch is 256 x 256 pixels at 0.5 km, so 128 km square. Pixels are made close to square by stretching the longitude extent by 1/cos(latitude).
- Sampling: each draw is a random date plus a random UTC hour. Patches go in the longitude band where local solar time is 10:00 to 11:00 (Terra's equator crossing is 10:30). The hour is the ERA5 hour, so every patch in a draw shares one ERA5 field. Latitudes run from -70 to 80. Patches are rejected when the solar zenith angle is above 75 deg or when the image has nodata pixels.
- A targeted ice-edge sample: NH from February to April and SH from August to October, with patch centres over open water within 600 km of the ERA5 sea-ice edge (sic >= 0.15).
- ERA5 (ARCO-ERA5, Google public bucket), hourly at 0.25 deg, averaged over the patch: BLH, 10 m and 100 m wind, 2 m temperature, skin temperature, SST, sea-ice cover.
- Stability proxy: skin temperature minus 2 m temperature (dT). Over sea this is the air-sea temperature difference. A CAO is a sea patch with dT >= 4 K. The 850 hPa temperature is not used, because the ARCO store ties it to all 37 levels and each hour takes about 35 s to read.

## Detector (2D FFT)

The grey image is detrended and Hann-windowed, then its power spectrum is taken over wavelengths of 2 to 25 km. The detector computes:
- the peak wavelength lambda,
- the orientation coherence C = |sum P e^(2i theta)| / sum P over the band,
- the anisotropy A, the peak power divided by the mean power on the annulus at the same |k|,
- the image contrast (standard deviation of the grey values).

A patch is a roll field when C, A and contrast pass thresholds. **The thresholds are set on a pilot set of patches that I label by eye, with no ERA5 data loaded, and are frozen before the join.** The roll axis is perpendicular to the peak wavevector.

## Checks (kill criteria)

- **K1, synthetic recovery.** Planted sinusoidal rolls plus noise and clutter must recover the wavelength within 10% (median absolute error) for wavelengths from 3 to 20 km. If not, the detector is fixed before anything else is run.
- **K2, precision.** In a blind sample of 100 detected patches, mixed with 50 rejected ones, I label rolls by eye with the scores hidden. Precision must be at least 70%. If it is lower, all hypothesis results are reported as void.
- **K3, orientation.** The roll axis should run along the boundary-layer wind (ERA5 100 m wind). The median axis-to-wind angle must be at most 30 deg, where chance is 45 deg. If not, the pipeline is suspect and the hypotheses are reported as void.
- **K4, sample size.** At least 300 roll fields globally and 60 in the ice-edge sample. If there are fewer, the result is reported as underpowered.

## Hypotheses

- **H1, scaling.** The slope of log lambda on log BLH across roll fields (OLS, bootstrap CI over draw-hours) is positive, with a 95% CI lower bound above 0.3, and Spearman rho >= 0.3. *Supported* if both hold. *Weak* if the slope is above 0 but the other conditions fail. *Failed* if the CI includes 0.
- **H2, aspect ratio.** The median AR lies in [2, 6], and the 10th to 90th percentile range lies inside [1, 12]. *Supported* if both hold.
- **H3, CAO aspect ratio.** CAO roll fields have a higher median AR than non-CAO sea roll fields, with the ratio of medians > 1 and a bootstrap CI that excludes 1.
- **H4, stability.** Within sea roll fields, AR rises with dT (Spearman rho > 0, with a CI that excludes 0). LeMone (1973) predicts this direction.
- **H5, ice-edge known answer.** In the ice-edge sample, lambda increases with distance from the ice edge. The slope of log lambda on distance, with draw-hour fixed effects, must be > 0 with a CI that excludes 0. This is a known answer. If it fails, I report it as a failure of the pipeline, not as new physics.

Exploratory only, with no verdict: land versus sea AR, and AR by latitude band.

## Deviations

Any change after this date goes in a dated section below, with a reason.

### Deviation 1 (2026-12-21, detector frozen on the pilot, before any outcome variable was joined)

The pilot was 26 draws (seeds 999 and 4242, never reused), about 770 patches. I labelled it by eye with only the surface-screening fields loaded (sea-ice, snow depth, land-sea mask). No BLH, wind or temperature values were loaded. What the pilot showed, and the changes it led to:

1. **Detector image.** Using the grey image let in desert dunes, snow, sea ice and coastlines. The FFT now runs on a "whiteness" cloud image instead: min(R,G,B), scaled between 0.25 and 0.75, times a low-chroma weight. Patches are excluded when ERA5 sea ice > 0.15 anywhere in the patch or when the patch-mean snow depth is >= 5 mm water equivalent. Cloud fraction (whiteness > 0.5) must be between 0.05 and 0.9.
2. **Wavelength band.** Below 3 km, the spectral peaks were dominated by MODIS scan striping: the wavevector clustered along the orbit track and the patches showed no rolls by eye. The band starts at 3 km, not 2 km.
3. **Detection rule.** Single-patch spectral scores (coherence, anisotropy) reached only about 30% precision. The false positives were cirrus streaks, swath seams, coastlines and lone cloud bands. The rule is now: in 9 overlapping 64 km windows, a window is valid when its spectrum has a radial hump (R >= 3, the sector power at the peak over a fitted power-law background) and is coherent (C >= 0.6). **A roll field needs at least 5 valid windows that agree in wavelength (+-30%) and orientation (+-20 deg).** The wavelength is the median over the agreeing windows, so the measurable range is **3 to 16 km**, not 2 to 25 km. Pilot precision under this rule was 5/8 strict and 6/8 counting borderline cases.
4. **Truncation.** The aspect-ratio distribution is truncated by the 3 to 16 km window. Every aspect-ratio result is reported together with the BLH range over which the window does not bind (H2 is assessed as pre-registered, and the truncation is reported alongside it).

The hypotheses, kill criteria (K1 to K4) and thresholds for verdicts are unchanged. Land patches stay in the confirmatory sample as pre-registered. Sea-only results are added as a sensitivity check.

### Deviation 2 (2026-12-21, sample size only, before looking at any ice-edge outcome)

The first ice-edge run (150 draws, seed 2) gave 51 roll fields, under the K4 minimum of 60. I added a second run of 150 draws (seed 3) and pool it with the first. This decision used only the count of detected roll fields. No wavelength-distance relation had been computed or plotted.

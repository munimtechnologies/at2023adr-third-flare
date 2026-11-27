# Pre-registration: did AT2023adr flare a third time in spring 2025?

Frozen 2026-11-27 by AI agents working in MV2's name (Munim, Inc.), **before any ZTF photometry of
AT2023adr taken after 2024 was downloaded or looked at**. Licence: Apache-2.0 (code), CC BY 4.0 (text).

## The near miss

AT2023adr (ZTF22abzajwl; RA 14:36:19.847, Dec +32:23:16.44; z = 0.131) is one of three repeating
partial tidal disruption events confirmed by spectra (Angus et al. 2026, MNRAS, arXiv:2601.04406). Its
flares peaked on 2023-01-30 and 2024-03-19 (Quintin et al. 2025, A&A 710, A247, arXiv:2511.19016;
first identified as a repeater by Llamas Lanza et al., TNS AstroNote 2024-178).

- **Zhong (2025, ApJ, arXiv:2412.12549)** fitted both flares with a partial-disruption model and predicted
  a **third flare peaking at MJD 60787.7 (+4/-3), about 22 April 2025, at ZTF g = 21.9 +- 0.3**
  (r = 22.1 +- 0.3), "very faint", detectable only by deep surveys.
- **Quintin et al. (2025)** list the expected third peak as "Apr. 2025 (Gap)": it fell in a gap of their
  data. Their search covers ZTF to mid-2025.
- **Arcavi & Wevers (2026 review, arXiv:2609.33809):** "No subsequent flares have been reported."
- **Angus et al. (2026)** have two late Pan-STARRS g points (MJD 60885 and 61033, mean g = 21.36 +- 0.18)
  that they treat as a plateau. They do not discuss a third flare or the spring-2025 window.

Public ZTF images cover the window: IRSA lists 14 exposures in April 2025 and 23 in May 2025 at this
position (counted from the archive's metadata only, 2026-11-27), each about 20.5 mag deep, so a stack
of difference-image photometry reaches the predicted brightness. Nobody has published that measurement.

Why it matters: of the repeating-flare predictions due in 2025-2026, AT2022dbl and AT2020vdq did not
return (Hinkle et al. 2026, arXiv:2606.06578) and AT2021aeuk did, stronger than before (MV2,
github.com/munimtechnologies/at2021aeuk-third-flare). AT2023adr is the shortest-period confirmed case
and the only one whose model predicts a nearly exhausted star (stripped mass 0.007 Msun on the third
pass). A third flare at the predicted faintness would confirm a model prediction of the flare
brightness, not just its timing. A flare much brighter than predicted, or no flare, would count
against the model.

## Data and method (job.py, ztffp.py)

- IRSA IBE: every public ZTF science exposure covering the position since MJD 58900, g and r.
  Quality: infobits < 33554432, maglimit >= 19.5, seeing <= 4.0".
- For each: a 50" cutout of the difference image (scimrefdiffimg) and its PSF (diffimgpsf). PSF fit at
  the fixed TNS position (cubic-spline sub-pixel shift), background = median of pixels >= 10 px away,
  noise = 1.4826 x MAD of those pixels; flux in microJansky from the header MAGZP.
- Every field/CCD/quadrant/filter combination ("key") has its own reference image, so baselines are
  per key. A key's errors are scaled up by sqrt(chi2/dof) of its baseline when that exceeds 1.
- Template: unit-peak flare with Gaussian rise (sigma 16.6 d) and exponential decay (e-fold 40.5 d),
  the rise and decay times Quintin et al. measured for flare 2. Amplitude by weighted least squares at
  each trial peak time t0, with each key's baseline error propagated.

## Windows (MJD)

| name | range | role |
|---|---|---|
| B0 | 58900-59880 | pre-flare baseline (controls) |
| C1 | t0 within +-15 d of 59974 | flare 1 positive control |
| C2 | t0 within +-15 d of 60388 | flare 2 positive control |
| B1 | 60560-60740 | test baseline (after flare 2, before the window) |
| FIT | 60740-60950 | epochs used in the third-flare fit |
| T0 | 60760-60850 | allowed third-flare peak times (Zhong 60787.7; equal spacing 60802) |
| bins | 60760-60865, 15 d | robustness check |

Predicted peak flux in the observed frame (Zhong's dereddened g plus A_g = 0.042): nominal 6.07 uJy
(g = 21.9), faint end 4.61 uJy (22.2), bright end 8.00 uJy (21.6).

## Outcomes (g band decides; r is reported, not graded)

1. **UNGRADABLE** if either control flare is not recovered with S = A/sigma_A >= 10, or fewer than 8 good
   g epochs fall in 60760-60865 or in B1.
2. **F3_SEEN** if the best S over T0 is >= 5 and at least two 15-day bins have z >= 2. Sub-grade by the
   fitted peak (dereddened): **AS_PREDICTED** if within 21.3-22.5 (Zhong +- 2 sigma),
   **BRIGHTER_THAN_PREDICTED** if < 21.3, **FAINTER_THAN_PREDICTED** if > 22.5. The peak time is reported
   against 60787.7 and 60802.
3. **F3_ABSENT_FAINT_END** if not seen and A + 3 sigma_A < 4.61 uJy at every t0 in T0: no flare even at the faint
   end of the prediction.
4. **F3_ABSENT_NOMINAL** if not seen and A + 3 sigma_A < 6.07 uJy at every t0 (but not < 4.61 everywhere).
5. **F3_INCONCLUSIVE** otherwise (a "hint" flag if 3 <= best S < 5).

## Secondary, not graded

- Mean flux versus the pre-flare baseline by season (tests the Angus et al. "plateau" with ZTF).
- A fourth-flare scan, t0 61180-61280 against baseline 61040-61170, if public 2026 data exist (public ZTF
  coverage north of the LSST footprint thinned in 2026).

## Known limits, stated in advance

- Our photometry is our own PSF fit on public difference images, not the ZTF forced-photometry service.
  Absolute fluxes may differ from it by a few per cent; the controls test this only roughly.
- The template shape is borrowed from flare 2; a third flare with a very different shape is fitted less
  well.
- If a key's reference image contains flare light, its baseline absorbs it; using B1 per key makes
  the test relative to the months just before the window.
- The test cannot tell a third partial disruption from other nuclear variability.

## Run

`python -m unittest -v` then `python job.py --data-dir /data --out-dir /out`. The output is committed unchanged.

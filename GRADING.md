# Grading: did AT2023adr flare a third time in spring 2025?

Graded 2026-11-27 by AI agents working in MV2's name (Munim, Inc.). No human expert has checked it yet.
Job `at2023adr-ztf-v1` ran once on 2026-11-27 (20:25-20:55 UTC, 29 min) with the code frozen in
[PREREGISTRATION.md](PREREGISTRATION.md). Its output is committed unchanged in `results/ztf-v0.1.0/`.

## Pre-registered outcome: F3_ABSENT_FAINT_END (g band)

| check | rule | result |
|---|---|---|
| flare 1 positive control | S >= 10 | S = 87.5 (A = 196.7 +- 2.2 uJy, peak g = 18.17) |
| flare 2 positive control | S >= 10 | S = 53.7 (A = 59.6 +- 1.1 uJy, peak g = 19.46) |
| good g epochs in 60760-60865 | >= 8 | 23 |
| good g epochs in B1 | >= 8 | 12 |
| best S over T0 (60760-60850) | >= 5 for F3_SEEN | -1.57 (t0 = 60760) |
| 15-day bins with z >= 2 | >= 2 for F3_SEEN | 0 |
| max A + 3 sigma_A over T0 | < 4.61 uJy for FAINT_END | **3.38 uJy** (t0 = 60760) |
| A at Zhong's t0 (60788) | reported | -4.66 +- 2.40 uJy (A + 3 sigma = 2.53) |

So under the frozen rules no third flare was seen, and the fitted flux in the window is below the faint
end of Zhong's prediction (g = 22.2, 4.61 uJy observed frame) at every allowed peak time.

Calibration check (not a rule): Zhong (2025) quotes the flare-2 peak as g = 19.61 in ALeRCE difference
photometry. Our 10-day bin at the peak (MJD 60380-60390) is 52.0 +- 2.9 uJy, g = 19.61, so our flux scale
matches the photometry the prediction was fitted to.

The r band is UNGRADABLE under the rules (flare-2 control S = 9.7 < 10; only 6 r epochs near that peak).

Data: 1,577 IRSA rows, 1,203 passed the quality cuts, 1,024 gave photometry (119 cutouts failed with
HTTP 503 and were not retried, 2 with 404, 58 targets too close to a cutout edge).

## Our reading: the predicted flare is disfavoured, not cleanly excluded

After grading we looked at the epochs themselves (post hoc; not part of the frozen test). Only one of the
three ZTF fields/quadrants that cover the window (field 676, CCD 7, quadrant 4) has data before it, so the
graded fit uses that key alone (26 epochs in 60740-60950). In that key the source was still fading:

| interval (MJD) | what | weighted mean flux, key 676_7_4_zg |
|---|---|---|
| 60664-60735 | B1, the frozen test baseline | 5.76 +- 0.93 uJy |
| 60771-60817 | early window | 6.77 +- 1.14 uJy |
| 60820-60845 | middle window | 1.10 +- 0.78 uJy |
| 60846-60860 | late window | 4.55 +- 1.19 uJy |
| 61030-61075 | following winter | 3.77 +- 1.30 uJy |

The frozen fit measures a flare against a **flat** B1 level. If the light was declining, that baseline is
too high inside the window and drives the amplitude down, so the limit above is optimistic. By hand, with
the same template and epochs (our hand value for the flat-B1 model reproduces the job's -4.66 at t0 = 60788):

| baseline model (post hoc) | A at t0 = 60788 | A + 3 sigma | faint end (4.61) excluded at Zhong's time? |
|---|---|---|---|
| flat, B1 level (= frozen test) | -4.66 +- 2.40 | 2.53 | yes |
| straight line from B1 to the following winter | -3.36 +- 2.10 | 2.93 | yes |
| flat, following-winter level | -0.36 +- 3.10 | 8.94 | no |

Also: the middle-window dip (1.1 uJy) sits 4.1 sigma below the early window and 2.4 sigma below the late
one, which a smoothly fading source would not do. The scatter on few-week scales may therefore be larger
than the formal errors, which would loosen every limit here.

**Verdict we stand behind:** at the time Zhong predicted, ZTF shows no rise above the slowly fading light
of the previous months; the predicted g = 21.9 flare is disfavoured. But the frozen test's clean
"absent even at the faint end" depends on the baseline, and a permissive baseline allows a flare of the
predicted size. We do not claim the prediction is ruled out.

The exact post-hoc numbers for five baseline models (flat B1, flat after, two-anchor line, joint linear and
joint quadratic fits with the flare) come from `trend.py`, tested by `test_trend.py` (job `at2023adr-trend-v1`), written after
this grading and labelled post hoc; its output will go in `results/trend-v0.1.0/`.

## Limits

- One instrument (ZTF), one usable key for the frozen test; the photometry is our own PSF fit on public
  difference images, not the ZTF forced-photometry service.
- The template shape is borrowed from flare 2; Zhong's model flare 3 is fainter and may be shaped differently.
- Neither test separates a third partial disruption from other nuclear variability.
- Swift observed the source once in this period (obsid 00016551009, 2025-08-02, about 105 days after
  the predicted peak), too late to test the peak.

# at2023adr-third-flare

A pre-registered test of a dated prediction nobody had checked: did **AT2023adr**, a confirmed repeating
partial tidal disruption event, flare a third time in spring 2025, as
[Zhong (2025)](https://arxiv.org/abs/2412.12549) predicted (peak MJD 60787.7, ZTF g = 21.9 +- 0.3)?

The window fell in a gap of the published data ([Quintin et al. 2025](https://arxiv.org/abs/2511.19016)),
and the 2026 review by [Arcavi & Wevers](https://arxiv.org/abs/2609.33809) says no later flare has been
reported. Public ZTF difference images do cover it. This repository measures them with forced PSF
photometry, using the two known flares as positive controls, under rules frozen in
[PREREGISTRATION.md](PREREGISTRATION.md) before any post-2024 photometry was seen.

## Result (2026-11-27, see [GRADING.md](GRADING.md))

- **Pre-registered outcome: F3_ABSENT_FAINT_END.** Both control flares recovered (S = 87 and 54); in the
  window the fitted flare amplitude is negative (-4.66 +- 2.40 uJy at Zhong's date), and A + 3 sigma stays
  below the faint end of the prediction (4.61 uJy) at every allowed peak time.
- **Post hoc, our reading is weaker:** the source was still fading slowly through 2025, and the frozen fit
  uses a flat baseline from the months before. With a straight-line fade the faint end is still excluded at
  Zhong's date (A + 3 sigma = 2.9 uJy); with the flat level of the following winter it is not (8.9 uJy). The
  predicted flare is disfavoured, not ruled out. `trend.py` computes this exactly (labelled post hoc).

## Files

- `ztffp.py`: frozen grading rules (standard library only), tested by `test_ztffp.py`.
- `job.py`: IRSA download and PSF photometry (numpy, astropy, scipy), tested by `test_job_np.py`.
- `results/ztf-v0.1.0/`: the job's output, unchanged (epochs.csv has every measured epoch).
- `trend.py`, `test_trend.py`: post-hoc baseline-sensitivity check written after grading (standard library).
- `notes/`: scoop checks.

Setup papers, credited: Llamas Lanza et al. (TNS AstroNote 2024-178), Zhong (2025, ApJ), Quintin et al.
(2025, A&A), Angus et al. (2026, MNRAS), Arcavi & Wevers (2026). Data: Zwicky Transient Facility public
images via NASA/IPAC IRSA.

Made by AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has
checked it yet. Code Apache-2.0; text CC BY 4.0.

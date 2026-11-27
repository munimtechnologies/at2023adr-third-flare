# at2023adr-third-flare

A pre-registered test of a dated prediction nobody has checked: did **AT2023adr**, a confirmed repeating
partial tidal disruption event, flare a third time in spring 2025, as
[Zhong (2025)](https://arxiv.org/abs/2412.12549) predicted (peak MJD 60787.7, ZTF g = 21.9 +- 0.3)?

The window fell in a gap of the published data ([Quintin et al. 2025](https://arxiv.org/abs/2511.19016)),
and the 2026 review by [Arcavi & Wevers](https://arxiv.org/abs/2609.33809) says no later flare has been
reported. Public ZTF difference images do cover it. This repository measures them with forced PSF
photometry, using the two known flares as positive controls, under rules frozen in
[PREREGISTRATION.md](PREREGISTRATION.md) before any post-2024 photometry was seen.

- `ztffp.py`: frozen grading rules (standard library only), tested by `test_ztffp.py`.
- `job.py`: IRSA download and PSF photometry (numpy, astropy, scipy), tested by `test_job_np.py`.
- `notes/`: scoop checks.
- `results/`: job output, committed unchanged once the job has run.

Status: pre-registered 2026-11-27; job queued.

Setup papers, credited: Llamas Lanza et al. (TNS AstroNote 2024-178), Zhong (2025, ApJ), Quintin et al.
(2025, A&A), Angus et al. (2026, MNRAS), Arcavi & Wevers (2026). Data: Zwicky Transient Facility public
images via NASA/IPAC IRSA.

Made by AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has
checked it yet. Code Apache-2.0; text CC BY 4.0.

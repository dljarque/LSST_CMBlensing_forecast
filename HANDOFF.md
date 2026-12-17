# Handoff

2026-12-14, ~18:50 (Europe/Madrid) · office computer (`office-laptop`) · branch `main` (last HEAD event: `c49ba8e`, pull, 11:22)

## Goal

Validate the Limber C_L^κκ theory on the 10 CoLoRe ensemble boxes and choose the κκ scale cut (lmin, lmax) where the σ8 bias stays below SO-like 1σ (ideally 0.5σ). The errors are Gaussian with fsky = 0.4, with and without SO MV reconstruction noise. This feeds the LSST × CMB-lensing forecast paper.

## Status

- `notebooks/validation/kappa_auto_validation_10boxes.ipynb` runs the full pipeline (scale-cut section from cell 25):
  - **Theory:** Limber, using the `pk_linear.dat` P(k) averaged over the boxes. Units h/Mpc → 1/Mpc, renormalised to `sigma_8` with a top-hat integral, CubicSpline in log–log, CoLoRe growth, Gaussian smoothing with R² = 2² + (19/84)dx².
  - **Data:** C_L of the 10 boxes averaged at the C_L level, no noise and with SO noise (`get_ensemble_cls`).
  - **Fit:** analytic GLS of C_L = A·C_L^th. σ(σ8) = σ8,fid/(2√F), a single SO-like realisation error (Gaussian, fsky = 0.4, ± N_L). The uncertainty of the 10-box mean is not included, by design.
  - **Scan:** 60 log bandpowers in [20, 2000], over every (lmin, lmax) pair of bin edges.
  - **Figures:** PDFs in `data/ensembles/plots/` (`kk_residuals_ensemble_mean`, `sigma8_pull_maps`, `sigma8_vs_scale_cuts`). They need LaTeX (latex, dvipng, cm-super).
- **Full range [20, 2000], cell 39:**
  - no noise: σ8 = 0.8276 ± 0.0005 (+0.30%, pull +5.43)
  - SO noise: σ8 = 0.8208 ± 0.0038 (−0.52%, pull −1.13)

## Unpushed changes

- `git status` was not run, because there was no shell on the device. **Check it before committing.**
- `notebooks/validation/kappa_auto_validation_10boxes.ipynb` was modified at 17:45, after the 11:22 pull, so it probably has uncommitted changes.
- `HANDOFF.md` is new.

## Open issues

1. **Noise vs no-noise gap (cell 39):** σ8 differs by 0.8% between the two cases. With the mean N_L subtracted, they should agree to about 0.2 σ_SO. **To be checked.**
2. **High-L excess:** data/theory − 1 ≈ +0.7–0.8% for L ≳ 1200 (ensemble_1, noiseless, 2–3σ per bandpower). It drives the noiseless pull positive at high lmax.
3. **Edge-Limber effect, not yet in the theory.** With the kernel cut at z_max = 3.8, the exact C_L is 0.15–0.24% below Limber for 75 ≲ L ≲ 500. That's about −0.1% in σ8, and about 0.2σ with SO noise. Decision: apply it as a validation-only correction, not in the forecast model.
4. **Low-lmax bias:** an earlier 10-box version showed −0.5% to −0.9% in σ8 for lmax ≤ 300, more than issue 3 explains. **Re-check** with the current pipeline.
5. **Paths:** `'../data/...'` from `notebooks/validation/` points to `notebooks/data/`. **Check** that the paths resolve on a clean run.
6. **`utils/colore_cls.py::compute_cls_kk`:** passing `lmax` causes a shape mismatch, and `hp.synfast` is unseeded, so the noise realisation isn't reproducible.

## Tried and ruled out

- **CAMB vs `pk_linear.dat`:** a units bug in the plot only; they agree to < 0.17%. The theory now uses `pk_linear.dat`.
- **CAMB `kmax`:** only affects the σ8 normalisation. k > kmax contributes 0 after the smoothing.
- **Limber at low L:** +1.2% at L = 10, ~0 by L = 50, far below cosmic variance. Not the cause of the low-L scatter.
- **Pixel window:** not needed; the data rules out the ~8% suppression at L = 1000.
- **Lognormal P(k) for κ:** ruled out; the data matches linear theory to ~0.3%.
- **Grid posterior:** too coarse; replaced by the analytic GLS solution.
- **PCHIP vs CubicSpline:** no difference.

## Hypotheses

- **High-L excess:** the smoothing model (the (19/84)dx² term), or aliasing from point-sampling κ near L ≳ nside = 1024.
- **Noise gap:** an inconsistency between the N_L used to generate the noise and the N_L subtracted, in ℓ range or indexing.

## Next steps

1. Run `git status` and commit the notebook if appropriate.
2. Issue 1: compare the box-averaged `cl_kk_noise − cl_kk` per bandpower with its expected scatter.
3. Issue 5: run the notebook from scratch.
4. Add the edge-Limber ΔC_L to the validation theory and redo the pull maps.
5. High-L excess: rerun one box at nside = 2048, or with a different `r_smooth`.
6. Choose the cut from the SO-noise pull maps (|pull| < 1 and < 0.5). Keep lmax ≲ 1000 for now.
7. Fix the `compute_cls_kk` shape bug and seed the noise realisation.

## How to run

- Run all cells in `notebooks/validation/kappa_auto_validation_10boxes.ipynb`. Settings are in cell 37: `fsky_SO = 0.4`, `nbins_cuts = 60`, `lmin_bins = 20`, `lmax_bins = 2000`.
- Inputs: `data/ensembles/ensemble_{1..10}/` (`cosmo_params.json`, `pk_linear.dat`, `cls/cl_kk.npz`, `cls/cl_kk_noise.npz`) and `data/noise_files/nlkk_SO_MV.dat`.
- Conda environment: **to be checked**.

## History

- First handoff in this folder.

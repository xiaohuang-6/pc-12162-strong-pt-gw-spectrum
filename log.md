# Verification & Audit Log — PC-12162

- Source archive: 8 completed $N=192$ 3D Higgsless bag-EoS shards (`results_0.json`–`results_7.json`), `problem.json`, and `solve.cpp`, losslessly compressed with `gzip -9 -n` into `data/` alongside `solve_fixed.cpp.gz`, `sph1d_fv.cpp.gz`, `auxiliary_checks.json.gz`, and `data/manifest.json`.
- Code audit: byte-for-byte identical `solve.cpp` to `PC-3816` (`#7294`) and `PC-5808` (`#7297`). Identified and patched even-$N$ Nyquist asymmetry in `projL()`/`LTspec()`/`gw_*()`, latent missing final `gw_history` push (not triggered in these 8 shards, demonstrated at $N=48, t_{\mathrm{after}}=2.3$), duplicate final `snapshot` (`dup_snaps=1` in original runs), `alpha_==0` division guard, and added `clamp_ep`/`clamp_v` diagnostics.
- Auxiliary controls compiled with GCC 14.3 + Cray FFTW 3.3.10.11 and archived in `data/auxiliary_checks.json.gz`:
  - 1D spherical FV convergence to Espinosa et al. (2010) (`0.956–0.974` at `dr=dw=0.125`), plus finite wall-width suppression at `dr=dw=1.0`.
  - Differential even-$N$ Nyquist bound at $N=64$ across 4 corners (`|ΔFULL| ≤ 3.934e-11`, `|ΔTT| ≤ 3.620e-04`, `clamp_ep=clamp_v=0`).
  - `dt`/`gw_every` refinement at $N=64$ (`≤ 0.76%` shift on `GW_FULL`).
  - Matched constant-$v_w$ controls at $N=64$ (`<veff> = D_max/t_c` explains `88.3%` and `90.7%` of the `GW_FULL` drop, leaving `-5.2%` / `-6.2%` relative to total `GW_FULL`).
  - Isolated single-bubble spherical controls at $N=64$ (`GW_TT/FULL` grid-anisotropy ratio check).
  - `alpha` positivity/clamp stability-boundary scan at $N=48$ and $N=64$ (`alpha=1.0, vw=0.50, g=0` fails with `84.9M` `Ep` clamps and `inf`/`nan`, persisting at `dt=0.125`).
- Deterministic verification: `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` executed twice with byte-identical `check_output.txt` (SHA-256 `19a2af37d8a5284415b782db9668d302dd99b7f017f8d751b39ed3a003b42e02`, `9/9` real-observable tamper tests rejected).

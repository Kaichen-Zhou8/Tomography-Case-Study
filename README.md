# Case Study III – Principles of Tomography: Code Skeleton (released-data version)

Skeleton only: file headers, function signatures, section subtitles, and TODO steps. No implementation.
Task IDs (C01-C28) match the team task sheet.

## Provided course files (now released)
Put these on the MATLAB path (see `setup_project.m`). Do not copy or rewrite them.

| Provided item                | Used by                                                                      |
|------------------------------|------------------------------------------------------------------------------|
| `make_phantom(p, kind)`      | only through `utils/get_phantom.m`; kind = 'shepp' (default) or 'brain'       |
| `Aref.A`                     | reference check of `make_forward` (bench, w = 0.8 px); loaded in `config/load_reference_matrix.m` |
| `make_scanner(seed)`         | challenge scripts; returns struct with fields A, w, q, p, side                |
| `score_design(D, S)`         | challenge Steps 1 and 3 ONLY (never inside choose_measurements)              |
| `choose_measurements.m` stub | start from the instructor stub; keep its name and input order                |

Every file header carries a `PROVIDED DATA:` tag saying which of these it needs.

## Folder layout (organized by part)
```
config/                 scanner parameters, reference-matrix loader
utils/                  get_phantom, phantom_regions, relative_error, show_image, save_figure
part1_forward_problem/  geometry, forward model, noise, reading A
part2_inversion/        reg_recon, tests, checkpoint check, E1-E4
part3_anomalies/        add_anomaly, detectability, E5-E6
part3_missing_data/     A_K tools, recoverability map, scenarios M1-M3, E7-E8
part3_challenge/        choose_measurements, baselines (Step 1), evaluation (Step 3)
discussion/             Q1 model-mismatch experiment
publish_all.m           runs every part for published output (C26)
checkin_demo.m          12/2 and 12/7 demo (C27, C28)
```

## Ground rules (from the assignment)
- Write model-building and reconstruction code yourself. Allowed: norm, plotting, and pinv on the bench scanner only.
- Backslash only on square systems. Never form an inverse at clinical size.
- Not allowed: svd, null, rank, cond, radon, iradon, other tomography functions.
- No loops over pixels to build a matrix. Test every function on a hand-checkable example.
- choose_measurements may use only A and Part I-II tools; no phantoms, no simulate-and-reconstruct,
  no score_design, no trial-subset solves; under 5 s.

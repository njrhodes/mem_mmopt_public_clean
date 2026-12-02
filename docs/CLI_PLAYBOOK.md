# CLI playbook

Run everything from the repository root in Git Bash. `bash mem.sh help` lists every command.

## 0. Setup

- R 4.6.1 and Pmetrics 3.2.6. `mem.sh` runs `$RSCRIPT`; set it in every new window:

```bash
export RSCRIPT="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$RSCRIPT" --version      # must print 4.6.1
```

- Private inputs (never in Git; obtain through the authorized data workflow):
  - `Pmetrics/private/raw/` - raw development and holdout exports.
  - `Pmetrics/private/adjudication/` - `local_exclude_ids.csv`, `valid_expected_unwanted_outeq_ids.csv`, `valid_obs_duplicate_adjudication.csv`, `valid_analytical_adjudication.csv`, `valid_crrt_false_positive_ids.csv`, `MEM_VALID_obs_mdv.csv`, `cens_run23_patch_targets.csv`, `cens_run23_expected_excluded.csv`, `valid_opt_regimen_overrides.csv`.
  - `Pmetrics/Runs/15/` - the published Run 15 (support points, gamma, data file).
- Everything else under `Pmetrics/src/`, `Pmetrics/Runs/` and `Pmetrics/generated/` is rebuilt by the commands below.

## 1. Reproduce the paper (minimum path)

**C** = compute (fits, MMopt or simulation). Run in this order.

| Step | Command | Makes | Used for |
|---|---|---|---|
| 1 | `bash mem.sh prep-local prepare --overwrite` then `bash mem.sh prep-local check` | development data | all model runs |
| 2 | `bash mem.sh prep-valid prepare --overwrite` then `bash mem.sh prep-valid check` | holdout data | all validation |
| 3 | `bash mem.sh analysis export15` then `bash mem.sh analysis repro15 --overwrite` (C) | Run 1500 = Run 15 prior in 3.2.6 | every analysis |
| 4 | `bash mem.sh mmopt scan --run=1500` (C, ~1.3 h) | 1,776 MMopt designs | Figure 3, Figure S1 (3-h extended infusion drawn; continuous-infusion designs stay in the scan file and are reported in Results) |
| 5 | `bash mem.sh valid fitocc --pair=15 --overwrite` (C) | fits 1501-1503 | Tables 1-4, S1, S2 |
| 6 | `bash mem.sh valid plasmacheck` then `bash mem.sh valid fitplasma --pair=15 --overwrite` (C) | fits 1521, 1522, 1531 (plasma-conditioned forecasts) | Tables 3, 4, S1, S2 |
| 7 | `bash mem.sh valid-opt all --overwrite --pair=1500-15` (C) then `bash mem.sh valid-opt errors --pair=1500-15` | per-cycle 3-sample MMopt, timing groups, errors | Tables 1-4, S1, S2; Figures 1, 2 |
| 8 | `bash mem.sh sim run --run=15 --overwrite` (C) | population simulation | Figure 4 |
| 9 | Sensitivity models, for Table S2 only (C, long): `bash mem.sh analysis fit --overwrite` (21); `bash mem.sh cens fit --overwrite` (23); `bash mem.sh analysis fit25 --overwrite` (25); then for each of 22, 24, 26: `valid fitocc --pair=N --overwrite` and `valid fitplasma --pair=N --overwrite`; then for each of 21-22, 23-24, 25-26: `valid-opt all --overwrite --pair=P` and `valid-opt errors --pair=P` | Runs 21/23/25 and their validation | Table S2 |
| 9b | After step 9: `bash mem.sh sim run --run=21 --overwrite`, then the same for `--run=23` and `--run=25` (C) | population simulations of Runs 21/23/25 (need fits 2201-2203, 2401-2403, 2601-2603 from step 9) | Figure S3 |
| 9c | `bash mem.sh long-forecast run --overwrite` (read-only; uses Runs 1500, 1502 and 1531 from steps 3, 5 and 6) | `Pmetrics/generated/long_forecast/` | Figure S2 |
| 9d | `bash mem.sh random-forecast check`, then `bash mem.sh random-forecast fit` (C; one fit per occasion-1 plasma position, Runs 16001+; resumes), then `bash mem.sh random-forecast summarize` | every (one occasion-1 plasma -> occasion-2 plasma) pair, patients weighted equally | Table S3 |
| 10 | `bash mem.sh manuscript build` | `Pmetrics/generated/manuscript/` + `MANIFEST.csv` | the paper |

**Forecast designs (Table 3; Valid.R Decision 15).** Occasions pool plasma and ELF (an occasion = all samples within 24 h of its first sample). Forecasts are conditioned on plasma only; ELF is never used to predict anything.

| Fit | Used for the individual prediction | Predicted | Endpoint |
|---|---|---|---|
| x21 | first occasion-1 plasma | later occasion-1 plasma | `fwd_plasma1` |
| x22 | first two occasion-1 plasma | later occasion-1 plasma | `fwd_plasma2` |
| x31 | all occasion-1 plasma | occasion-1 ELF | `plasma_to_elf` |
| x31 | all occasion-1 plasma | occasion-2 plasma | `occ1_to_occ2` |

Fits 1511/1512 (`fitcond`, conditioning on either matrix and scoring earlier and later samples) are superseded and not used by any table.

**Timing groups (Figures 1-2, Table 4; `Valid_opt.R`).** Distance = real clock time from a sample to the nearest of its own dosing cycle's three individual MMopt times. Plasma: inside within +/-0.5 h, between 0.5-2 h, outside > 2 h. ELF: inside within +/-2 h, outside > 2 h. Between samples stay in every file but are not compared. Figure 2: in-sample residuals (observed - predicted, mg/L), inside vs outside, Welch t and F tests (`Figure_2_residual_tests.csv`). Table 4: plasma-conditioned forecasts only (`fwd_plasma1`, `occ1_to_occ2`, `plasma_to_elf`), grouped by the conditioning plasma samples (inside = at least one inside; outside = all > 2 h).

`manuscript build` stops with a message if the Figure S2, Figure S3 or Table S3 inputs are missing.

Step 10 is read-only. It rebuilds every paper table and figure from the results of steps 1-9, copies them under the paper's names into `Pmetrics/generated/manuscript/`, and writes `MANIFEST.csv` (for each item: file, built from, source results with dates, builder, versions, whether it is current against its newest source, and a checksum of the promoted file). `build` refuses to clear the folder if a promoted file was edited after the last build (`--force` overrides, after you have copied it elsewhere). `bash mem.sh manuscript list` prints it.

Paper item -> output:

| Item | File in `generated/manuscript/` |
|---|---|
| Table 1 | `Table_1_cohort.csv` |
| Table 2 | `Table_2_occasions.csv` |
| Table 3 | `Table_3_forecast.csv` |
| Table 4 | `Table_4_inside_outside.csv` |
| Figure 1 | `Figure_1_error_bands.tiff/.svg` |
| Figure 2 | `Figure_2_inside_outside_residuals.tiff/.svg` (tests: `Figure_2_residual_tests.csv`) |
| Figure 3 | `Figure_3_mmopt.tiff/.svg` |
| Figure 4 | `Figure_4_stingray.tiff/.svg` |
| Table S1 | `Table_S1_noise_floor.csv` |
| Table S2 | `Table_S2_sensitivity.csv` |
| Table S3 | `Table_S3_random_forecast.csv` |
| Figure S1 | `Figure_S1_mmopt_severe.tiff/.svg` |
| Figure S2 | `Figure_S2_longitudinal_forecast.tiff/.svg` |
| Figure S3 | `Figure_S3_stingray_sensitivity.tiff/.svg` |

Fixed seeds: NPAG fits use seed 1234. Every confidence interval in the paper is a subject-cluster bootstrap with 2,000 resamples and seed 1234 (`Tables.R` `MS_BOOT_R`, `Valid_opt.R` `ERR_BOOT_R`). The simulation (step 8) uses seed 1234 + the subject's position in the target list (`SIM.R` `SIM_SEED`). Rerunning any step gives the same numbers.

## 1b. Unattended full rerun (candidate copy)

`bash mmopt_run.sh preflight` (minutes) then `bash mmopt_run.sh start` runs steps 1-10 in a separate copy of the repository (`$MEM_CAND_ROOT`, default `../MEM_mmopt_candidates/run_<time>/`), in the background, independent steps in parallel (`MEM_MAX_JOBS`, default 2), and compares the paper items with this repository's (`_run/compare/`). It never writes to this repository. `watch`, `status`, `stop`, `resume`, `plan`, `selftest`: see the header of `mmopt_run.sh`.

## 2. Read-only checks

```bash
bash mem.sh valid check && bash mem.sh valid occasions && bash mem.sh valid occcheck
bash mem.sh mmopt scenarios
bash mem.sh sim check --run=15
bash mem.sh mmopt scan --run=1500 --test    # times 4 calls, writes nothing
bash mem.sh manuscript audit                # provenance: missing sources, stale or edited paper items
```

## 3. Individual tables and figures

`bash mem.sh tables cohort | occasion | forecast | inside | sens | noise | manuscript` and `bash mem.sh figures mmopt-scan | optima | stingray` build single items into `Pmetrics/generated/tables/` and `Pmetrics/generated/figures/`. `figures optima` builds Figures 1 and 2 and also writes `tables/Table_R6_error_bands.csv` (share of concentrations within +/-20% and +/-30% by timing group, quoted in Results) and `tables/Table_R6_residual_tests.csv` (Figure 2 tests). Older outputs (`tables mmopt | validation | timing | stingray`, `figures mmopt | sensitivity | validation`) are not used in the paper.

## Rules

- Runs 15, 21, 23 and 25 are not overwritten by validation code. A fit on an existing run needs `--overwrite`.
- Unzip patches from the repository root (`pwd` ends in `MEM_mmopt_public`); unzipping from a subfolder creates a nested copy such as `Pmetrics/Pmetrics/`. To inspect a patch first:

```bash
unzip -o ~/Downloads/<patch>.zip -d /tmp/patch && diff -r Pmetrics/Rscript /tmp/patch/Pmetrics/Rscript
```

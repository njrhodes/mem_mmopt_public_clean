#!/usr/bin/env bash
# =============================================================================
# MEM_mmopt_public dispatcher. Run from the repository root in Git Bash:
#   bash mem.sh <area> <command> [options]
# Uses $RSCRIPT if set, else Rscript on PATH (must be R 4.6.1 / Pmetrics 3.2.6).
# Every area maps to exactly one owner script; commands are passed through.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
R="${RSCRIPT:-Rscript}"

usage() {
cat <<'TXT'
bash mem.sh <area> <command> [options]

DATA (private)
  prep-local  doctor | prepare --overwrite | check        Prepare_Local_Data.R (Run 21/23/25 data)
  prep-valid  doctor | prepare --overwrite | check        Prepare_Valid_Data.R (validation data)

MODELS                                                    Analysis.R / Cens_Analysis.R
  analysis    doctor | check | fit --overwrite             Run 21 (reference)
              check25 | fit25 [--overwrite]                Run 25 (3cmt; Run 21 support x Sobol K13/K31)
              export15 | repro15 [--overwrite]             legacy Run 15 support -> 3.2.6 (Run 1500 check)
  cens        check | fit --overwrite                      Run 23 (censoring sensitivity)
              check27 | fit27 [--overwrite]                Run 27 (Run 15 model, PEN replaces V2; Run 23 data)
  cens-compare compare                                     Run 21 vs 23 population comparison

VALIDATION (cycles = 0, gamma fixed from prior run)        Valid.R / Cens_Valid.R
  valid       check | test                                 per-sample eligibility; HD rule unit test
              occasions | occcheck                         occasion report; occasion data + masking check
              fitocc --pair=22|24|26|15 [--overwrite]      occasion fits x01-x03 (e.g. 2201-2203; 15 = legacy support)
              fitplasma --pair=22|24|26|15 [--overwrite]   plasma-conditioned forecast fits x21, x22, x31 (Table 3)
              plasmacheck                                  what each plasma-conditioned fit sees (read-only)
              fitcond --pair=22|24|26|15 [--overwrite]     superseded: conditioning on either matrix, x11, x12
              fit [--overwrite] | fit26 [--overwrite]      Runs 22 / 26, all samples per subject
              figures                                      Run 22 fit diagnostics
  cens-valid  check | fit [--overwrite] | compare          Run 24 (prior 23) + 22 vs 24

OPTIMAL SAMPLING (NPAG prior-weighted PM_opt)              MMopt.R / Valid_opt.R
  mmopt       scenarios | test --run=N | global --run=1500|21|23|25 [--overwrite]
              (window 8-24 h after the start of the loading dose)
              scan --run=1500 [--test] [--overwrite]      CrCl scan, 1 mL/min within each band (1776 calls)
              scan-summary --run=1500                     rebuild scan summaries from the scan file (no PM_opt)
  valid-opt   check | opt --overwrite | timing | all --overwrite
              errors                       [--pair=1500-15|21-22|23-24|25-26]
              compare15                    Run 15 vs Run 21 on identical samples (needs 15xx and 22xx fits)
              (all = 3-sample MMopt per real dosing cycle, occasions 1-3, + timing;
               errors = error comparisons from the occasion and conditioning fits)

SIMULATION (population predictive check; native PM_sim)    SIM.R
  sim         check --run=N | run --run=21|23|25|15 [--overwrite]
              (stingray by occasion; needs the occasion fits x01-x03; 15 simulates from Run 1500)

LONG-RANGE FORECAST (Figure S2; read-only)               LongForecast.R
  long-forecast run [--overwrite]                          Run 1531 forecasts of occasion 2-7 plasma

OUTPUTS                                                    Tables.R / Figures.R
  tables      all | models | mmopt | validation | timing | stingray
              cohort | occasion | forecast | inside | sens | noise | manuscript   (paper tables; read-only)
  figures     all | mmopt | mmopt-scan | optima | sensitivity | validation | stingray
              (stingray = Run 15 main 1x4 + Runs 21/23/25 supplement 3x4;
               timing = copies valid-opt error files + Run 15 vs 21 summary)

CONDITIONING-CHOICE SENSITIVITY (Table S3)               RandomForecast.R
  random-forecast check | fit [--overwrite] | summarize
              (each occasion-1 plasma as the only conditioning sample; Runs 16001+)

MANUSCRIPT                                                Manuscript.R
  manuscript  build | audit | listrebuild all paper tables/figures, copy to generated/manuscript/ + MANIFEST.csv
TXT
}

[[ $# -ge 1 ]] || { usage; exit 0; }
area="$1"; shift
case "$area" in
  prep-local)   script=Pmetrics/private/Prepare_Local_Data.R ;;
  prep-valid)   script=Pmetrics/private/Prepare_Valid_Data.R ;;
  analysis)     script=Pmetrics/Rscript/Analysis.R ;;
  cens)         script=Pmetrics/Rscript/Cens_Analysis.R ;;
  cens-compare) script=Pmetrics/Rscript/Cens_Compare.R ;;
  valid)        script=Pmetrics/Rscript/Valid.R ;;
  cens-valid)   script=Pmetrics/Rscript/Cens_Valid.R ;;
  mmopt)        script=Pmetrics/Rscript/MMopt.R ;;
  valid-opt)    script=Pmetrics/Rscript/Valid_opt.R ;;
  sim)          script=Pmetrics/Rscript/SIM.R ;;
  long-forecast) script=Pmetrics/Rscript/LongForecast.R ;;
  tables)       script=Pmetrics/Rscript/Tables.R ;;
  figures)      script=Pmetrics/Rscript/Figures.R ;;
  random-forecast) script=Pmetrics/Rscript/RandomForecast.R ;;
  manuscript)   script=Pmetrics/Rscript/Manuscript.R ;;
  help|-h|--help) usage; exit 0 ;;
  *) echo "Unknown area: $area"; usage; exit 1 ;;
esac
[[ -f "$script" ]] || { echo "Missing $script"; exit 1; }
exec "$R" --vanilla "$script" "$@"

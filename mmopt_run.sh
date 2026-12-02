#!/usr/bin/env bash
# =============================================================================
# MEM_mmopt_public :: unattended full rerun of the MMopt independent-validation
# analysis in a SEPARATE candidate copy (the frozen repository is never written).
# Run from the repository root in Git Bash, with RSCRIPT exported (as for mem.sh).
#
#   bash mmopt_run.sh preflight        data preparation + read-only checks only (minutes, foreground)
#   bash mmopt_run.sh start            full rerun in the background (detached; survives closing the window)
#   bash mmopt_run.sh watch [DIR]      progress, elapsed time, recent log lines, failures (Ctrl+C stops watching only)
#   bash mmopt_run.sh status [DIR]     one-shot status
#   bash mmopt_run.sh stop [DIR]       stop the run and every running stage
#   bash mmopt_run.sh resume [DIR]     rerun only failed / blocked / stopped / not-started stages in the same candidate
#   bash mmopt_run.sh plan             print the stage graph (dependencies, locks, commands)
#   bash mmopt_run.sh selftest         harmless test of the runner itself (sleep/false stages; no R)
#
# Options for start/preflight:  --reuse-pop-runs  copy frozen Runs 21/23/25 instead of refitting them
# Environment:
#   RSCRIPT          R 4.6.1 Rscript (required, as for mem.sh)
#   MEM_CAND_ROOT    where candidate copies go (default: <repo parent>/MEM_mmopt_candidates)
#   MEM_MAX_JOBS     concurrent stages (default 2)
#   MEM_FAIL_FAST    1 = start nothing new after the first failure (default 0: independent stages continue)
#
# Every stage runs the repository's own commands (bash mem.sh ...; docs/CLI_PLAYBOOK.md
# steps 1-10) inside the candidate copy. Stages that write or read the shared
# validation-analysis files (Valid.R write_outputs, plasma design files) hold the
# lock "vdata" and never overlap. Logs, PIDs and exit codes: <candidate>/_run/.
# A stage's dependents are blocked when it fails; the run ends with exit 1.
# Editing this file during a run is safe: the run executes its own copy (_run/runner.sh).
# =============================================================================
set -uo pipefail

SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
MAX_JOBS="${MEM_MAX_JOBS:-2}"
FAIL_FAST="${MEM_FAIL_FAST:-0}"
SUP_POLL="${MEM_SUP_POLL:-3}"
WATCH_POLL="${MEM_WATCH_POLL:-15}"

now() { printf '%(%Y-%m-%d %H:%M:%S)T' -1; }
die() { echo "STOP: $*" >&2; exit 1; }
hms() { local s=${1:-0}; printf '%02d:%02d:%02d' $((s / 3600)) $((s % 3600 / 60)) $((s % 60)); }
alive() { [[ -n "${1:-}" ]] && kill -0 "$1" 2>/dev/null; }
# Small state files. Fork-free (Git Bash forks are slow): put/rd use builtins only.
put() { printf '%s\n' "$2" > "$1"; }
put_atomic() { printf '%s\n' "$2" > "$1.tmp" && mv -f "$1.tmp" "$1"; }
rd() { local __v; if [[ -f "$2" ]] && read -r __v < "$2"; then printf -v "$1" '%s' "$__v"; else printf -v "$1" '%s' "${3:-}"; fi; }   # rd VAR FILE [DEFAULT]
get() { local __g; rd __g "$1" "${2:-}"; printf '%s\n' "$__g"; }
stamp() { local p="$1" l ts; while IFS= read -r l || [[ -n "$l" ]]; do printf -v ts '%(%Y-%m-%d %H:%M:%S)T' -1; printf '[%s]%s %s\n' "$ts" "$p" "$l"; done; }

# ---------------------------------------------------------------------------
# Stage graph. S NAME DEPS(comma) LOCK CMD [CMD ...]; commands run in order in
# the candidate root; the stage stops at the first nonzero exit code.
# ---------------------------------------------------------------------------
PLAN_NAMES=(); declare -A PLAN_DEPS=() PLAN_LOCK=() PLAN_CMDS=()
S() { local n="$1" d="$2" l="$3"; shift 3
  [[ -z "${PLAN_DEPS[$n]+x}" ]] || die "plan: duplicate stage $n"
  PLAN_NAMES+=("$n"); PLAN_DEPS[$n]="$d"; PLAN_LOCK[$n]="$l"; PLAN_CMDS[$n]="$(printf '%s\n' "$@")"; }

define_plan() {
  local M="bash mem.sh" R='"$RSCRIPT" --vanilla'
  case "$1" in
  full|pre)
    # -- checks and data (playbook steps 1-2; section 2 read-only checks)
    S rparse        ""                     ""      "$R _run/tools/preflight.R"
    S prep_local    rparse                 ""      "$M prep-local prepare --overwrite" "$M prep-local check"
    S prep_valid    rparse                 ""      "$M prep-valid prepare --overwrite" "$M prep-valid check"
    S valid_diff    prep_valid             ""      "$R _run/tools/valid_diff.R \"\$MEM_FROZEN/Pmetrics/src/MEM_VALID.csv\" Pmetrics/src/MEM_VALID.csv"
    S valid_checks  prep_valid             vdata   "$M valid check" "$M valid test" "$M valid occasions" "$M valid occcheck" "$M valid plasmacheck"
    [[ "$1" == pre ]] && return
    # -- primary model, Run 1500 (step 3), and the sensitivity population fits (step 9; longest chain first)
    S run1500       rparse                 ""      "$M analysis export15" "$M analysis repro15 --overwrite"
    S fit_21        prep_local             ""      "$M analysis fit --overwrite"
    S fit_23        fit_21                 ""      "$M cens fit --overwrite"
    S fit_25        fit_21                 ""      "$M analysis fit25 --overwrite"
    # -- global MMopt scan (step 4)
    S mmopt_scan    run1500                ""      "$M mmopt scenarios" "$M mmopt scan --run=1500"
    # -- Run 15 validation fits, per-cycle MMopt, errors, simulation (steps 5-8)
    S fitocc_15     valid_checks,run1500   vdata   "$M valid fitocc --pair=15 --overwrite"
    S fitplasma_15  valid_checks,run1500   vdata   "$M valid plasmacheck" "$M valid fitplasma --pair=15 --overwrite"
    S vopt_1500_15  valid_checks,run1500   ""      "$M valid-opt all --overwrite --pair=1500-15"
    S errors_1500_15 vopt_1500_15,fitocc_15,fitplasma_15 vdata "$M valid-opt errors --pair=1500-15"
    S sim_15        run1500,fitocc_15      ""      "$M sim run --run=15 --overwrite"
    # -- sensitivity validation (step 9) and simulations (9b)
    local p v
    for p in 21:22 23:24 25:26; do v=${p#*:}; p=${p%:*}
      S "valid_$v"      "fit_$p,valid_checks" vdata "$M valid fitocc --pair=$v --overwrite" "$M valid fitplasma --pair=$v --overwrite"
      S "vopt_${p}_$v"  "fit_$p,valid_checks" ""    "$M valid-opt all --overwrite --pair=$p-$v"
      S "errors_${p}_$v" "vopt_${p}_$v,valid_$v" vdata "$M valid-opt errors --pair=$p-$v"
      S "sim_$p"        "fit_$p,valid_$v"     ""    "$M sim run --run=$p --overwrite"
    done
    # -- Table 3 CSV (needed by long-forecast F1 and random-forecast summarize in a fresh folder), 9c, 9d
    S tables_forecast errors_1500_15       ""      "$M tables forecast"
    S long_forecast tables_forecast,fitocc_15,fitplasma_15 vdata "$M long-forecast run --overwrite"
    S rf_fit        valid_checks,run1500   ""      "$M random-forecast check" "$M random-forecast fit"
    S rf_summarize  rf_fit,fitocc_15,tables_forecast "" "$M random-forecast summarize"
    # -- manuscript (step 10) and the comparison with the frozen results (read-only)
    S manuscript    mmopt_scan,errors_1500_15,sim_15,errors_21_22,errors_23_24,errors_25_26,sim_21,sim_23,sim_25,long_forecast,rf_summarize vdata \
                    "$M manuscript build" "$M manuscript audit"
    S compare       manuscript             ""      "$R _run/tools/compare.R \"\$MEM_FROZEN\" . _run/compare" "bash _run/runner.sh _frozen_check _run"
    ;;
  selftest)
    S a  ""    ""  "sleep 2; echo a-out" ;  S b ""   ""  "sleep 2; echo b-err >&2"
    S c  a,b   ""  "echo c-ran"           ;  S d a    ""  "echo d-before" "exit 7" "echo never"
    S e  d     ""  "echo e-should-not-run";  S f ""   L   "sleep 2" ;  S g "" L "sleep 2"
    S h  c,f,g ""  "echo h-ran" ;;
  selftest_long) S x "" "" "sleep 300" ; S y "" "" "sleep 300" ; S z x "" "echo z" ;;
  selftest_cycle) S p q "" "true" ; S q p "" "true" ;;
  *) die "unknown plan $1" ;;
  esac
}

check_plan() {   # unknown dependencies, cycles (Kahn); prints the topological order
  local n d left=() done_n=() progressed
  declare -A ok=()
  for n in "${PLAN_NAMES[@]}"; do for d in ${PLAN_DEPS[$n]//,/ }; do
    [[ -n "${PLAN_DEPS[$d]+x}" ]] || { echo "plan: $n depends on unknown stage $d"; return 1; }; done; done
  left=("${PLAN_NAMES[@]}")
  while ((${#left[@]})); do
    progressed=0; local rest=()
    for n in "${left[@]}"; do
      local ready=1; for d in ${PLAN_DEPS[$n]//,/ }; do [[ -n "${ok[$d]+x}" ]] || ready=0; done
      if ((ready)); then ok[$n]=1; done_n+=("$n"); progressed=1; else rest+=("$n"); fi
    done
    ((progressed)) || { echo "plan: dependency cycle among: ${rest[*]}"; return 1; }
    left=("${rest[@]+"${rest[@]}"}")
  done
  echo "plan OK: ${#done_n[@]} stages, acyclic"
}

print_plan() {
  local n
  for n in "${PLAN_NAMES[@]}"; do
    printf '%-16s deps: %-40s %s\n' "$n" "${PLAN_DEPS[$n]:--}" "${PLAN_LOCK[$n]:+lock: ${PLAN_LOCK[$n]}}"
    printf '%s\n' "${PLAN_CMDS[$n]}" | sed 's/^/                   $ /'
  done
}

write_plan() {   # freeze the graph into the run folder
  local run="$1" n; mkdir -p "$run/plan" "$run/state"
  : > "$run/plan.tsv"
  for n in "${PLAN_NAMES[@]}"; do
    printf '%s|%s|%s\n' "$n" "${PLAN_DEPS[$n]}" "${PLAN_LOCK[$n]}" >> "$run/plan.tsv"
    printf '%s\n' "${PLAN_CMDS[$n]}" > "$run/plan/$n.cmds"
    put "$run/state/$n.state" pending
  done
}

load_plan() {    # from a run folder
  local run="$1" n d l
  PLAN_NAMES=(); PLAN_DEPS=(); PLAN_LOCK=()
  while IFS='|' read -r n d l; do PLAN_NAMES+=("$n"); PLAN_DEPS[$n]="$d"; PLAN_LOCK[$n]="$l"; done < "$run/plan.tsv"
}

# ---------------------------------------------------------------------------
# Process control
# ---------------------------------------------------------------------------
child_pids() {
  if command -v pgrep >/dev/null 2>&1; then pgrep -P "$1" 2>/dev/null
  else ps -ef 2>/dev/null | awk -v p="$1" 'NR > 1 && $3 == p { print $2 }'; fi
}
tree_pids() { local c; echo "$1"; for c in $(child_pids "$1"); do tree_pids "$c"; done; }
kill_tree() {    # whole process tree; native Windows children (Rscript.exe) via taskkill
  local p all; all=$(tree_pids "$1")
  for p in $all; do
    if [[ -r /proc/$p/winpid ]] && command -v taskkill >/dev/null 2>&1; then
      taskkill //F //T //PID "$(cat /proc/$p/winpid)" >/dev/null 2>&1 || true; fi
    kill -TERM "$p" 2>/dev/null || true
  done
  sleep 1
  for p in $all; do kill -KILL "$p" 2>/dev/null || true; done
}

# ---------------------------------------------------------------------------
# One stage (child of the supervisor). Writes <stage>.log (stdout and stderr,
# timestamped; stderr lines marked "!"), <stage>.stderr.log, per-command exit
# codes (<stage>.cmds) and finally <stage>.rc.
# ---------------------------------------------------------------------------
_stage() {
  local run="$1" n="$2" cand log err st i=0 rc=0 t0 cmd
  cand="$(cd "$run/.." && pwd)"; log="$run/logs/$n.log"; err="$run/logs/$n.stderr.log"; st="$run/state"
  [[ -f "$run/env" ]] && . "$run/env"
  cd "$cand" || { put "$st/$n.rc" 1; exit 1; }
  echo "[$(now)] == stage $n started (pid $$) in $cand" >> "$log"
  : > "$st/$n.cmds"
  while IFS= read -r cmd; do
    [[ -n "$cmd" ]] || continue
    i=$((i + 1)); t0=$(date +%s)
    echo "[$(now)] == [$i] \$ $cmd" >> "$log"
    { bash -c "$cmd" 2> >(stamp ' !' | tee -a "$err" >> "$log"); echo $? > "$st/$n.rc$i"; } | stamp '' >> "$log"
    rc=$(get "$st/$n.rc$i" 1); rm -f "$st/$n.rc$i"
    echo "[$(now)] == [$i] exit $rc after $(hms $(( $(date +%s) - t0 )))" >> "$log"
    printf '%s\t%s\t%s\t%s\n' "$i" "$rc" "$(( $(date +%s) - t0 ))" "$cmd" >> "$st/$n.cmds"
    [[ "$rc" == 0 ]] || break
  done < "$run/plan/$n.cmds"
  echo "[$(now)] == stage $n ended: exit $rc" >> "$log"
  put_atomic "$st/$n.rc" "$rc"
  exit "$rc"
}

# ---------------------------------------------------------------------------
# Supervisor: launches ready stages (dependencies ok, lock free, < MAX_JOBS),
# reaps them, blocks dependents of failures, records the overall result.
# ---------------------------------------------------------------------------
slog() { echo "[$(now)] $*" >> "$RUN/supervisor.log"; }
declare -A ST=()
setst() { ST[$1]="$2"; put "$RUN/state/$1.state" "$2"; }
_supervise() {
  RUN="$1"; local st="$RUN/state" n d l rc pid nrun launched ready changed stopping=0 failures=0
  [[ -f "$RUN/env" ]] && . "$RUN/env"
  put "$RUN/supervisor.pid" "$$"; put "$RUN/run_state" running; put "$RUN/started" "$EPOCHSECONDS"
  load_plan "$RUN"
  for n in "${PLAN_NAMES[@]}"; do rd ST[$n] "$st/$n.state" pending; done   # states kept in memory
  trap 'stopping=1' TERM INT
  trap '' HUP
  slog "supervisor started (pid $$; max jobs $MAX_JOBS; fail fast $FAIL_FAST; ${#PLAN_NAMES[@]} stages)"
  while :; do
    [[ -f "$RUN/STOP" ]] && stopping=1
    if ((stopping)); then
      for n in "${PLAN_NAMES[@]}"; do
        case "${ST[$n]}" in
          running) rd pid "$st/$n.pid"; kill_tree "$pid"; setst "$n" stopped; put "$st/$n.end" "$EPOCHSECONDS"; slog "stage $n STOPPED" ;;
          pending) setst "$n" not_started ;;
        esac
      done
      put "$RUN/run_state" stopped; put "$RUN/ended" "$EPOCHSECONDS"; put "$RUN/exit_code" 130
      slog "run STOPPED by request"; rm -rf "$MEM_LOCK"; exit 130
    fi
    # reap
    nrun=0
    for n in "${PLAN_NAMES[@]}"; do
      [[ "${ST[$n]}" == running ]] || continue
      if [[ -f "$st/$n.rc" ]]; then
        rd rc "$st/$n.rc"; put "$st/$n.end" "$EPOCHSECONDS"
        if [[ "$rc" == 0 ]]; then setst "$n" ok; slog "stage $n ok"
        else setst "$n" failed; failures=$((failures + 1)); slog "stage $n FAILED (exit $rc; log _run/logs/$n.log)"; fi
      else
        rd pid "$st/$n.pid"
        if alive "$pid"; then nrun=$((nrun + 1))
        else put "$st/$n.rc" killed; setst "$n" failed; put "$st/$n.end" "$EPOCHSECONDS"; failures=$((failures + 1))
             slog "stage $n FAILED (process ended without an exit code: killed?)"; fi
      fi
    done
    # block dependents of failed/blocked stages (to a fixed point)
    changed=1
    while ((changed)); do changed=0
      for n in "${PLAN_NAMES[@]}"; do
        [[ "${ST[$n]}" == pending ]] || continue
        for d in ${PLAN_DEPS[$n]//,/ }; do
          case "${ST[$d]}" in failed|blocked) setst "$n" blocked; slog "stage $n BLOCKED (needs $d)"; changed=1; break ;; esac
        done
      done
    done
    # launch
    launched=0
    if ! { [[ "$FAIL_FAST" == 1 ]] && ((failures)); }; then
      for n in "${PLAN_NAMES[@]}"; do
        ((nrun < MAX_JOBS)) || break
        [[ "${ST[$n]}" == pending ]] || continue
        ready=1
        for d in ${PLAN_DEPS[$n]//,/ }; do [[ "${ST[$d]}" == ok ]] || { ready=0; break; }; done
        ((ready)) || continue
        l="${PLAN_LOCK[$n]}"
        if [[ -n "$l" ]]; then
          for d in "${PLAN_NAMES[@]}"; do [[ "${ST[$d]}" == running && "${PLAN_LOCK[$d]}" == "$l" ]] && { ready=0; break; }; done
          ((ready)) || continue
        fi
        rm -f "$st/$n.rc"; setst "$n" running; put "$st/$n.start" "$EPOCHSECONDS"
        bash "$RUN/runner.sh" _stage "$RUN" "$n" > /dev/null 2>&1 < /dev/null &
        put "$st/$n.pid" "$!"; nrun=$((nrun + 1)); launched=1
        slog "stage $n started (pid $!)"
      done
    fi
    ((nrun == 0 && launched == 0)) && break   # nothing running and nothing launchable: done (or blocked)
    sleep "$SUP_POLL"
  done
  local bad=0
  for n in "${PLAN_NAMES[@]}"; do [[ "${ST[$n]}" == pending ]] && setst "$n" not_started; [[ "${ST[$n]}" == ok ]] || bad=1; done
  put "$RUN/ended" "$EPOCHSECONDS"
  if ((bad)); then put "$RUN/run_state" failed; put "$RUN/exit_code" 1; slog "run FINISHED WITH FAILURES"
  else put "$RUN/run_state" ok; put "$RUN/exit_code" 0; slog "run finished: all stages ok"; fi
  rm -rf "$MEM_LOCK"
  exit $((bad))
}

# ---------------------------------------------------------------------------
# Status / watch
# ---------------------------------------------------------------------------
resolve_run() {
  local root="${MEM_CAND_ROOT:-}" d="${1:-}"
  [[ -n "$root" ]] || root="$(dirname "$(git -C "$(dirname "$SELF")" rev-parse --show-toplevel 2>/dev/null || dirname "$SELF")")/MEM_mmopt_candidates"
  if [[ -z "$d" ]]; then [[ -f "$root/current" ]] || die "no run recorded in $root/current; pass the candidate folder"; d="$(cat "$root/current")"; fi
  [[ -d "$d/_run" ]] && d="$d/_run"
  [[ -f "$d/plan.tsv" ]] || die "not a run folder: $d"
  (cd "$d" && pwd)
}

render() {
  local run="$1" tail_n="${2:-4}" st n s t0 t1 el rc now_s sp state
  local es ss
  st="$run/state"; now_s=$EPOCHSECONDS; load_plan "$run"
  rd sp "$run/supervisor.pid"; rd state "$run/run_state" "?"
  rd t0 "$run/started" "$now_s"; rd t1 "$run/ended" "$now_s"
  if [[ "$state" == running ]] && ! alive "$sp"; then state="STOPPED UNEXPECTEDLY (supervisor not running: killed, window/OS closed it, or machine slept)"; fi
  echo "candidate: $(cd "$run/.." && pwd)"
  echo "run:       $state   elapsed $(hms $((t1 - t0)))   supervisor pid ${sp:-?}   $(now)"
  local c_ok=0 c_run=0 c_fail=0 c_blk=0 c_pend=0
  printf '  %-16s %-12s %-9s %s\n' STAGE STATE TIME EXIT
  for n in "${PLAN_NAMES[@]}"; do
    rd s "$st/$n.state" pending; rd rc "$st/$n.rc" ""
    case "$s" in ok) c_ok=$((c_ok+1));; running) c_run=$((c_run+1));; failed|stopped) c_fail=$((c_fail+1));; blocked|not_started) c_blk=$((c_blk+1));; *) c_pend=$((c_pend+1));; esac
    el=""; if [[ -f "$st/$n.start" ]]; then rd ss "$st/$n.start"; rd es "$st/$n.end" "$now_s"; el=$(hms $((es - ss))); fi
    [[ "$s" == running ]] && rc=""
    printf '  %-16s %-12s %-9s %s\n' "$n" "$s" "$el" "$rc"
  done
  echo "  -- $c_ok ok, $c_run running, $c_pend pending, $c_fail failed/stopped, $c_blk blocked/not started"
  for n in "${PLAN_NAMES[@]}"; do
    rd s "$st/$n.state"
    if [[ "$s" == running && -f "$run/logs/$n.log" ]]; then
      echo "  [$n] last $tail_n lines:"; tail -n "$tail_n" "$run/logs/$n.log" | cut -c1-200 | sed 's/^/      /'
    elif [[ "$s" == failed ]]; then
      echo "  [$n] FAILED: per-command exit codes:"; sed 's/^/      /' "$st/$n.cmds" 2>/dev/null | cut -c1-200
      tail -n 12 "$run/logs/$n.log" 2>/dev/null | cut -c1-200 | sed 's/^/      /'
    fi
  done
  echo "logs: $run/logs/   supervisor: $run/supervisor.log"
}

# ---------------------------------------------------------------------------
# Candidate setup
# ---------------------------------------------------------------------------
frozen_snapshot() {   # checksums of what the run must never touch in the frozen repository
  local repo="$1" out="$2"
  {
    (cd "$repo" && git ls-files -z | xargs -0 md5sum 2>/dev/null)
    find "$repo/Pmetrics/generated/manuscript" "$repo/Pmetrics/src" -maxdepth 1 -type f -print0 2>/dev/null | xargs -0 md5sum 2>/dev/null
    for d in "$repo"/Pmetrics/Runs/*/; do [[ -f "$d/outputs/cycles.csv" ]] && echo "$(md5sum < "$d/outputs/cycles.csv" | cut -c1-32)  ${d%/}/outputs/cycles.csv"; done
  } | sed "s|$repo/||" | sort -k2 > "$out"
}

_frozen_check() {
  local run="$1"; [[ -f "$run/env" ]] && . "$run/env"
  frozen_snapshot "$MEM_FROZEN" "$run/frozen_after.md5"
  if cmp -s "$run/frozen_before.md5" "$run/frozen_after.md5"; then echo "PASS  frozen repository unchanged during the run ($(wc -l < "$run/frozen_after.md5") files checked)"
  else echo "WARN  frozen repository files changed during the run (this runner never writes there; check for manual work):"
       diff "$run/frozen_before.md5" "$run/frozen_after.md5" | grep '^[<>]' | head -40 || true; fi
  return 0
}

take_lock() {
  mkdir -p "$CAND_ROOT"
  if ! mkdir "$MEM_LOCK" 2>/dev/null; then
    local p c; p=$(get "$MEM_LOCK/pid"); c=$(get "$MEM_LOCK/candidate")
    if alive "$p" || { [[ -z "$p" ]] && [[ $(( $(date +%s) - $(stat -c %Y "$MEM_LOCK" 2>/dev/null || echo 0) )) -lt 60 ]]; }; then
      die "another run is active (pid ${p:-starting}; $c). Watch it: bash mmopt_run.sh watch"
    fi
    echo "NOTE  removing stale lock (pid $p no longer running; $c)"; rm -rf "$MEM_LOCK"; mkdir "$MEM_LOCK" || die "cannot take lock $MEM_LOCK"
  fi
  put "$MEM_LOCK/pid" "$$"      # this shell until the supervisor takes over
}

setup_candidate() {   # $1 = mode (full|pre), $2 = reuse (0|1)
  local mode="$1" reuse="$2" repo cand d f
  repo="$(git -C "$(dirname "$SELF")" rev-parse --show-toplevel 2>/dev/null)" || die "run from inside the repository"
  [[ -f "$repo/mem.sh" && -f "$repo/docs/CLI_PLAYBOOK.md" ]] || die "$repo is not the MEM_mmopt_public repository"
  [[ -n "${RSCRIPT:-}" ]] || die "export RSCRIPT first (see docs/CLI_PLAYBOOK.md, Setup)"
  command -v "$RSCRIPT" >/dev/null 2>&1 || [[ -f "$RSCRIPT" ]] || die "RSCRIPT not found: $RSCRIPT"
  for d in Pmetrics/private/raw Pmetrics/private/adjudication Pmetrics/Runs/15 Pmetrics/src/MEM_VALID.csv; do
    [[ -e "$repo/$d" ]] || die "missing private input in the repository: $d"; done
  [[ -f "$repo/Pmetrics/private/adjudication/valid_analytical_adjudication.csv" ]] || die "missing Pmetrics/private/adjudication/valid_analytical_adjudication.csv (ships in the patch zip)"
  if ((reuse)); then for d in 21 23 25; do [[ -f "$repo/Pmetrics/Runs/$d/outputs/cycles.csv" ]] || die "--reuse-pop-runs: frozen Run $d missing"; done; fi
  CAND_ROOT="${MEM_CAND_ROOT:-$(dirname "$repo")/MEM_mmopt_candidates}"
  case "$CAND_ROOT" in "$repo"|"$repo"/*) die "MEM_CAND_ROOT must be outside the repository" ;; esac
  case "$CAND_ROOT" in *Dropbox*|*OneDrive*) echo "WARN  $CAND_ROOT is in a synced folder; fits write many files (Windows locks). Consider: export MEM_CAND_ROOT=/c/MEM_mmopt_candidates" ;; esac
  MEM_LOCK="$CAND_ROOT/.run.lock"; take_lock
  cand="$CAND_ROOT/$([[ $mode == pre ]] && echo preflight || echo run)_$(date +%Y%m%d_%H%M%S)"
  [[ ! -e "$cand" ]] || die "$cand exists"
  echo "== candidate copy: $cand"
  mkdir -p "$cand" || die "cannot create $cand"
  # repository code as it is now (tracked + untracked, not ignored; includes uncommitted edits)
  (cd "$repo" && git ls-files -co --exclude-standard -z | tar --null -T - -cf -) | (cd "$cand" && tar -xf -) || die "copy failed"
  # private inputs (git-ignored) and the published Run 15
  for d in Pmetrics/private/raw Pmetrics/private/adjudication Pmetrics/Runs/15; do mkdir -p "$cand/$(dirname "$d")"; cp -R "$repo/$d" "$cand/$d" || die "copy failed: $d"; done
  if ((reuse)); then for d in 21 23 25; do cp -R "$repo/Pmetrics/Runs/$d" "$cand/Pmetrics/Runs/$d" || die "copy failed: Run $d"; done; fi
  RUN="$cand/_run"; mkdir -p "$RUN"/{logs,state,tools,provenance}
  cp "$SELF" "$RUN/runner.sh"
  write_tools "$RUN/tools"
  # provenance
  { echo "created: $(now)"; echo "frozen repository: $repo"; echo "HEAD: $(git -C "$repo" rev-parse HEAD) ($(git -C "$repo" branch --show-current))"
    echo "mode: $mode; reuse population runs: $reuse; max jobs: $MAX_JOBS; fail fast: $FAIL_FAST"
    echo "RSCRIPT: $RSCRIPT"; "$RSCRIPT" --version 2>&1 | head -1; } > "$RUN/provenance/README.txt"
  git -C "$repo" status --porcelain > "$RUN/provenance/git_status.txt"
  git -C "$repo" diff > "$RUN/provenance/git_diff.patch"
  (cd "$cand" && find . -path ./_run -prune -o -type f \( -name '*.R' -o -name '*.sh' -o -name '*.md' \) -print0 | xargs -0 md5sum | sort -k2) > "$RUN/provenance/code.md5"
  frozen_snapshot "$repo" "$RUN/frozen_before.md5"
  local frozen; frozen="$(cygpath -m "$repo" 2>/dev/null || echo "$repo")"   # Windows R needs C:/ paths
  { printf 'export RSCRIPT=%q\n' "$RSCRIPT"; printf 'export MEM_FROZEN=%q\n' "$frozen"; printf 'export MEM_LOCK=%q\n' "$MEM_LOCK"
    printf 'MAX_JOBS=%q\nFAIL_FAST=%q\n' "$MAX_JOBS" "$FAIL_FAST"
    for v in R_LIBS_USER RSTUDIO_PANDOC; do [[ -n "${!v:-}" ]] && printf 'export %s=%q\n' "$v" "${!v}"; done; } > "$RUN/env"
  define_plan "$mode"; check_plan > /dev/null || die "invalid plan"; write_plan "$RUN"
  if ((reuse)); then for d in 21 23 25; do put "$RUN/state/fit_$d.state" ok; put "$RUN/state/fit_$d.rc" "reused"; done; fi
  put "$MEM_LOCK/candidate" "$cand"; put "$CAND_ROOT/current" "$cand"
}

launch_supervisor() {   # detached; the supervisor writes its own pid
  local run="$1" i
  if command -v setsid >/dev/null 2>&1; then
    nohup setsid bash "$run/runner.sh" _supervise "$run" >> "$run/supervisor.log" 2>&1 < /dev/null &
  else
    nohup bash "$run/runner.sh" _supervise "$run" >> "$run/supervisor.log" 2>&1 < /dev/null &
  fi
  disown 2>/dev/null || true
  for i in $(seq 1 50); do [[ -f "$run/supervisor.pid" ]] && alive "$(cat "$run/supervisor.pid")" && break; sleep 0.2; done
  alive "$(get "$run/supervisor.pid")" || die "supervisor did not start; see $run/supervisor.log"
  put "$MEM_LOCK/pid" "$(cat "$run/supervisor.pid")"
}

# ---------------------------------------------------------------------------
# R helper tools written into the run folder (base R; no patient identifiers)
# ---------------------------------------------------------------------------
write_tools() {
  local t="$1"
  cat > "$t/preflight.R" <<'RS'
# Parse every R script; check R / Pmetrics versions and the packages the workflow loads.
f <- c(list.files("Pmetrics/Rscript", "\\.R$", full.names = TRUE), list.files("Pmetrics/private", "\\.R$", full.names = TRUE),
       list.files("_run/tools", "\\.R$", full.names = TRUE))
bad <- 0L
for (x in f) {
  e <- tryCatch({ parse(x); "" }, error = function(err) conditionMessage(err))
  if (nzchar(e)) { cat("FAIL  parse ", x, ": ", e, "\n", sep = ""); bad <- bad + 1L } else cat("PASS  parses ", x, "\n", sep = "")
}
rv <- paste(R.version$major, R.version$minor, sep = ".")
cat(if (rv == "4.6.1") "PASS" else { bad <- bad + 1L; "FAIL" }, "  R ", rv, " (need 4.6.1)\n", sep = "")
cat("      library paths: ", paste(.libPaths(), collapse = " | "), "\n", sep = "")
need <- c("Pmetrics", "dplyr", "tidyr", "readr", "purrr", "tibble", "ggplot2", "scales", "randtoolbox")   # patchwork: only `valid fit/figures` (not run)
for (p in need) {
  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  ok <- !is.na(v) && (p != "Pmetrics" || v == "3.2.6")
  if (!ok) bad <- bad + 1L
  cat(if (ok) "PASS" else "FAIL", "  package ", p, " ", if (is.na(v)) "MISSING" else v, if (p == "Pmetrics") " (need 3.2.6)" else "", "\n", sep = "")
}
quit(save = "no", status = as.integer(bad > 0L))
RS
  cat > "$t/valid_diff.R" <<'RS'
# Prepared validation data (MEM_VALID.csv): candidate vs frozen. Expected for
# Prepare_Valid_Data.R 1.2.1: identical except at most two plasma (ID, time) keys
# whose concentration changed (one corrected value; one retained determination
# that may differ from the earlier duplicate choice). Observation counts, doses
# and covariates unchanged. Anything else fails.
args <- commandArgs(trailingOnly = TRUE)
rd <- function(p) { x <- utils::read.csv(p, skip = 1, na.strings = c(".", "", "NA"), check.names = FALSE, stringsAsFactors = FALSE)
  names(x) <- sub("^#", "", names(x)); x }
a <- rd(args[1]); b <- rd(args[2])
max_keys <- 2L
fails <- 0L; say <- function(ok, ...) { if (!ok) fails <<- fails + 1L; cat(if (ok) "PASS" else "FAIL", " ", ..., "\n", sep = "") }
say(identical(names(a), names(b)), " same columns")
say(setequal(unique(a$ID), unique(b$ID)), " same subjects (", length(unique(a$ID)), " vs ", length(unique(b$ID)), ")")
n <- function(x, k) sum(x$EVID == 0 & x$OUTEQ == k)
cat("      plasma ", n(a, 1), " -> ", n(b, 1), "; ELF ", n(a, 2), " -> ", n(b, 2), "\n", sep = "")
say(n(b, 1) == n(a, 1), " plasma observations unchanged")
say(n(b, 2) == n(a, 2), " ELF observations unchanged")
fmt <- function(v) ifelse(is.na(v), "NA", if (is.numeric(v)) as.character(signif(v, 12)) else as.character(v))   # element-wise
row <- function(x) do.call(paste, c(lapply(x, fmt), sep = "|"))
ev <- function(x) sort(row(x[x$EVID != 0, , drop = FALSE]))
say(identical(ev(a), ev(b)), " dose/event rows identical (", sum(a$EVID != 0), ")")
cov <- setdiff(names(a), c("ID", "EVID", "TIME", "DUR", "DOSE", "ADDL", "II", "INPUT", "OUT", "OUTEQ", "CENS", "C0", "C1", "C2", "C3"))
obs <- function(x) { o <- x[x$EVID == 0, , drop = FALSE]; k <- paste(o$ID, fmt(o$TIME), o$OUTEQ)
  list(val = tapply(paste(fmt(o$OUT), fmt(o$CENS)), k, function(v) paste(sort(v), collapse = " ; ")),
       cov = tapply(row(o[cov]), k, function(v) paste(sort(unique(v)), collapse = " ; "))) }
oa <- obs(a); ob <- obs(b); keys <- union(names(oa$val), names(ob$val))
dv <- keys[is.na(oa$val[keys]) | is.na(ob$val[keys]) | oa$val[keys] != ob$val[keys]]
dc <- intersect(names(oa$cov), names(ob$cov)); dc <- dc[oa$cov[dc] != ob$cov[dc]]
say(!length(dc), " covariates unchanged at every shared observation time (", length(dc), " differ)")
say(all(grepl(" 1$", dv)), " only plasma keys differ")
say(length(dv) >= 1L && length(dv) <= max_keys, " differing observation keys: ", length(dv), " (expected 1-", max_keys, ")")
for (k in dv) cat("      ", k, ": frozen [", ifelse(is.na(oa$val[k]), "-", oa$val[k]), "] -> candidate [", ifelse(is.na(ob$val[k]), "-", ob$val[k]), "]\n", sep = "")
cat(if (fails) "FAIL" else "PASS", " MEM_VALID.csv candidate vs frozen\n")
quit(save = "no", status = as.integer(fails > 0L))
RS
  cat > "$t/compare.R" <<'RS'
# Candidate vs frozen results (read-only). Paper items and key intermediate
# results: identical (checksum), or for CSVs the number of differing cells.
args <- commandArgs(trailingOnly = TRUE); fz <- args[1]; cd <- args[2]; out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ms <- "Pmetrics/generated/manuscript"
files <- c(file.path(ms, setdiff(list.files(file.path(cd, ms)), "MANIFEST.csv")),
           file.path("Pmetrics/generated", c("validation_opt_run1500_15", "validation_opt_run21_22", "validation_opt_run23_24", "validation_opt_run25_26"),
                     rep(c("valid_occasion_errors.csv", "valid_observed_timing.csv"), each = 4)),
           "Pmetrics/generated/mmopt/mmopt_scan_run1500.csv", "Pmetrics/src/MEM1.csv", "Pmetrics/src/MEM_VALID.csv",
           file.path("Pmetrics/Runs", c("1500", "21", "23", "25"), "outputs", "cycles.csv"))
md5 <- function(p) unname(tools::md5sum(p))
cmp1 <- function(f) {
  a <- file.path(fz, f); b <- file.path(cd, f)
  if (!file.exists(a) || !file.exists(b)) return(data.frame(file = f, result = paste0("missing in ", if (!file.exists(a)) "frozen" else "candidate"), detail = ""))
  if (md5(a) == md5(b)) return(data.frame(file = f, result = "identical", detail = ""))
  if (!grepl("\\.csv$", f)) return(data.frame(file = f, result = "differs", detail = "binary/svg"))
  sk <- if (grepl("^Pmetrics/src/", f)) 1 else 0
  x <- utils::read.csv(a, skip = sk, check.names = FALSE, stringsAsFactors = FALSE)
  y <- utils::read.csv(b, skip = sk, check.names = FALSE, stringsAsFactors = FALSE)
  if (grepl("cycles.csv$", f)) { x <- utils::tail(x, 1); y <- utils::tail(y, 1) }
  if (!identical(dim(x), dim(y)) || !identical(names(x), names(y)))
    return(data.frame(file = f, result = "differs", detail = sprintf("rows %d -> %d; columns %d -> %d", nrow(x), nrow(y), ncol(x), ncol(y))))
  nd <- 0L; mx <- 0; cols <- character()
  for (v in names(x)) {
    p <- x[[v]]; q <- y[[v]]
    if (is.numeric(p) && is.numeric(q)) { d <- abs(p - q); bad <- xor(is.na(p), is.na(q)) | (!is.na(d) & d > 1e-9 * pmax(1, abs(p)))
      if (any(!is.na(d))) mx <- max(mx, d, na.rm = TRUE)
    } else bad <- xor(is.na(p), is.na(q)) | (!is.na(p) & !is.na(q) & as.character(p) != as.character(q))
    if (any(bad)) { nd <- nd + sum(bad); cols <- c(cols, v) }
  }
  data.frame(file = f, result = if (nd) "differs" else "identical values", detail = if (nd) sprintf("%d cells differ (columns: %s); max |numeric difference| %.4g", nd, paste(utils::head(cols, 8), collapse = ", "), mx) else "")
}
res <- do.call(rbind, lapply(files, cmp1))
utils::write.csv(res, file.path(out, "comparison_with_frozen.csv"), row.names = FALSE)
for (i in seq_len(nrow(res))) cat(sprintf("%-18s %s %s\n", res$result[i], res$file[i], if (nzchar(res$detail[i])) paste0("[", res$detail[i], "]") else ""))
cat("written: ", file.path(out, "comparison_with_frozen.csv"), "\n", sep = "")
RS
}

# ---------------------------------------------------------------------------
# Self-test: harmless stages (sleep / echo / exit 7), no R, no repository data.
# ---------------------------------------------------------------------------
selftest() {
  local root fails=0 run sp t pids p
  root="$(mktemp -d)"; CAND_ROOT="$root"; MEM_LOCK="$root/.run.lock"; export MEM_CAND_ROOT="$root"
  ok() { echo "PASS  $*"; }; bad() { echo "FAIL  $*"; fails=$((fails + 1)); }
  mkst() {   # make a fake candidate with a plan
    local mode="$1" c="$root/$2"; PLAN_NAMES=(); PLAN_DEPS=(); PLAN_LOCK=(); PLAN_CMDS=()
    mkdir -p "$c/_run"/{logs,state,tools}; RUN="$c/_run"; cp "$SELF" "$RUN/runner.sh"
    { printf 'export MEM_LOCK=%q\nMAX_JOBS=2\nFAIL_FAST=0\nSUP_POLL=1\n' "$MEM_LOCK"; } > "$RUN/env"
    define_plan "$mode"; write_plan "$RUN"; put "$root/current" "$c"
  }
  echo "== 1. syntax and graph"
  bash -n "$SELF" && ok "bash -n" || bad "bash -n"
  PLAN_NAMES=(); PLAN_DEPS=(); PLAN_LOCK=(); PLAN_CMDS=(); define_plan full; check_plan > /dev/null && ok "full plan: $(check_plan)" || bad "full plan invalid: $(check_plan)"
  PLAN_NAMES=(); PLAN_DEPS=(); PLAN_LOCK=(); PLAN_CMDS=(); define_plan selftest_cycle; check_plan > /dev/null && bad "cycle not detected" || ok "cycle detected: $(check_plan)"
  echo "== 2. detached run with a failing stage (max jobs 2)"
  take_lock; mkst selftest t1; launch_supervisor "$RUN"; sp=$(cat "$RUN/supervisor.pid")
  alive "$sp" && ok "supervisor detached, pid file $sp" || bad "supervisor not alive"
  ( take_lock ) 2>/dev/null && bad "overlapping run was allowed" || ok "overlapping run refused while pid $sp runs"
  for t in $(seq 1 240); do [[ "$(get "$RUN/run_state")" == running ]] || break; sleep 1; done   # Windows is slow
  local want="a:ok b:ok c:ok d:failed e:blocked f:ok g:ok h:ok" got=""
  for p in a b c d e f g h; do got+="$p:$(get "$RUN/state/$p.state") "; done
  [[ "${got% }" == "$want" ]] && ok "final states: $want" || bad "final states: $got (want $want)"
  [[ "$(get "$RUN/state/d.rc")" == 7 ]] && ok "stage exit code preserved (d = 7)" || bad "d rc $(get "$RUN/state/d.rc")"
  grep -q $'^2\t7\t' "$RUN/state/d.cmds" && ! grep -q never "$RUN/logs/d.log" && ok "per-command exit codes recorded; stage stopped at first failure" || bad "per-command codes"
  [[ "$(get "$RUN/exit_code")" == 1 && "$(get "$RUN/run_state")" == failed ]] && ok "run exit code 1 (failed)" || bad "run exit $(get "$RUN/exit_code")"
  grep -qE '^\[[0-9-]+ [0-9:]+\] a-out' "$RUN/logs/a.log" && grep -qE '^\[[0-9-]+ [0-9:]+\] ! b-err' "$RUN/logs/b.log" && grep -q b-err "$RUN/logs/b.stderr.log" \
    && ok "timestamped stdout/stderr logs" || bad "log format"
  local fs fe gs ge; fs=$(get "$RUN/state/f.start"); fe=$(get "$RUN/state/f.end"); gs=$(get "$RUN/state/g.start"); ge=$(get "$RUN/state/g.end")
  { ((gs >= fe)) || ((fs >= ge)); } && ok "lock: f and g did not overlap" || bad "lock overlap f $fs-$fe g $gs-$ge"
  local maxc; maxc=$(awk '/stage .* started/{c++; if(c>m)m=c} /stage .* (ok|FAILED)/{c--} END{print m}' "$RUN/supervisor.log")
  ((maxc <= 2)) && ok "concurrency never above 2 (max $maxc)" || bad "concurrency $maxc"
  [[ ! -d "$MEM_LOCK" ]] && ok "lock released at the end" || bad "lock left behind"
  render "$RUN" 2 > "$root/render.txt"; grep -q 'FAILED: per-command' "$root/render.txt" && grep -q 'run:       failed' "$root/render.txt" && ok "status shows failure and per-command codes" || bad "status output"
  echo "== 3. stop"
  take_lock; mkst selftest_long t2; launch_supervisor "$RUN"
  for t in $(seq 1 60); do [[ "$(get "$RUN/state/x.state")" == running && "$(get "$RUN/state/y.state")" == running ]] && break; sleep 1; done; sleep 1
  pids="$(get "$RUN/supervisor.pid") $(get "$RUN/state/x.pid") $(get "$RUN/state/y.pid")"
  local so; so=$(bash "$SELF" status "$root/t2"); grep -q 'x  *running' <<< "$so" && ok "status: two stages running" || bad "status while running"
  timeout 60 bash "$SELF" watch --once "$root/t2" > /dev/null 2>&1 && ok "watch --once returns without touching the run" || bad "watch --once"
  bash "$SELF" stop "$root/t2" > /dev/null
  for t in $(seq 1 60); do [[ "$(get "$RUN/run_state")" == stopped ]] && break; sleep 1; done
  local live=0; for p in $pids; do alive "$p" && live=1; done
  pgrep -f "sleep 300" >/dev/null 2>&1 && live=1
  [[ "$(get "$RUN/run_state")" == stopped && $live == 0 ]] && ok "stop: supervisor and stage trees ended; run_state stopped" || bad "stop (state $(get "$RUN/run_state"), live $live)"
  [[ "$(get "$RUN/state/z.state")" == not_started && "$(get "$RUN/exit_code")" == 130 ]] && ok "stop: dependents not started; exit code 130" || bad "stop states"
  if [[ "${MEM_SELFTEST_KEEP:-0}" == 1 ]]; then echo "kept: $root"; else rm -rf "$root"; fi
  echo; ((fails)) && { echo "SELFTEST: $fails FAILED"; return 1; } || echo "SELFTEST: all passed"
}

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
cmd="${1:-help}"; shift || true
case "$cmd" in
  _stage)     _stage "$@" ;;
  _supervise) _supervise "$@" ;;
  _frozen_check) _frozen_check "$@" ;;
  plan)       define_plan full; check_plan || exit 1; print_plan ;;
  selftest)   selftest ;;
  start|preflight)
    reuse=0; for a in "$@"; do case "$a" in --reuse-pop-runs) reuse=1 ;; *) die "unknown option $a" ;; esac; done
    mode=full; [[ "$cmd" == preflight ]] && mode=pre
    setup_candidate "$mode" "$reuse"
    if [[ "$cmd" == preflight ]]; then
      echo "== preflight (foreground): checks, data preparation, MEM_VALID comparison, validation checks"
      bash "$RUN/runner.sh" _supervise "$RUN" >> "$RUN/supervisor.log" 2>&1; ec=$?
      render "$RUN" 0
      for n in valid_diff valid_checks; do [[ -f "$RUN/logs/$n.log" ]] && { echo "--- $n"; grep -E 'PASS|FAIL|plasma|ELF|anchors|Validation anchors' "$RUN/logs/$n.log" | cut -c22- | head -40; }; done
      echo "PREFLIGHT: $([[ $ec == 0 ]] && echo PASS || echo FAIL) (logs: $RUN/logs/)"; exit "$ec"
    fi
    launch_supervisor "$RUN"
    cat <<TXT
== started in the background (supervisor pid $(cat "$RUN/supervisor.pid")); closing this window does not stop it.
   watch:   bash mmopt_run.sh watch
   status:  bash mmopt_run.sh status
   stop:    bash mmopt_run.sh stop
   folder:  ${RUN%/_run}
   logs:    $RUN/logs/<stage>.log   supervisor: $RUN/supervisor.log
   result:  $RUN/run_state, $RUN/exit_code; comparison: $RUN/compare/comparison_with_frozen.csv
TXT
    ;;
  status) render "$(resolve_run "${1:-}")" ;;
  resume)
    RUN="$(resolve_run "${1:-}")"; . "$RUN/env"; CAND_ROOT="$(dirname "$MEM_LOCK")"; take_lock
    alive "$(get "$RUN/supervisor.pid")" && { rm -rf "$MEM_LOCK"; die "this run is still active"; }
    load_plan "$RUN"; k=0
    for n in "${PLAN_NAMES[@]}"; do case "$(get "$RUN/state/$n.state")" in
      failed|blocked|not_started|stopped|running) put "$RUN/state/$n.state" pending; rm -f "$RUN/state/$n.rc" "$RUN/state/$n.end"; k=$((k + 1)) ;; esac; done
    rm -f "$RUN/STOP" "$RUN/ended" "$RUN/exit_code"; put "$MEM_LOCK/candidate" "${RUN%/_run}"; put "$CAND_ROOT/current" "${RUN%/_run}"
    echo "[$(now)] resume: $k stage(s) reset to pending" >> "$RUN/supervisor.log"
    launch_supervisor "$RUN"; echo "resumed $k stage(s) in ${RUN%/_run} (supervisor pid $(cat "$RUN/supervisor.pid")); watch: bash mmopt_run.sh watch" ;;
  watch)
    once=0; [[ "${1:-}" == --once ]] && { once=1; shift; }
    run="$(resolve_run "${1:-}")"
    trap 'echo; echo "(stopped watching; the run continues)"; exit 0' INT
    while :; do
      [[ -t 1 ]] && ((once == 0)) && clear
      render "$run" 6
      ((once)) && exit 0
      case "$(get "$run/run_state")" in running) ;; *) echo "run ended: $(get "$run/run_state") (exit $(get "$run/exit_code" ?))"; exit 0 ;; esac
      alive "$(get "$run/supervisor.pid")" || exit 1
      sleep "$WATCH_POLL"
    done ;;
  stop)
    run="$(resolve_run "${1:-}")"; . "$run/env"; touch "$run/STOP"
    sp=$(get "$run/supervisor.pid")
    if alive "$sp"; then kill -TERM "$sp" 2>/dev/null
      for i in $(seq 1 30); do alive "$sp" || break; sleep 1; done; fi
    if alive "$sp" || [[ "$(get "$run/run_state")" == running ]]; then   # supervisor gone or hung: stop stages directly
      kill_tree "$sp" 2>/dev/null
      load_plan "$run"
      for n in "${PLAN_NAMES[@]}"; do [[ "$(get "$run/state/$n.state")" == running ]] && { kill_tree "$(get "$run/state/$n.pid")"; put "$run/state/$n.state" stopped; }; done
      put "$run/run_state" stopped; put "$run/exit_code" 130; rm -rf "$MEM_LOCK"
    fi
    echo "stopped: $(cd "$run/.." && pwd)" ;;
  help|-h|--help|*) sed -n '2,30p' "$SELF" ;;
esac

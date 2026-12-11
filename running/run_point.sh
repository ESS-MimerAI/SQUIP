#!/usr/bin/env bash
# Run one state point end to end with the plain pipeline, with a disk guard:
#   MD (stages 1-5) -> all-atom S(q,w) + D -> solute-only S(q,w) + D
#   -> follow-up checks (species-resolved figure, centre-of-mass spectral check)
#
# Usage:
#   running/run_point.sh <name> <seed> <prod_ns> <need_gb> [pipeline args...]
#
#   <name>     run directory name under running/runs/ (must be unique per run)
#   <seed>     random seed for this run
#   <prod_ns>  production length in ns
#   <need_gb>  disk this run may write (trajectory + analysis), in GB
#
# Disk guard (checked before anything is written): the free space must cover
# this run's <need_gb>, PLUS the full reservation of every run_point.sh job
# still running, PLUS a fixed reserve (SQUIP_DISK_RESERVE_GB, default 20 GB).
# Otherwise the job refuses to start. Reservations live in
# running/runs/.reserve/ and are removed when the job ends.
#
# Outputs in running/runs/<name>/: 06_compute_sqw/ (both analyses),
# 07_analyze_results_all/ (all atoms), 07_analyze_results/ (solute only; its
# results.json also holds the species row: total, all-H, solute-H, water-H).
#
# Status in running/runs/<name>.status, one line per phase as it completes:
#   MD / ANALYSIS_ALL / ANALYSIS_SOLUTE / ROW_CHECK / FOLLOWUP : DONE|FAILED
#   OVERALL: DONE      MD and both analyses finished and the row check passed
#   OVERALL: FAILED    one of those failed (the line above says which)
# A failed FOLLOWUP is reported but does not fail the run: the trajectory and
# the dataset row are complete without it. Dataset-row acceptance is a
# separate, later decision and is not recorded here.
set -uo pipefail

NAME=$1; SEED=$2; PROD_NS=$3; NEED_GB=$4; shift 4
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RUNS="$ROOT/running/runs"
RUN="$RUNS/$NAME"
LOG="$RUNS/$NAME.log"
STATUS="$RUNS/$NAME.status"
RESERVE_DIR="$RUNS/.reserve"
RESERVE_GB=${SQUIP_DISK_RESERVE_GB:-20}
NTOMP=${SQUIP_NTOMP:-12}

mkdir -p "$RESERVE_DIR"
now() { date '+%F %T'; }
mark() { echo "$1: $2 $(now)${3:+ $3}" >> "$STATUS"; }
fail() { mark "$1" FAILED "$2"; echo "OVERALL: FAILED $(now)" | tee -a "$STATUS"; exit 1; }
prefail() { echo "OVERALL: FAILED $(now) $*" | tee "$STATUS"; exit 1; }

# ---- disk guard (serialised so two launches cannot both pass on the same space)
exec 9>"$RESERVE_DIR/.lock"
flock 9
if [ -e "$RESERVE_DIR/$NAME" ]; then
    flock -u 9; prefail "a job named $NAME is already running (reservation exists)"
fi
if [ -e "$RUN/manifest.json" ] && [ "${SQUIP_ALLOW_RESUME:-0}" != 1 ]; then
    flock -u 9; prefail "$RUN already exists; set SQUIP_ALLOW_RESUME=1 to resume it"
fi
FREE_GB=$(df -BG --output=avail "$RUNS" | tail -1 | tr -dc '0-9')
HELD_GB=0
for f in "$RESERVE_DIR"/*; do
    [ -f "$f" ] && HELD_GB=$((HELD_GB + $(cat "$f")))
done
REQUIRED_GB=$((NEED_GB + HELD_GB + RESERVE_GB))
if [ "$FREE_GB" -lt "$REQUIRED_GB" ]; then
    flock -u 9
    prefail "disk guard: ${FREE_GB} GB free, need ${REQUIRED_GB} GB (this run ${NEED_GB} + running jobs ${HELD_GB} + reserve ${RESERVE_GB})"
fi
echo "$NEED_GB" > "$RESERVE_DIR/$NAME"
flock -u 9
trap 'rm -f "$RESERVE_DIR/$NAME"' EXIT
rm -f "$STATUS"
echo "$(date '+%F %T') start $NAME seed=$SEED prod_ns=$PROD_NS: ${FREE_GB} GB free, required ${REQUIRED_GB} GB" >> "$LOG"

# ---- run
source ~/miniforge3/etc/profile.d/conda.sh && conda activate squip
cd "$ROOT"
COMMON=(--run-dir "$RUN" --seed "$SEED" --prod-ns "$PROD_NS" --ntomp "$NTOMP"
        --disk-budget-gb "$NEED_GB" "$@")

# 1. MD only (stages 1-5, including the production gates)
python running/pipeline.py "${COMMON[@]}" --md-only >> "$LOG" 2>&1 \
    || fail MD "see $LOG"
mark MD DONE "$(du -sh "$RUN/05_production_md/prod.xtc" | cut -f1) trajectory"

# 2. All-atom scattering analysis (the MD stages are cached)
python running/pipeline.py "${COMMON[@]}" >> "$LOG" 2>&1 \
    || fail ANALYSIS_ALL "see $LOG"
rm -rf "$RUN/07_analyze_results_all"
cp -r "$RUN/07_analyze_results" "$RUN/07_analyze_results_all"
mark ANALYSIS_ALL DONE

# 3. Solute-only scattering analysis on the same trajectory
python running/pipeline.py "${COMMON[@]}" --selection "moltype Protein*" >> "$LOG" 2>&1 \
    || fail ANALYSIS_SOLUTE "see $LOG"
mark ANALYSIS_SOLUTE DONE

# 4. The row must be complete: all solute molecules found, both hard checks
#    passed in both analyses, and the species subtraction was possible.
ROW=$(python - "$RUN" <<'PY' 2>&1
import json, sys
run = sys.argv[1]
bad = []
for d in ("07_analyze_results_all", "07_analyze_results"):
    r = json.load(open(f"{run}/{d}/results.json"))
    for c in ("f_incoh_t0_matches_norm", "q_range_covers_qens"):
        if not r["checks"].get(c):
            bad.append(f"{d}: {c}")
    n = r.get("solute_com_msd", {}).get("n_molecules")
    if n != r["config"]["nmol"]:
        bad.append(f"{d}: {n} solute molecules, expected {r['config']['nmol']}")
    if r.get("n_blocks", 1) < 2:
        bad.append(f"{d}: no block errors")
sp = r.get("species") or {}
if "error" in sp or "water_H" not in sp:
    bad.append("species row: " + str(sp.get("error", "missing")))
print("; ".join(bad))
sys.exit(1 if bad else 0)
PY
) || fail ROW_CHECK "$ROW"
mark ROW_CHECK DONE

echo "OVERALL: DONE $(now) $(du -sh "$RUN" | cut -f1)" >> "$STATUS"

# 5. Follow-up checks (do not change the row; failure is reported, not fatal)
FOLLOW=DONE
python running/plot_species_cut.py "$RUN" >> "$LOG" 2>&1 || FOLLOW=FAILED
python running/com_spectral_check.py "$RUN" >> "$LOG" 2>&1 || FOLLOW=FAILED
mark FOLLOWUP "$FOLLOW" "$(du -sh "$RUN" | cut -f1) total"

#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/../insulin-v04-run-XXXXXX")
echo "$out"
cp *.py phase.sh finalize.sh do.sh sad.mtz insulin-chains.fasta "$out/"
cd "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset CCP4 CCP4_ROOT CCP4_SCR PHASEBUILD_PYTHON
py=$PWD/../.oasis-env/bin/python
repo=$PWD/../review-2026-11-30/dev/OASIS4.3-Build
export PYTHONPATH=$repo/src
mkdir traces harvest first
cp -a "$repo/../OASIS-Refine/minirefmac" first/
"$py" centers.py >centerhits
"$py" solve.py >sol
pids=()
trace_map(){
 local file=$1 name=$2 seed=$3 width=$4
 "$py" -u "$repo/run_phasebuild.py" trace "$file" --profile "$repo/models/1tqw_1p9.npz" --max-residues 51 --seed "$seed" --beam-width "$width" --output "trace-$name" >"trace-$name.log" 2>&1
 cp "trace-$name/backbone.cif" "traces/$name.cif"
}
for step in a b c; do
 bash phase.sh
 "$py" hand.py
 if [[ $step != c ]]; then
  mkdir "$step"
  if [[ $step == a ]]; then
   "$py" restrain.py >newsol
  else
   "$py" difference.py >newsol
  fi
  mv plus minus plus.log minus.log inputs sol plus.pdb minus.pdb "$step/"
  mv newsol sol
  trace_map "$step/inputs/map_phases.mtz" "$step" 0 4 &
  pids+=("$!")
  if [[ $step == b ]]; then
   for s in {1..6}; do
    trace_map b/inputs/map_phases.mtz "seed$s" "$s" 6 &
    pids+=("$!")
   done
  fi
 else
  (cd first; "$py" ../sites.py ../inputs)
  trace_map inputs/map_phases.mtz c 0 4 &
  pids+=("$!")
  "$py" harvest.py >harvest.log
 fi
done
for p in "${pids[@]}"; do wait "$p"; done
bash do.sh
"$py" add_tail.py 0 joined
cp anchor-work.mtz joined/assigned-work.mtz
(
 cd joined
 pids=()
 "$py" ../gap_pairs.py >pairs.txt
 while read -r pair; do
  for t in 11 12 13 22 23; do
   "$py" ../close.py $pair $t >"gap-${pair% *}-$t.log" 2>&1 &
   pids+=("$!")
  done
 done <pairs.txt
 for p in "${pids[@]}"; do wait "$p"; done
)
bash finalize.sh

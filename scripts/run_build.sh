set -eu
source env.sh
pids=()
for i in 0 1 2 3; do
 "$py" build.py beam$i >build$i.log 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done

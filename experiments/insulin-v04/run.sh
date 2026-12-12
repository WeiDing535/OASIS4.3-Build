#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
repo=$(realpath ../..)
base=$(mktemp -d "${TMPDIR:-/tmp}/insulin-v04-XXXXXX")
mkdir -p "$base/review-2026-11-30/dev" "$base/release"
ln -s "$repo" "$base/github-insulin-v02"
ln -s "$repo" "$base/review-2026-11-30/dev/OASIS4.3-Build"
ln -s "$(realpath -e "${OASIS_REFINE:?Set OASIS_REFINE to the directory containing minirefmac}")" "$base/review-2026-11-30/dev/OASIS-Refine"
ln -s "$(realpath -e "${VIRTUAL_ENV:?Activate the OASIS virtual environment}")" "$base/.oasis-env"
cp *.sh *.py *.mtz *.fasta "$base/release/"
exec bash "$base/release/launch.sh"

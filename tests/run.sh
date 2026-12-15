#!/bin/bash
# Run test cases: tests/run.sh [mini|poor_fit|no_hits|all]   (default: mini)
#   mini      fly + human spike-in on the bundled mini DB (seconds, needs the ECMSD conda env on PATH)
#   poor_fit, no_hits   need a full DB:  DB=/path/to/db tests/run.sh poor_fit
set -euo pipefail
export WD="$(cd "$(dirname "$0")/.." && pwd)"
T="$WD/tests"
BIN="$(mktemp -d)"; trap 'rm -rf "$BIN"' EXIT
ln -s "$WD/shell/ECMSD.sh" "$BIN/ECMSD"; export PATH="$BIN:$PATH" # the case scripts call `ECMSD`

run() {
  case "$1" in
    mini) bash "$T/mini/run.sh" ;;
    poor_fit) bash "$T/poor_fit/test_poor_fit.sh" ;;
    no_hits) bash "$T/no_hits_above_threshold/test_no_hits_above_threshold.sh" ;;
    *) echo "unknown case '$1'" >&2; exit 2 ;;
  esac
}
case "${1:-mini}" in
  all) for c in mini poor_fit no_hits; do run $c; done ;;
  *) run "${1:-mini}" ;;
esac

#!/bin/sh
# Every test of the command line and the viewer against independent answers.
#
#   sh testdata/run_all.sh ./depthtrace [WORKDIR]
#
# Makes the simulated data, runs the suites one after another and prints one
# line for each; the logs stay in WORKDIR/logs (default: a new temporary
# directory). Exit code 1 if anything failed. Needs Python 3.9 with numpy,
# 6 GB of memory and about 10 minutes on two cores.
# Used if installed, otherwise the suite is skipped: samtools, mosdepth and
# pandepth (or SAMTOOLS=, MOSDEPTH=, PANDEPTH=/path); playwright with Chrome
# for the page itself (CHROME=/path).
[ -x "$1" ] || { sed -n '2,/^\[/p' "$0" | sed -n 's/^# \{0,1\}//p'; exit 2; }
BIN=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
HERE=$(cd "$(dirname "$0")" && pwd)
W=${2:-$(mktemp -d "${TMPDIR:-/tmp}/depthtrace_tests.XXXXXX")}
mkdir -p "$W/logs" && W=$(cd "$W" && pwd) || exit 2
SAMTOOLS=${SAMTOOLS:-$(command -v samtools)}
MOSDEPTH=${MOSDEPTH:-$(command -v mosdepth)}
PANDEPTH=${PANDEPTH:-$(command -v pandepth)}
python3 -c 'import sys, numpy; sys.exit(sys.version_info < (3, 9))' || { echo "Python 3.9 with numpy is needed"; exit 2; }
echo "$("$BIN" version), logs in $W/logs"
if [ ! -f "$W/sim/B.pkl" ]; then
  echo "simulating the data ..."
  python3 "$HERE/simbam.py" "$W/sim" > "$W/logs/simbam.log" 2>&1 || { tail -5 "$W/logs/simbam.log"; exit 1; }
fi
bad=0
suite() {
  name=$1; shift
  t=$(date +%s)
  if python3 "$HERE/$name.py" "$@" > "$W/logs/$name.log" 2>&1; then r=ok; else r=FAILED; bad=1; fi
  printf '%-22s %-7s %4d s  %s\n' "$name" "$r" $(($(date +%s) - t)) "$(grep ' checks, ' "$W/logs/$name.log" | tail -1 | sed 's/TOTAL //')"
}
skip() { printf '%-22s skipped         %s\n' "$1" "$2"; }

suite test_semantics "$BIN" "$W/sim"
suite run_tests "$BIN" "$W/sim"
suite test_index "$BIN" $SAMTOOLS
suite test_proof "$BIN"
for s in test_annot test_plot test_api test_compare test_replay test_report test_features test_viewer_analysis; do
  suite $s "$BIN" "$W/sim"
done
if python3 -c 'import playwright' 2>/dev/null; then
  suite test_gui_compare "$BIN" "$W/sim"
  suite test_gui_index "$BIN"
else
  skip test_gui_compare "playwright is not installed"
  skip test_gui_index "playwright is not installed"
fi
if [ -n "$SAMTOOLS" ]; then
  suite test_cram "$BIN" "$SAMTOOLS"
  set -- --samtools "$SAMTOOLS"
  [ -n "$MOSDEPTH" ] && set -- "$@" --mosdepth "$MOSDEPTH"
  [ -n "$PANDEPTH" ] && set -- "$@" --pandepth "$PANDEPTH"
  suite test_tools "$BIN" "$W/sim" "$@"
else
  skip test_cram "samtools is not installed"
  skip test_tools "samtools is not installed"
fi
[ $bad = 0 ] && echo "all suites passed" || echo "FAILED: see $W/logs"
exit $bad

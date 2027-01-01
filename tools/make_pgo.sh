#!/bin/sh
# Makes default.pgo, the profile with which `go build` decides what to inline:
# CPU profiles of typical runs on one thread, merged.
#   sh tools/make_pgo.sh ./depthtrace short.bam long.bam new.cram old.cram TARGETS.bed REGION default.pgo
# new.cram and old.cram: CRAM 3.1 and 3.0. The profile in this directory comes
# from the simulated data of the benchmarks (README).
[ $# = 8 ] || { sed -n '2,/^\[/p' "$0" | sed -n 's/^# \{0,1\}//p'; exit 2; }
P=$1 S=$2 L=$3 C=$4 C0=$5 T=$6 R=$7 OUT=$8
D=$(mktemp -d); trap 'rm -rf "$D"' EXIT
k=0
run() {
  k=$((k + 1))
  DEPTHTRACE_CPUPROFILE=$D/$k.prof "$P" "$@" -t 1 > /dev/null 2> "$D/err" || { echo "failed: $*"; tail -2 "$D/err"; exit 1; }
}
for i in 1 2 3; do
  for x in "-w 1000" "-w 1000 -s" "-w 1000 -bq 20" "-a" "-b $T"; do run depth -i "$S" $x -o "$D/o"; done
  for x in "-w 1000" "-w 1000 -minid 0.9 -bq 10"; do run depth -i "$L" $x -o "$D/o"; done
  for x in "-w 1000" "-w 1000 -s" "-w 1000 -bq 20"; do run depth -i "$C" $x -o "$D/o"; done
  for x in "-w 1000" "-w 1000 -s -bq 20"; do run depth -i "$C0" $x -o "$D/o"; done
  run compare -i "$S" -R "$R" -A q=0 -B q=30,P -T 20 -o "$D/c"
  run compare -i "$C" -R "$R" -A default -B s,bq=20 -T 20 -o "$D/c"
  run scan -i "$S" -R "$R" -P q=0 -vary q=10,30 -vary s -vary bq=20 -T 20 -o "$D/s"
  run plot -i "$S" -R "$R" -o "$D/p.svg"
done
"${GO:-go}" tool pprof -proto "$D"/*.prof > "$OUT"

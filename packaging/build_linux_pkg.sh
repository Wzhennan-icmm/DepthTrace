#!/bin/sh
# Assemble dist/depthtrace-v<version>-linux.tar.gz (binaries, icon, desktop installer, README).
set -e
cd "$(dirname "$0")/.."
V=$1
D=dist/depthtrace-v$V-linux
rm -rf "$D" && mkdir -p "$D"
cp dist/depthtrace-linux-amd64 dist/depthtrace-linux-arm64 "$D/"
chmod 755 "$D"/depthtrace-linux-*
cp packaging/icons/depthtrace_256.png "$D/depthtrace.png"
cp packaging/linux/install.sh "$D/"
cp README.md README.en.md README.zh-CN.md CHANGELOG.md LICENSE screenshot.png styles.png plot_example.png filters.png "$D/"
mkdir -p "$D/docs" "$D/examples" "$D/testdata"
cp docs/roadmap.zh-CN.md docs/plot-example.en.svg "$D/docs/"
cp examples/README.md examples/run_example.sh "$D/examples/"
cp -R examples/expected "$D/examples/"
cp testdata/scenario_gen.py testdata/simbam.py "$D/testdata/"
tar -C dist -czf "dist/depthtrace-v$V-linux.tar.gz" "depthtrace-v$V-linux"
echo "wrote dist/depthtrace-v$V-linux.tar.gz"

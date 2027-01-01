#!/bin/sh
# Assemble dist/depthtrace-v<version>-linux.tar.gz (binaries, icon, installer, documents).
set -e
cd "$(dirname "$0")/.."
V=$1
N=depthtrace-v$V-linux
D=dist/$N
rm -rf "$D" && mkdir -p "$D"
cp dist/depthtrace-linux-amd64 dist/depthtrace-linux-arm64 "$D/"
chmod 755 "$D"/depthtrace-linux-*
cp packaging/icons/depthtrace_256.png "$D/depthtrace.png"
cp packaging/linux/install.sh "$D/"
cp README.md README.en.md README.zh-CN.md CHANGELOG.md LICENSE "$D/"
cp -r docs examples "$D/"
mkdir -p "$D/bench" "$D/testdata/legacy"
cp bench/crosscheck.py "$D/bench/" # for one's own data, named by `depthtrace recipe`
# what examples/run_example.sh reads:
cp testdata/scenario_gen.py testdata/simbam.py "$D/testdata/"
cp testdata/legacy/example-2.1.0.json "$D/testdata/legacy/"
tar -C dist --sort=name --owner=0 --group=0 --numeric-owner ${SOURCE_DATE_EPOCH:+--mtime=@$SOURCE_DATE_EPOCH} -cf - "$N" | gzip -9n > "dist/$N.tar.gz"
echo "wrote dist/$N.tar.gz"

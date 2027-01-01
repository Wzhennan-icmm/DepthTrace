#!/bin/sh
# Build every package of a release into dist/: Linux, macOS, Windows, source.
#   GO=/path/to/go1.24/bin/go packaging/release.sh
# The same source, toolchain and SOURCE_DATE_EPOCH give the same bytes.
set -e
cd "$(dirname "$0")/.."
V=$(sed -n 's/^const version = "\(.*\)"$/\1/p' main.go)
export SOURCE_DATE_EPOCH=${SOURCE_DATE_EPOCH:-$(date +%s)}
rm -rf dist
./build.sh
python3 packaging/build_macos_app.py dist "$V" packaging/icons
sh packaging/build_linux_pkg.sh "$V"
cp dist/depthtrace-windows-amd64.exe "dist/depthtrace-v$V-windows-amd64.exe"
S=depthtrace-v$V-src
mkdir "dist/$S"
tar --exclude=./dist --exclude=./.git --exclude=__pycache__ --exclude='*.test' -cf - . | tar -C "dist/$S" -xf -
tar -C dist --sort=name --owner=0 --group=0 --numeric-owner --mtime="@$SOURCE_DATE_EPOCH" -cf - "$S" | gzip -9n > "dist/$S.tar.gz"
rm -rf "dist/$S"
cd dist
sha256sum "depthtrace-v$V"-*.zip "depthtrace-v$V"-*.tar.gz "depthtrace-v$V"-*.exe > "depthtrace-v$V-SHA256SUMS.txt"
cat "depthtrace-v$V-SHA256SUMS.txt"

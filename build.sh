#!/bin/sh
# Cross-compile depthtrace for all supported platforms into dist/. The same
# Go version makes the same files from the repository and the source package.
# GO=/path/to/go selects the toolchain. Releases use Go 1.24: programs built
# with a newer Go need a newer macOS (Go 1.25: macOS 12, Go 1.27: macOS 13).
set -e
cd "$(dirname "$0")"
GO=${GO:-go}
export CGO_ENABLED=0 GOTOOLCHAIN=local
mkdir -p dist
"$GO" version
for t in linux/amd64 linux/arm64 windows/amd64 darwin/amd64 darwin/arm64; do
  os=${t%/*}; arch=${t#*/}; ext=""
  [ "$os" = windows ] && ext=.exe
  echo "building $os/$arch"
  GOOS=$os GOARCH=$arch "$GO" build -trimpath -buildvcs=false -ldflags "-s -w" -o "dist/depthtrace-$os-$arch$ext" .
done

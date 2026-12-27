#!/bin/sh
# Cross-compile DepthTrace for all supported platforms into dist/.
set -e
cd "$(dirname "$0")"
mkdir -p dist
for t in linux/amd64 linux/arm64 windows/amd64 darwin/amd64 darwin/arm64; do
  os=${t%/*}; arch=${t#*/}; ext=""
  [ "$os" = windows ] && ext=.exe
  echo "building $os/$arch"
  CGO_ENABLED=0 GOOS=$os GOARCH=$arch go build -trimpath -ldflags "-s -w" -o "dist/depthtrace-$os-$arch$ext" .
done

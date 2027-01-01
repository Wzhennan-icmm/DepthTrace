#!/bin/sh
# 安装 DepthTrace（macOS）：
#   应用放到「应用程序」，终端命令 depthtrace 放到 /usr/local/bin（没有权限时放到 ~/.local/bin），最后自检。
# 用法：在终端里进入解压出来的文件夹，运行   sh install.sh
# 卸载：sh install.sh --uninstall
#
# 程序没有苹果开发者证书签名。用浏览器下载的文件带有“隔离”标记，macOS 会拦截这样的程序；
# 本脚本只对这个应用去掉该标记（xattr -d com.apple.quarantine），不改动系统设置。
#
# Installs DepthTrace.app into Applications and the command depthtrace, removes
# the quarantine mark from this app only (it is not signed with an Apple
# Developer ID) and runs the self-test.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
APP="$DIR/DepthTrace.app"
DEST=/Applications
[ -w "$DEST" ] || DEST="$HOME/Applications"
if [ "$1" = "--uninstall" ]; then
  rm -rf "/Applications/DepthTrace.app" "$HOME/Applications/DepthTrace.app"
  for f in /usr/local/bin/depthtrace "$HOME/.local/bin/depthtrace"; do
    if [ -L "$f" ]; then rm -f "$f"; fi
  done
  echo "已卸载 DepthTrace"
  exit 0
fi
if [ ! -d "$APP" ]; then
  echo "找不到 DepthTrace.app：请在解压出来的文件夹里运行本脚本"; exit 1
fi
mkdir -p "$DEST"
rm -rf "$DEST/DepthTrace.app"
cp -R "$APP" "$DEST/"
APP="$DEST/DepthTrace.app"
xattr -dr com.apple.quarantine "$APP" 2>/dev/null ||
  find "$APP" -exec xattr -d com.apple.quarantine {} \; 2>/dev/null || true
if command -v codesign >/dev/null 2>&1; then
  if ! codesign --verify --strict "$APP" 2>/dev/null; then
    echo "签名校验未通过，在本机重新做临时签名…"
    codesign --force --sign - "$APP"
  fi
fi
EXE="$APP/Contents/MacOS/depthtrace"
BIN=/usr/local/bin
if [ ! -d "$BIN" ] || [ ! -w "$BIN" ]; then BIN="$HOME/.local/bin"; mkdir -p "$BIN"; fi
ln -sf "$EXE" "$BIN/depthtrace"
echo "应用: $APP"
echo "命令: $BIN/depthtrace"
case ":$PATH:" in
  *":$BIN:"*) ;;
  *) echo "提示: $BIN 不在 PATH 中，可执行: echo 'export PATH=$BIN:\$PATH' >> ~/.zshrc，然后重新打开终端" ;;
esac
echo
"$EXE" selftest

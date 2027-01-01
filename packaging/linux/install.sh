#!/bin/sh
# 为当前用户安装 DepthTrace（不需要 root）：
#   命令行 depthtrace（~/.local/bin）+ 应用菜单里的「DepthTrace」图标，最后自检
# 用法：sh install.sh                安装
#       sh install.sh --replace-old  安装，并让旧命令 deptrace 指向新程序、去掉旧的菜单图标
#       sh install.sh --uninstall    卸载
# Installs the command depthtrace into ~/.local/bin and a menu entry, then runs the self-test.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
APPS="$HOME/.local/share/applications"
ICONS="$HOME/.local/share/icons/hicolor/256x256/apps"
BIN="$HOME/.local/bin"
refresh() { command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS" 2>/dev/null || true; }
case "$1" in
  --uninstall)
    if [ -L "$BIN/deptrace" ] && [ "$(readlink "$BIN/deptrace")" = depthtrace ]; then rm -f "$BIN/deptrace"; fi
    rm -f "$BIN/depthtrace" "$APPS/depthtrace.desktop" "$ICONS/depthtrace.png"
    refresh
    echo "已卸载 DepthTrace"
    exit 0 ;;
  ""|--replace-old) ;;
  *) sed -n '2,7p' "$0"; exit 2 ;;
esac
case "$(uname -m)" in
  x86_64|amd64) EXE=depthtrace-linux-amd64 ;;
  aarch64|arm64) EXE=depthtrace-linux-arm64 ;;
  *) echo "不支持的 CPU 架构: $(uname -m)"; exit 1 ;;
esac
mkdir -p "$BIN" "$APPS" "$ICONS"
cp "$DIR/$EXE" "$BIN/depthtrace.new"   # replaces a running program too
chmod 755 "$BIN/depthtrace.new"
mv -f "$BIN/depthtrace.new" "$BIN/depthtrace"
cp "$DIR/depthtrace.png" "$ICONS/depthtrace.png"
cat > "$APPS/depthtrace.desktop" <<DESKTOP
[Desktop Entry]
Type=Application
Name=DepthTrace
Comment=Auditable BAM sequencing depth: compute, compare and view
Comment[zh_CN]=可审计的 BAM 测序深度：计算、对比与查看
Exec="$BIN/depthtrace" gui --app %F
Icon=depthtrace
Terminal=false
Categories=Science;Biology;
Keywords=BAM;depth;coverage;sequencing;
DESKTOP
chmod 644 "$APPS/depthtrace.desktop"
if [ "$1" = "--replace-old" ]; then
  rm -f "$BIN/deptrace" "$APPS/deptrace.desktop" "$ICONS/deptrace.png"
  ln -s depthtrace "$BIN/deptrace"
elif [ -e "$BIN/deptrace" ] && [ ! -L "$BIN/deptrace" ]; then
  echo "提示: 检测到旧版 $BIN/deptrace（同一软件的旧名称），未改动。"
  echo "      运行 sh install.sh --replace-old 可让 deptrace 命令指向新程序并去掉旧的菜单图标。"
fi
refresh
echo "安装完成："
echo "  · 应用菜单中出现「DepthTrace」（桌面环境可能需要重新登录后显示）"
echo "  · 命令行: $BIN/depthtrace"
case ":$PATH:" in
  *":$BIN:"*) ;;
  *) echo "  提示: ~/.local/bin 不在 PATH 中，可执行: echo 'export PATH=\$HOME/.local/bin:\$PATH' >> ~/.bashrc" ;;
esac
echo
"$BIN/depthtrace" selftest

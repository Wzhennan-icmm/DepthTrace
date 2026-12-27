#!/bin/sh
# 为当前用户安装 DepthTrace（不需要 root）：
#   命令行 depthtrace（~/.local/bin）+ 应用菜单里的「DepthTrace」图标
# 卸载：sh install.sh --uninstall
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
APPS="$HOME/.local/share/applications"
ICONS="$HOME/.local/share/icons/hicolor/256x256/apps"
if [ "$1" = "--uninstall" ]; then
  rm -f "$HOME/.local/bin/depthtrace" "$APPS/depthtrace.desktop" "$ICONS/depthtrace.png"
  command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS" 2>/dev/null || true
  echo "已卸载 DepthTrace"
  exit 0
fi
case "$(uname -m)" in
  x86_64|amd64) BIN=depthtrace-linux-amd64 ;;
  aarch64|arm64) BIN=depthtrace-linux-arm64 ;;
  *) echo "不支持的 CPU 架构: $(uname -m)"; exit 1 ;;
esac
mkdir -p "$HOME/.local/bin" "$APPS" "$ICONS"
cp "$DIR/$BIN" "$HOME/.local/bin/depthtrace"
chmod 755 "$HOME/.local/bin/depthtrace"
cp "$DIR/depthtrace.png" "$ICONS/depthtrace.png"
cat > "$APPS/depthtrace.desktop" <<DESKTOP
[Desktop Entry]
Type=Application
Name=DepthTrace
Name[zh_CN]=DepthTrace BAM 深度查看器
Comment=Auditable BAM sequencing depth: compute, compare and view
Comment[zh_CN]=可审计的 BAM 测序深度：计算、对比与查看
Exec=$HOME/.local/bin/depthtrace gui --app %F
Icon=depthtrace
Terminal=false
Categories=Science;Biology;
Keywords=BAM;depth;coverage;sequencing;
DESKTOP
chmod 644 "$APPS/depthtrace.desktop"
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS" 2>/dev/null || true
echo "安装完成："
echo "  · 应用菜单中出现「DepthTrace」（桌面环境可能需要重新登录后显示）"
echo "  · 命令行: $HOME/.local/bin/depthtrace"
case ":$PATH:" in
  *":$HOME/.local/bin:"*) ;;
  *) echo "  提示: ~/.local/bin 不在 PATH 中，可执行: echo 'export PATH=\$HOME/.local/bin:\$PATH' >> ~/.bashrc" ;;
esac

#!/usr/bin/env python3
"""Build "DepthTrace.app" (universal: Intel + Apple silicon) from the
Go darwin binaries and zip it. Usage: build_macos_app.py dist version icons_dir"""
import os, shutil, stat, struct, sys, time, zipfile
NOW = time.localtime()[:6]

dist, version, icons = sys.argv[1], sys.argv[2], sys.argv[3]
LC_CODE_SIGNATURE = 0x1D


def macho_info(data):
    magic, cputype, sub, ftype, ncmds, _ = struct.unpack_from("<IiiIII", data)
    assert magic == 0xFEEDFACF, "not a 64-bit Mach-O"
    off, signed = 32, False
    for _ in range(ncmds):
        cmd, size = struct.unpack_from("<II", data, off)
        signed |= cmd == LC_CODE_SIGNATURE
        off += size
    return cputype, sub & 0x00FFFFFF, signed


def fat(paths, out):
    slices = []
    for p in paths:
        data = open(p, "rb").read()
        cpu, sub, signed = macho_info(data)
        slices.append((cpu, sub, data, signed, os.path.basename(p)))
    align = 14  # 16 KiB, as lipo uses for arm64
    off = 1 << align
    hdr = struct.pack(">II", 0xCAFEBABE, len(slices))
    body, arch = b"", b""
    for cpu, sub, data, _, _ in slices:
        off = (off + (1 << align) - 1) & ~((1 << align) - 1)
        arch += struct.pack(">iiIII", cpu, sub, off, len(data), align)
        body_start = off
        off += len(data)
        slices_pos = body_start
    with open(out, "wb") as f:
        f.write(hdr + arch)
        pos = len(hdr) + len(arch)
        off = 1 << align
        for cpu, sub, data, _, _ in slices:
            off = (off + (1 << align) - 1) & ~((1 << align) - 1)
            f.write(b"\0" * (off - pos))
            f.write(data)
            pos = off + len(data)
            off = pos
    # verify by parsing back
    raw = open(out, "rb").read()
    magic, n = struct.unpack_from(">II", raw)
    assert magic == 0xCAFEBABE and n == len(slices)
    for i, (cpu, sub, data, signed, name) in enumerate(slices):
        c, s, o, size, a = struct.unpack_from(">iiIII", raw, 8 + 20 * i)
        assert raw[o:o + size] == data and c == cpu
        kind = {0x01000007: "x86_64", 0x0100000C: "arm64"}.get(cpu, hex(cpu))
        print(f"  slice {kind:7s} offset {o:>9} size {size:>9}  code signature: {'yes' if signed else 'no'}  ({name})")
    os.chmod(out, 0o755)


TOP = "depthtrace-macOS"
app = os.path.join(dist, TOP, "DepthTrace.app")
shutil.rmtree(os.path.join(dist, TOP), ignore_errors=True)
os.makedirs(os.path.join(app, "Contents", "MacOS"))
os.makedirs(os.path.join(app, "Contents", "Resources"))
print("universal binary:")
fat([os.path.join(dist, "depthtrace-darwin-arm64"), os.path.join(dist, "depthtrace-darwin-amd64")],
    os.path.join(app, "Contents", "MacOS", "depthtrace"))
shutil.copy(os.path.join(icons, "depthtrace.icns"), os.path.join(app, "Contents", "Resources", "AppIcon.icns"))
open(os.path.join(app, "Contents", "PkgInfo"), "w").write("APPL????")
# Retain the original bundle identifier across the rename for macOS upgrades.
open(os.path.join(app, "Contents", "Info.plist"), "w").write(f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
	<key>CFBundleDevelopmentRegion</key><string>zh_CN</string>
	<key>CFBundleName</key><string>DepthTrace</string>
	<key>CFBundleDisplayName</key><string>DepthTrace</string>
	<key>CFBundleExecutable</key><string>depthtrace</string>
	<key>CFBundleIconFile</key><string>AppIcon</string>
	<key>CFBundleIdentifier</key><string>io.github.deptrace.viewer</string>
	<key>CFBundleInfoDictionaryVersion</key><string>6.0</string>
	<key>CFBundlePackageType</key><string>APPL</string>
	<key>CFBundleShortVersionString</key><string>{version}</string>
	<key>CFBundleVersion</key><string>{version}</string>
	<key>LSMinimumSystemVersion</key><string>11.0</string>
	<key>LSUIElement</key><true/>
	<key>NSHighResolutionCapable</key><true/>
	<key>LSApplicationCategoryType</key><string>public.app-category.utilities</string>
</dict>
</plist>
""")
shutil.copy(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "LICENSE"), os.path.join(dist, TOP, "LICENSE"))
readme = os.path.join(dist, TOP, "安装说明.txt")
open(readme, "w").write(f"""DepthTrace {version}（macOS 11 及以上，Intel 和 Apple 芯片通用）

安装
  1. 把「DepthTrace.app」拖到「应用程序」文件夹。
  2. 本应用未使用 Apple 开发者证书签名。首次打开时如遇系统拦截，请先核实下载来源。
     确认来源可信后，可在「系统设置 → 隐私与安全性」中选择「仍要打开」。

使用
  · 双击应用后会自动在浏览器中打开界面。程序本身在后台运行，没有窗口和 Dock 图标。
  · 再次双击应用即可返回已打开的页面。
  · 点页面右上角的 ⏻ 按钮即可退出。关闭浏览器页面 5 分钟后程序也会自动退出。

命令行（与 Linux / Windows 版相同的 depth、plot、index、compare、evidence、replay、verify、policy、recipe 命令）
  如需快捷命令，可执行以下两行。
    sudo mkdir -p /usr/local/bin
    sudo ln -s "/Applications/DepthTrace.app/Contents/MacOS/depthtrace" /usr/local/bin/depthtrace
  以下命令分别绘图、统计深度和比较两套规则。
    depthtrace plot -i sample.bam -R chr1:1,000,000-2,000,000 -o fig.svg
    depthtrace depth -i sample.bam -o out -w 1000
    depthtrace compare -i sample.bam -b targets.bed -A default -B q=30,P -o review
  运行 depthtrace help 或 depthtrace <命令> -h 查看帮助。
  运行 depthtrace help en 或设置 DEPTHTRACE_LANG=en 查看英文帮助。
""")


def zipdir(src_dir, zip_path):
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        base = os.path.dirname(src_dir)
        for root, dirs, files in os.walk(src_dir):
            rel = os.path.relpath(root, base)
            zi = zipfile.ZipInfo(rel + "/", NOW)
            zi.external_attr = (0o40755 << 16) | 0x10
            z.writestr(zi, b"")
            for fn in sorted(files):
                full = os.path.join(root, fn)
                zi = zipfile.ZipInfo(os.path.join(rel, fn), NOW)
                mode = os.stat(full).st_mode
                zi.external_attr = ((stat.S_IFREG | (0o755 if mode & 0o111 else 0o644)) << 16)
                zi.compress_type = zipfile.ZIP_DEFLATED
                with open(full, "rb") as f:
                    z.writestr(zi, f.read())


out = os.path.join(dist, f"depthtrace-v{version}-macOS.zip")
if os.path.exists(out):
    os.remove(out)
zipdir(os.path.join(dist, TOP), out)
print("wrote", out, os.path.getsize(out), "bytes")

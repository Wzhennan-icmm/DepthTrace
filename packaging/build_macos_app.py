#!/usr/bin/env python3
"""Build DepthTrace.app (universal: Intel + Apple silicon) from the Go darwin
binaries, seal and ad-hoc sign it, check the signature and zip it.

usage: build_macos_app.py dist version icons_dir

For a release that opens without any question on other people's Macs, run
packaging/sign_and_notarize.sh on the result (needs a Mac and an Apple
Developer ID).
"""
import os
import shutil
import stat
import struct
import sys
import time
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import macsign  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
dist, version, icons = sys.argv[1], sys.argv[2], sys.argv[3]
epoch = os.environ.get("SOURCE_DATE_EPOCH")
NOW = time.gmtime(int(epoch))[:6] if epoch else time.localtime()[:6]
LC_BUILD_VERSION = 0x32


def min_macos(m):
    for cmd, off, _ in macsign.commands(m):
        if cmd == LC_BUILD_VERSION:
            v = struct.unpack_from("<I", m, off + 12)[0]
            return v >> 16, v >> 8 & 255
    raise SystemExit("no LC_BUILD_VERSION")


parts = []
for arch in ("amd64", "arm64"):
    parts += macsign.slices(open(os.path.join(dist, "depthtrace-darwin-" + arch), "rb").read())
minos = "%d.%d" % max(min_macos(m) for _, _, m, _ in parts)

TOP = os.path.join(dist, "depthtrace-v%s-macOS" % version)
app = os.path.join(TOP, "DepthTrace.app")
shutil.rmtree(TOP, ignore_errors=True)
os.makedirs(os.path.join(app, "Contents", "MacOS"))
os.makedirs(os.path.join(app, "Contents", "Resources"))
exe = os.path.join(app, "Contents", "MacOS", "depthtrace")
with open(exe, "wb") as f:
    f.write(macsign.join(parts))
os.chmod(exe, 0o755)
shutil.copy(os.path.join(icons, "depthtrace.icns"), os.path.join(app, "Contents", "Resources", "AppIcon.icns"))
with open(os.path.join(app, "Contents", "PkgInfo"), "w") as f:
    f.write("APPL????")
with open(os.path.join(app, "Contents", "Info.plist"), "w") as f:
    f.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
	<key>CFBundleDevelopmentRegion</key><string>zh_CN</string>
	<key>CFBundleName</key><string>DepthTrace</string>
	<key>CFBundleDisplayName</key><string>DepthTrace</string>
	<key>CFBundleExecutable</key><string>depthtrace</string>
	<key>CFBundleIconFile</key><string>AppIcon</string>
	<key>CFBundleIdentifier</key><string>io.github.depthtrace.viewer</string>
	<key>CFBundleInfoDictionaryVersion</key><string>6.0</string>
	<key>CFBundlePackageType</key><string>APPL</string>
	<key>CFBundleShortVersionString</key><string>{version}</string>
	<key>CFBundleVersion</key><string>{version}</string>
	<key>LSMinimumSystemVersion</key><string>{minos}</string>
	<key>LSUIElement</key><true/>
	<key>NSHighResolutionCapable</key><true/>
	<key>LSApplicationCategoryType</key><string>public.app-category.utilities</string>
</dict>
</plist>
""")
macsign.sign_app(app)
if not macsign.verify(app):
    sys.exit("the signature is not valid")
shutil.copy(os.path.join(HERE, "..", "LICENSE"), os.path.join(TOP, "LICENSE"))
shutil.copy(os.path.join(HERE, "macos", "install.sh"), os.path.join(TOP, "install.sh"))
os.chmod(os.path.join(TOP, "install.sh"), 0o755)
with open(os.path.join(HERE, "macos", "安装说明.txt"), encoding="utf-8") as f:
    text = f.read().replace("@VERSION@", version).replace("@MACOS@", minos)
with open(os.path.join(TOP, "安装说明.txt"), "w", encoding="utf-8") as f:
    f.write(text)


def zipdir(src, path):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        base = os.path.dirname(src)
        for root, dirs, files in os.walk(src):
            dirs.sort()
            zi = zipfile.ZipInfo(os.path.relpath(root, base) + "/", NOW)
            zi.external_attr = (0o40755 << 16) | 0x10
            z.writestr(zi, b"")
            for fn in sorted(files):
                full = os.path.join(root, fn)
                zi = zipfile.ZipInfo(os.path.relpath(full, base), NOW)
                zi.external_attr = (stat.S_IFREG | (0o755 if os.stat(full).st_mode & 0o111 else 0o644)) << 16
                zi.compress_type = zipfile.ZIP_DEFLATED
                with open(full, "rb") as f:
                    z.writestr(zi, f.read())


out = TOP + ".zip"
if os.path.exists(out):
    os.remove(out)
zipdir(TOP, out)
print("wrote %s, %d bytes; macOS %s or later" % (out, os.path.getsize(out), minos))

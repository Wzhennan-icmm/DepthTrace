#!/usr/bin/env python3
"""Draw the DepthTrace app icon and write icon PNGs plus a macOS .icns."""
import io, math, os, random, struct, sys
from PIL import Image, ImageDraw, ImageFilter

out = sys.argv[1] if len(sys.argv) > 1 else "icons"
os.makedirs(out, exist_ok=True)
S = 2048  # supersampled canvas
img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
inset, rad = int(S * 0.098), int(S * 0.18)
box = (inset, inset, S - inset, S - inset)
# soft shadow
sh = Image.new("RGBA", (S, S), (0, 0, 0, 0))
ImageDraw.Draw(sh).rounded_rectangle((box[0], box[1] + 24, box[2], box[3] + 24), rad, fill=(0, 0, 0, 90))
img.alpha_composite(sh.filter(ImageFilter.GaussianBlur(28)))
# vertical gradient squircle
grad = Image.new("RGBA", (S, S))
top, bot = (64, 150, 245), (22, 86, 190)
gd = ImageDraw.Draw(grad)
for y in range(S):
    t = y / S
    gd.line([(0, y), (S, y)], fill=tuple(int(top[i] * (1 - t) + bot[i] * t) for i in range(3)) + (255,))
mask = Image.new("L", (S, S), 0)
ImageDraw.Draw(mask).rounded_rectangle(box, rad, fill=255)
img.paste(grad, (0, 0), mask)
layer = Image.new("RGBA", (S, S), (0, 0, 0, 0))  # chart drawn separately, then composited
d = ImageDraw.Draw(layer)
# faint grid lines
x0, x1 = box[0] + int(S * 0.09), box[2] - int(S * 0.09)
base = box[3] - int(S * 0.17)
for k in range(1, 4):
    y = base - k * int(S * 0.13)
    d.line([(x0, y), (x1, y)], fill=(255, 255, 255, 46), width=int(S * 0.006))
# coverage profile: noisy plateau with a deletion dip and a duplication bump
random.seed(4)
pts, n = [], 120
for i in range(n + 1):
    t = i / n
    v = 0.42 + 0.05 * math.sin(t * 19) + random.uniform(-0.035, 0.035)
    if 0.28 < t < 0.40:
        v *= 0.18
    if 0.62 < t < 0.78:
        v *= 1.62
    pts.append((x0 + (x1 - x0) * t, base - v * (base - box[1] - S * 0.10)))
poly = [(x0, base)] + pts + [(x1, base)]
d.polygon(poly, fill=(255, 255, 255, 235))
d.line(pts, fill=(255, 255, 255, 255), width=int(S * 0.012), joint="curve")
d.line([(x0, base), (x1, base)], fill=(205, 228, 255, 255), width=int(S * 0.014))
img.alpha_composite(layer)
icon = img.resize((1024, 1024), Image.LANCZOS)
icon.save(os.path.join(out, "depthtrace_1024.png"))
for s in (16, 32, 48, 64, 128, 256, 512):
    icon.resize((s, s), Image.LANCZOS).save(os.path.join(out, "depthtrace_%d.png" % s))
# macOS .icns (PNG-encoded entries)
def png(sz):
    b = io.BytesIO(); icon.resize((sz, sz), Image.LANCZOS).save(b, "PNG"); return b.getvalue()
entries = [(b"icp4", 16), (b"icp5", 32), (b"icp6", 64), (b"ic07", 128), (b"ic08", 256), (b"ic09", 512), (b"ic10", 1024),
           (b"ic11", 32), (b"ic12", 64), (b"ic13", 256), (b"ic14", 512)]
body = b"".join(t + struct.pack(">I", len(p) + 8) + p for t, p in ((t, png(s)) for t, s in entries))
with open(os.path.join(out, "depthtrace.icns"), "wb") as f:
    f.write(b"icns" + struct.pack(">I", len(body) + 8) + body)
print("icons written to", out)

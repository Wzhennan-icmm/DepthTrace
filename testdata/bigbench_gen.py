import struct, zlib, random, sys, os
import numpy as np
from multiprocessing import Pool
random.seed(7); np.random.seed(7)
L = 20_000_000; DEPTH = 30; RL = 150
n = DEPTH * L // RL
pos = np.sort(np.random.randint(0, L - 400, size=n))
qual_choices = np.array([2, 12, 23, 37, 37, 37, 37, 37, 37, 37], dtype=np.uint8)
quals = qual_choices[np.random.randint(0, 10, size=(4096, RL))]
seqs = np.random.randint(0, 256, size=(4096, (RL + 1) // 2), dtype=np.uint8)
mapqs = np.random.choice([60] * 18 + [0, 23], size=n).astype(np.uint8)
hdr_text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:%d\n@RG\tID:L1\tSM:BENCH30X\n" % L
out = bytearray(b"BAM\x01" + struct.pack("<i", len(hdr_text)) + hdr_text + struct.pack("<i", 1) + struct.pack("<i", 5) + b"chr1\x00" + struct.pack("<i", L))
cig = struct.pack("<I", RL << 4)
def reg2bin(b, e):
    e -= 1
    for s, t in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if b >> s == e >> s: return t + (b >> s)
    return 0
for i in range(n):
    p = int(pos[i])
    name = b"A00123:45:HXXYYDSX3:1:%d:%d:%d\x00" % (1101 + (i % 300), (i * 7919) % 32000, (i * 104729) % 32000)
    md = b"MDZ%d%s%d\x00" % (i % 140 + 3, b"ACGT"[i % 4:i % 4 + 1], RL - (i % 140 + 3) - 1)
    tags = b"NMC\x01" + md + b"ASC" + bytes([RL - 6]) + b"XSC\x00RGZL1\x00"
    k = i & 4095
    core = struct.pack("<iiBBHHHiiii", 0, p, len(name), int(mapqs[i]), reg2bin(p, p + RL), 1, 99 if i & 1 else 147, RL, 0, p + 200, 350 if i & 1 else -350)
    rec = core + name + cig + seqs[k].tobytes() + quals[k].tobytes() + tags
    out += struct.pack("<i", len(rec)) + rec
raw = bytes(out)
print("records", n, "uncompressed MB", len(raw) / 1e6, flush=True)
def comp(i):
    d = raw[i:i + 65280]
    c = zlib.compressobj(6, zlib.DEFLATED, -15); cd = c.compress(d) + c.flush()
    return struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(cd) + 25) + cd + struct.pack("<II", zlib.crc32(d) & 0xffffffff, len(d))
with Pool(2) as pl:
    blocks = pl.map(comp, range(0, len(raw), 65280), chunksize=64)
with open(sys.argv[1], "wb") as f:
    for b in blocks: f.write(b)
    f.write(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
print("BAM MB", os.path.getsize(sys.argv[1]) / 1e6)

#!/usr/bin/env python3
"""Ad-hoc code signatures for macOS binaries and app bundles, made anywhere.

usage: macsign.py sign FILE IDENTIFIER      a command-line program
       macsign.py sign-app NAME.app         a bundle: seals its resources, signs its program
       macsign.py verify PATH [...]         check every hash of files or bundles

The Go linker signs only the arm64 half of a program, and what it writes does
not cover the resources of a bundle. Such an app counts as damaged as soon as
it comes from the internet. This script does what `codesign --force --sign -`
does on a Mac: every architecture gets a CodeDirectory (SHA-256 of each 4 KiB
page, of Info.plist, the requirements and the resource seal), an empty
requirement set and an empty CMS slot; a bundle also gets
Contents/_CodeSignature/CodeResources.

An ad-hoc signature has no certificate behind it: it makes the program valid,
not trusted. Programs downloaded with a browser still need the user's consent
once, unless they are signed with a Developer ID and notarized
(packaging/sign_and_notarize.sh, on a Mac).

Format: XNU osfmt/kern/cs_blobs.h, Apple's Security framework (codedirectory.h),
Apple TN3126 "Inside Code Signing: Hashes".
"""
import hashlib
import os
import plistlib
import re
import struct
import sys

PAGE = 4096
FAT, MACHO64 = 0xCAFEBABE, 0xFEEDFACF
LC_SEGMENT_64, LC_CODE_SIGNATURE = 0x19, 0x1D
CPU = {0x01000007: "x86_64", 0x0100000C: "arm64"}
ADHOC, RUNTIME = 0x2, 0x10000

# what codesign seals in a bundle by default
RULES = {
    "^Resources/": True,
    "^Resources/.*\\.lproj/": {"optional": True, "weight": 1000.0},
    "^Resources/.*\\.lproj/locversion.plist$": {"omit": True, "weight": 1100.0},
    "^Resources/Base\\.lproj/": {"weight": 1010.0},
    "^version.plist$": True,
}
RULES2 = {
    ".*\\.dSYM($|/)": {"weight": 11.0},
    "^(.*/)?\\.DS_Store$": {"omit": True, "weight": 2000.0},
    "^(Frameworks|SharedFrameworks|PlugIns|Plug-ins|XPCServices|Helpers|MacOS|Library/(Automator|Spotlight|LoginItems))/": {"nested": True, "weight": 10.0},
    "^.*": True,
    "^Info\\.plist$": {"omit": True, "weight": 20.0},
    "^PkgInfo$": {"omit": True, "weight": 20.0},
    "^Resources/": {"weight": 20.0},
    "^Resources/.*\\.lproj/": {"optional": True, "weight": 1000.0},
    "^Resources/.*\\.lproj/locversion.plist$": {"omit": True, "weight": 1100.0},
    "^Resources/Base\\.lproj/": {"weight": 1010.0},
    "^[^/]+$": {"nested": True, "weight": 10.0},
    "^embedded\\.provisionprofile$": {"weight": 20.0},
    "^version\\.plist$": {"weight": 20.0},
}


def sha256(b):
    return hashlib.sha256(b).digest()


def slices(raw):
    """[(cpu, subtype, bytes, align)] of a thin or universal file."""
    if struct.unpack_from(">I", raw)[0] == FAT:
        out = []
        for i in range(struct.unpack_from(">I", raw, 4)[0]):
            cpu, sub, off, size, align = struct.unpack_from(">IIIII", raw, 8 + 20 * i)
            out.append((cpu, sub, raw[off:off + size], align))
        return out
    magic, cpu, sub = struct.unpack_from("<III", raw)
    if magic != MACHO64:
        raise ValueError("not a 64-bit Mach-O file")
    return [(cpu, sub, raw, 14)]


def join(parts):
    """One file of the slices; several become a universal file."""
    if len(parts) == 1:
        return parts[0][2]
    head, body, pos = struct.pack(">II", FAT, len(parts)), b"", 0
    pos = 8 + 20 * len(parts)
    for cpu, sub, data, align in parts:
        off = (pos + (1 << align) - 1) >> align << align
        head += struct.pack(">IIIII", cpu, sub, off, len(data), align)
        body += b"\0" * (off - pos) + data
        pos = off + len(data)
    return head + body


def commands(m):
    n, size = struct.unpack_from("<II", m, 16)
    off = 32
    for _ in range(n):
        cmd, sz = struct.unpack_from("<II", m, off)
        yield cmd, off, sz
        off += sz


def segments(m):
    for cmd, off, _ in commands(m):
        if cmd == LC_SEGMENT_64:
            name = m[off + 8:off + 24].rstrip(b"\0").decode()
            vmaddr, vmsize, fileoff, filesize = struct.unpack_from("<QQQQ", m, off + 24)
            yield name, off, vmaddr, vmsize, fileoff, filesize


def blob(magic, body):
    return struct.pack(">II", magic, 8 + len(body)) + body


REQUIREMENTS = blob(0xFADE0C01, struct.pack(">I", 0))
EMPTY_CMS = blob(0xFADE0B01, b"")


def code_directory(m, limit, ident, special, flags):
    """special: {slot number: hash}, e.g. 1 Info.plist, 2 requirements, 3 resources."""
    text = next((s for s in segments(m) if s[0] == "__TEXT"))
    nspecial, ncode = max(special), (limit + PAGE - 1) // PAGE
    name = ident.encode() + b"\0"
    ident_off = 88
    hash_off = ident_off + len(name) + 32 * nspecial
    head = struct.pack(">IIIIIII", 0x20400, flags, hash_off, ident_off, nspecial, ncode, limit)
    head += struct.pack(">BBBBI", 32, 2, 0, 12, 0)  # SHA-256, 4 KiB pages
    head += struct.pack(">IIIQ", 0, 0, 0, 0)  # scatter, team, spare, 64-bit limit
    head += struct.pack(">QQQ", text[4], text[5], 1)  # __TEXT of the main program
    hashes = b"".join(special.get(i, b"\0" * 32) for i in range(nspecial, 0, -1))
    hashes += b"".join(sha256(m[i:min(i + PAGE, limit)]) for i in range(0, limit, PAGE))
    return blob(0xFADE0C02, head + name + hashes)


def sign_slice(m, ident, special, flags=ADHOC):
    """m with a new ad-hoc signature at its end."""
    m = bytearray(m)
    cpu = struct.unpack_from("<I", m, 4)[0]
    old = next(((off, struct.unpack_from("<II", m, off + 8)) for cmd, off, _ in commands(m) if cmd == LC_CODE_SIGNATURE), None)
    if old:
        cmd_off, (sig_off, _) = old
        del m[sig_off:]
    else:
        n, size = struct.unpack_from("<II", m, 16)
        cmd_off = 32 + size
        first = min(struct.unpack_from("<I", m, off + 72 + 80 * k + 48)[0]
                    for name, off, *_ in segments(m) for k in range(struct.unpack_from("<I", m, off + 64)[0])
                    if struct.unpack_from("<I", m, off + 72 + 80 * k + 48)[0] > 0)
        if cmd_off + 16 > first:
            raise ValueError("no room for the signature's load command")
        struct.pack_into("<II", m, 16, n + 1, size + 16)
        struct.pack_into("<II", m, cmd_off, LC_CODE_SIGNATURE, 16)
    m += b"\0" * (-len(m) % 16)
    limit = len(m)
    special = dict(special)
    special[2] = sha256(REQUIREMENTS)

    def superblob(cd):
        parts = [(0, cd), (2, REQUIREMENTS), (0x10000, EMPTY_CMS)]
        off, index, body = 12 + 8 * len(parts), b"", b""
        for typ, b in parts:
            index += struct.pack(">II", typ, off + len(body))
            body += b
        return blob(0xFADE0CC0, struct.pack(">I", len(parts)) + index + body)

    # the load commands are hashed too: fix the size first
    size = len(superblob(code_directory(m, limit, ident, special, flags)))
    size += -size % 16
    struct.pack_into("<II", m, cmd_off + 8, limit, size)
    for name, off, _, _, fileoff, _ in segments(m):
        if name == "__LINKEDIT":
            page = 0x4000 if cpu == 0x0100000C else 0x1000
            filesize = limit + size - fileoff
            struct.pack_into("<Q", m, off + 32, (filesize + page - 1) // page * page)
            struct.pack_into("<Q", m, off + 48, filesize)
    sig = superblob(code_directory(m, limit, ident, special, flags))
    return bytes(m) + sig + b"\0" * (size - len(sig))


def sign_file(path, ident, special=None, flags=ADHOC):
    parts = [(cpu, sub, sign_slice(d, ident, special or {}, flags), align) for cpu, sub, d, align in slices(open(path, "rb").read())]
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        f.write(join(parts))
    os.chmod(tmp, 0o755)
    os.replace(tmp, path)


def seal(app):
    """The contents of CodeResources."""
    root = os.path.join(app, "Contents")
    info = plistlib.load(open(os.path.join(root, "Info.plist"), "rb"))
    main = "MacOS/" + info["CFBundleExecutable"]

    def rule(rules, rel):
        best, weight = None, -1.0
        for pat, r in rules.items():
            if re.search(pat, rel):
                w = 1.0 if r is True else r.get("weight", 1.0)
                if w > weight:
                    best, weight = r, w
        return best

    files, files2 = {}, {}
    for d, dirs, names in os.walk(root):
        dirs.sort()
        for n in sorted(names):
            p = os.path.join(d, n)
            rel = os.path.relpath(p, root).replace(os.sep, "/")
            if rel == main or rel.startswith("_CodeSignature/") or rel == "CodeResources":
                continue
            data = open(p, "rb").read()
            r = rule(RULES, rel)
            if r is not None and not (r is not True and r.get("omit")):
                files[rel] = hashlib.sha1(data).digest()
            r = rule(RULES2, rel)
            if r is None or (r is not True and r.get("omit")):
                continue
            if r is not True and r.get("nested"):
                raise ValueError("nested code is not supported: " + rel)
            files2[rel] = {"hash2": sha256(data)}
    return plistlib.dumps({"files": files, "files2": files2, "rules": RULES, "rules2": RULES2}, sort_keys=True)


def sign_app(app, flags=ADHOC):
    root = os.path.join(app, "Contents")
    raw = open(os.path.join(root, "Info.plist"), "rb").read()
    info = plistlib.loads(raw)
    res = seal(app)
    os.makedirs(os.path.join(root, "_CodeSignature"), exist_ok=True)
    with open(os.path.join(root, "_CodeSignature", "CodeResources"), "wb") as f:
        f.write(res)
    sign_file(os.path.join(root, "MacOS", info["CFBundleExecutable"]), info["CFBundleIdentifier"], {1: sha256(raw), 3: sha256(res)}, flags)


def verify_slice(m, special=None):
    """A list of what is wrong, and a description."""
    bad = []
    sig = next((struct.unpack_from("<II", m, off + 8) for cmd, off, _ in commands(m) if cmd == LC_CODE_SIGNATURE), None)
    if not sig:
        return ["not signed"], ""
    q = m[sig[0]:sig[0] + sig[1]]
    if sig[0] + sig[1] != len(m):
        bad.append("the signature is not at the end of the file")
    for name, _, _, vmsize, fileoff, filesize in segments(m):
        if fileoff + filesize > len(m) or filesize > vmsize and name != "__PAGEZERO":
            bad.append(name + " exceeds the file")
        if name == "__LINKEDIT" and fileoff + filesize != len(m):
            bad.append("__LINKEDIT does not end with the file")
    magic, length, count = struct.unpack_from(">III", q)
    if magic != 0xFADE0CC0 or length > len(q):
        return bad + ["no signature superblob"], ""
    blobs = {}
    for i in range(count):
        typ, off = struct.unpack_from(">II", q, 12 + 8 * i)
        blobs[typ] = q[off:off + struct.unpack_from(">I", q, off + 4)[0]]
    cd = blobs[0]
    ver, flags, hoff, ioff, nspecial, ncode, limit = struct.unpack_from(">IIIIIII", cd, 8)
    hsize, htype, _, pshift = cd[36:40]
    ident = cd[ioff:cd.index(b"\0", ioff)].decode()
    if (hsize, htype) != (32, 2) or limit != sig[0]:
        bad.append("unexpected hash type or limit")
    page = 1 << pshift
    if ncode != (limit + page - 1) // page:
        bad.append("number of pages")
    n = sum(sha256(m[k * page:min((k + 1) * page, limit)]) != cd[hoff + 32 * k:hoff + 32 * k + 32] for k in range(ncode))
    if n:
        bad.append("%d of %d page hashes differ" % (n, ncode))
    want = dict(special or {})
    if 2 in blobs:
        want[2] = sha256(blobs[2])
    for slot, h in want.items():
        if slot > nspecial or cd[hoff - 32 * slot:hoff - 32 * slot + 32] != h:
            bad.append("special slot -%d" % slot)
    return bad, "identifier %s, flags %#x, %d pages, special slots %d" % (ident, flags, ncode, nspecial)


def verify(path):
    special, target, bad = {}, path, []
    if os.path.isdir(path):
        root = os.path.join(path, "Contents")
        raw = open(os.path.join(root, "Info.plist"), "rb").read()
        target = os.path.join(root, "MacOS", plistlib.loads(raw)["CFBundleExecutable"])
        try:
            res = open(os.path.join(root, "_CodeSignature", "CodeResources"), "rb").read()
            special = {1: sha256(raw), 3: sha256(res)}
            if plistlib.loads(res)["files2"] != plistlib.loads(seal(path))["files2"]:
                bad.append("sealed resources differ")
        except FileNotFoundError:
            bad.append("no sealed resources")
    for cpu, _, m, _ in slices(open(target, "rb").read()):
        b, what = verify_slice(m, special)
        bad += [CPU.get(cpu, hex(cpu)) + ": " + x for x in b]
        print("%s %s: %s%s" % (path, CPU.get(cpu, hex(cpu)), what, "" if not b else " — " + "; ".join(b)))
    for x in bad:
        print("INVALID %s: %s" % (path, x))
    return not bad


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == "sign":
        sign_file(a[1], a[2])
    elif len(a) == 2 and a[0] == "sign-app":
        sign_app(a[1])
    elif len(a) >= 2 and a[0] == "verify":
        sys.exit(0 if all([verify(p) for p in a[1:]]) else 1)
    else:
        sys.exit(__doc__)

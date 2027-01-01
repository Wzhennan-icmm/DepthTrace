package main

import (
	"bytes"
	"math"
)

// Alignment-quality filters (Filter.Unique, Primary, MinIdent, MinLen).
//
//   - Unique: the alignment is the read's only best placement. Secondary
//     alignments and MAPQ 0 are dropped, and so are reads that the aligner
//     marks as multi-mapped: NH > 1 (STAR, HISAT2, TopHat), XS >= AS with an
//     integer XS (Bowtie2, BWA; XS:A is a strand tag and is ignored), X0 > 1
//     or XT:A:R (bwa aln).
//   - Primary: one (best) alignment per read; secondary 0x100 and
//     supplementary 0x800 records are dropped.
//   - MinIdent: gap-compressed identity matches/(matches+mismatches+indel
//     events), i.e. 1 - minimap2's de:f. Mismatches come from NM (minus the
//     inserted and deleted bases), from X operations when the CIGAR has no M,
//     or from de:f. Reads where none of these is available are counted
//     (Segment.NoIdent) and kept, or dropped with Filter.NoIdentDrop.
//   - MinLen: aligned read bases, M/I/=/X (clipping excluded).

// normalize accepts an identity given in percent and clamps bad values.
func (f *Filter) normalize() {
	if f.MinIdent > 1 {
		f.MinIdent /= 100
	}
	if !(f.MinIdent > 0) { // also NaN
		f.MinIdent = 0
	}
	f.MinIdent = min(f.MinIdent, 1)
	f.MinLen = max(f.MinLen, 0)
	f.MinMapQ = max(f.MinMapQ, 0)
	f.OverlapFirst = f.OverlapFirst && f.NoOverlap
}

// needQual reports whether records must be inspected beyond flag and MAPQ.
func (f *Filter) needQual() bool { return f.Unique || f.MinIdent > 0 || f.MinLen > 0 }

// flagsAndMapQ returns the effective flag masks and minimum MAPQ.
func (f *Filter) flagsAndMapQ() (excl, incl uint16, minQ int) {
	excl, incl, minQ = f.Excl, f.Incl, f.MinMapQ
	if f.Primary {
		excl |= fSecondary | fSupp
	}
	if f.Unique {
		excl |= fSecondary
		minQ = max(minQ, 1)
	}
	return
}

// auxData returns the optional fields of a BAM record.
func auxData(rec []byte) []byte {
	lname := int(rec[8])
	ncig := int(le16(rec[12:]))
	lseq := int(int32(le32(rec[16:])))
	off := 32 + lname + 4*ncig + (lseq+1)/2 + lseq
	if lseq < 0 || off > len(rec) {
		return nil
	}
	return rec[off:]
}

// auxNext splits the first tag off an aux block: tag name, type, value bytes
// and the rest. ok is false at the end or on malformed data.
func auxNext(a []byte) (t0, t1, typ byte, v, rest []byte, ok bool) {
	if len(a) < 3 {
		return
	}
	t0, t1, typ = a[0], a[1], a[2]
	a = a[3:]
	var sz int
	switch typ {
	case 'A', 'c', 'C':
		sz = 1
	case 's', 'S':
		sz = 2
	case 'i', 'I', 'f':
		sz = 4
	case 'Z', 'H':
		i := bytes.IndexByte(a, 0)
		if i < 0 {
			return
		}
		sz = i + 1
	case 'B':
		if len(a) < 5 {
			return
		}
		var esz int64
		switch a[0] {
		case 'c', 'C':
			esz = 1
		case 's', 'S':
			esz = 2
		case 'i', 'I', 'f':
			esz = 4
		default:
			return
		}
		n := 5 + int64(le32(a[1:]))*esz
		if n > int64(len(a)) {
			return
		}
		sz = int(n)
	default:
		return
	}
	if sz > len(a) {
		return
	}
	return t0, t1, typ, a[:sz], a[sz:], true
}

// auxString returns the value of a Z (string) tag without its NUL.
func auxString(a []byte, c0, c1 byte) ([]byte, bool) {
	for {
		t0, t1, typ, v, rest, ok := auxNext(a)
		if !ok {
			return nil, false
		}
		if t0 == c0 && t1 == c1 && typ == 'Z' {
			return v[:len(v)-1], true
		}
		a = rest
	}
}

// auxIntTag returns the value of an integer tag of any integer type.
func auxIntTag(a []byte, c0, c1 byte) (int64, bool) {
	for {
		t0, t1, typ, v, rest, ok := auxNext(a)
		if !ok {
			return 0, false
		}
		if t0 == c0 && t1 == c1 {
			return auxInt(typ, v)
		}
		a = rest
	}
}

type qualTags struct {
	nh, as, xs, x0, nm                int64
	hasNH, hasAS, hasXS, hasX0, hasNM bool
	xt                                byte
	de                                float32
	hasDe                             bool
}

// auxInt decodes an integer tag of any BAM integer type.
func auxInt(typ byte, v []byte) (int64, bool) {
	switch typ {
	case 'c':
		return int64(int8(v[0])), true
	case 'C':
		return int64(v[0]), true
	case 's':
		return int64(int16(le16(v))), true
	case 'S':
		return int64(le16(v)), true
	case 'i':
		return int64(int32(le32(v))), true
	case 'I':
		return int64(le32(v)), true
	}
	return 0, false
}

// readQualTags collects the tags used by the quality filters. Malformed
// data ends the scan; what was read so far is kept.
func readQualTags(a []byte) (q qualTags) {
	for len(a) >= 3 {
		t0, t1, typ := a[0], a[1], a[2]
		a = a[3:]
		var sz int
		switch typ {
		case 'A', 'c', 'C':
			sz = 1
		case 's', 'S':
			sz = 2
		case 'i', 'I', 'f':
			sz = 4
		case 'Z', 'H':
			i := bytes.IndexByte(a, 0)
			if i < 0 {
				return
			}
			sz = i + 1
		case 'B':
			if len(a) < 5 {
				return
			}
			var esz int64
			switch a[0] {
			case 'c', 'C':
				esz = 1
			case 's', 'S':
				esz = 2
			case 'i', 'I', 'f':
				esz = 4
			default:
				return
			}
			n := 5 + int64(le32(a[1:]))*esz
			if n > int64(len(a)) {
				return
			}
			sz = int(n)
		default:
			return
		}
		if sz > len(a) {
			return
		}
		v := a[:sz]
		switch uint16(t0)<<8 | uint16(t1) {
		case 'N'<<8 | 'H':
			q.nh, q.hasNH = auxInt(typ, v)
		case 'N'<<8 | 'M':
			q.nm, q.hasNM = auxInt(typ, v)
		case 'A'<<8 | 'S':
			q.as, q.hasAS = auxInt(typ, v)
		case 'X'<<8 | 'S':
			q.xs, q.hasXS = auxInt(typ, v)
		case 'X'<<8 | '0':
			q.x0, q.hasX0 = auxInt(typ, v)
		case 'X'<<8 | 'T':
			if typ == 'A' {
				q.xt = v[0]
			}
		case 'd'<<8 | 'e':
			if typ == 'f' {
				q.de, q.hasDe = math.Float32frombits(le32(v)), true
			}
		}
		a = a[sz:]
	}
	return
}

// uniqueTags is false when the aligner marks the read as multi-mapped.
func uniqueTags(q *qualTags) bool {
	switch {
	case q.hasNH && q.nh > 1:
		return false
	case q.hasAS && q.hasXS && q.xs >= q.as:
		return false
	case q.hasX0 && q.x0 > 1:
		return false
	case q.xt == 'R':
		return false
	}
	return true
}

type cigStats struct {
	aln  int64 // M, =, X bases
	ins  int64 // I bases
	del  int64 // D bases
	gaps int64 // I and D operations
	diff int64 // X bases
	hasM bool
}

func cigarStats(cig []byte) (s cigStats) {
	for i := 0; i+4 <= len(cig); i += 4 {
		c := le32(cig[i:])
		l := int64(c >> 4)
		if l == 0 {
			continue
		}
		switch c & 15 {
		case cMatch:
			s.aln += l
			s.hasM = true
		case cEqual:
			s.aln += l
		case cDiff:
			s.aln += l
			s.diff += l
		case cIns:
			s.ins += l
			s.gaps++
		case cDel:
			s.del += l
			s.gaps++
		}
	}
	return
}

// identity returns the gap-compressed identity and whether it is known.
func identity(cs *cigStats, q *qualTags) (float64, bool) {
	var mism int64
	switch {
	case q.hasNM:
		mism = q.nm - cs.ins - cs.del
	case !cs.hasM:
		mism = cs.diff
	case q.hasDe:
		return 1 - float64(q.de), true
	default:
		return 0, false
	}
	mism = min(max(mism, 0), cs.aln)
	den := cs.aln + cs.gaps
	if den <= 0 {
		return 0, true
	}
	return float64(cs.aln-mism) / float64(den), true
}

// deTolerance: identities derived from the de tag (a 32-bit float, so 0.05
// is stored as 0.0500000007) pass a threshold they miss by at most this
// much. Identities from NM or =/X are exact ratios and compared exactly.
const deTolerance = 1e-6

// identityFails applies the identity threshold: unknown when the identity
// cannot be computed, fail when it is below minID (inclusive threshold).
func identityFails(cs *cigStats, q *qualTags, minID float64) (fail, unknown bool) {
	id, ok := identity(cs, q)
	if !ok {
		return false, true
	}
	if !q.hasNM && cs.hasM && q.hasDe {
		return id < minID-deTolerance, false
	}
	return id < minID, false
}

// qualPass applies the tag/CIGAR based filters to a record that already
// passed the flag and MAPQ filters. unknown is set when MinIdent is active
// and the identity cannot be determined (kept unless NoIdentDrop).
func qualPass(rec, cig []byte, f *Filter) (pass, unknown bool) {
	var cs cigStats
	if f.MinLen > 0 || f.MinIdent > 0 {
		cs = cigarStats(cig)
		if f.MinLen > 0 && cs.aln+cs.ins < int64(f.MinLen) {
			return false, false
		}
	}
	if !f.Unique && !(f.MinIdent > 0) {
		return true, false
	}
	q := readQualTags(auxData(rec))
	if f.Unique && !uniqueTags(&q) {
		return false, false
	}
	if f.MinIdent > 0 {
		fail, unknown := identityFails(&cs, &q, f.MinIdent)
		if unknown {
			return !f.NoIdentDrop, true
		}
		if fail {
			return false, false
		}
	}
	return true, false
}

// recQual returns the base qualities of a record, or nil when the record
// has none (QUAL "*", stored as 0xff, or no sequence).
func recQual(rec []byte) []byte {
	lname, ncig, lseq := int(rec[8]), int(le16(rec[12:])), int(le32(rec[16:]))
	if lseq <= 0 {
		return nil
	}
	off := 32 + lname + 4*ncig + (lseq+1)/2
	if off+lseq > len(rec) {
		return nil
	}
	q := rec[off : off+lseq]
	if q[0] == 0xff {
		return nil
	}
	return q
}

// appendBlocks appends the reference blocks a record contributes to depth:
// M/=/X bases whose quality is at least minBQ (all of them when qual is nil
// or minBQ <= 0) and, with countDel, D operations. It also returns the end
// of the alignment on the reference.
func appendBlocks(dst []span, pos int64, cig []byte, countDel bool, qual []byte, minBQ int) ([]span, int64) {
	if qual == nil || minBQ <= 0 {
		return refBlocks(dst, pos, cig, countDel)
	}
	x, q := pos, 0
	for i := 0; i+4 <= len(cig); i += 4 {
		cv := le32(cig[i:])
		l := int(cv >> 4)
		switch cv & 15 {
		case cMatch, cEqual, cDiff:
			run := -1
			for k := 0; k < l; k++ {
				ok := q+k < len(qual) && int(qual[q+k]) >= minBQ
				if ok && run < 0 {
					run = k
				} else if !ok && run >= 0 {
					dst = pushSpan(dst, x+int64(run), x+int64(k))
					run = -1
				}
			}
			if run >= 0 {
				dst = pushSpan(dst, x+int64(run), x+int64(l))
			}
			x += int64(l)
			q += l
		case cDel:
			if countDel {
				dst = pushSpan(dst, x, x+int64(l))
			}
			x += int64(l)
		case cRefSkip:
			x += int64(l)
		case cIns, cSoft:
			q += l
		}
	}
	return dst, x
}

func pushSpan(dst []span, s, e int64) []span {
	if s == e {
		return dst
	}
	if k := len(dst) - 1; k >= 0 && dst[k].e == s {
		dst[k].e = e
		return dst
	}
	return append(dst, span{s, e})
}

package main

// Content identity of inputs and records, independent of the BGZF layout.

import (
	"crypto/sha256"
	"encoding/binary"
	"encoding/hex"
	"slices"
	"strconv"
)

const seqLetters = "=ACMGRSVTWYHKDBN"

// appendSAMFields appends the 11 mandatory SAM fields of a record, joined
// by tabs, as `samtools view` prints them (1-based POS and PNEXT, "=" for
// RNEXT on the same reference, the full CIGAR even when stored in a CG tag).
func appendSAMFields(b, rec, cig []byte, refs []Ref) []byte {
	ref := func(id int32) string {
		if id < 0 || int(id) >= len(refs) {
			return "*"
		}
		return refs[id].Name
	}
	lname, ncig, lseq := int(rec[8]), int(le16(rec[12:])), int(le32(rec[16:]))
	rid, nid := int32(le32(rec)), int32(le32(rec[20:]))
	b = append(b, rec[32:32+lname-1]...)
	b = append(b, '\t')
	b = strconv.AppendUint(b, uint64(le16(rec[14:])), 10)
	b = append(b, '\t')
	b = append(b, ref(rid)...)
	b = append(b, '\t')
	b = strconv.AppendInt(b, int64(int32(le32(rec[4:])))+1, 10)
	b = append(b, '\t')
	b = strconv.AppendUint(b, uint64(rec[9]), 10)
	b = append(b, '\t')
	b = appendCigar(b, cig)
	b = append(b, '\t')
	switch {
	case nid < 0:
		b = append(b, '*')
	case nid == rid:
		b = append(b, '=')
	default:
		b = append(b, ref(nid)...)
	}
	b = append(b, '\t')
	b = strconv.AppendInt(b, int64(int32(le32(rec[24:])))+1, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, int64(int32(le32(rec[28:]))), 10)
	b = append(b, '\t')
	off := 32 + lname + 4*ncig
	if lseq <= 0 || off+(lseq+1)/2+lseq > len(rec) {
		return append(b, "*\t*"...)
	}
	b = slices.Grow(b, 2*lseq+16)
	for _, c := range rec[off : off+lseq/2] {
		b = append(b, seqLetters[c>>4], seqLetters[c&15])
	}
	if lseq&1 != 0 {
		b = append(b, seqLetters[rec[off+lseq/2]>>4])
	}
	b = append(b, '\t')
	q := rec[off+(lseq+1)/2 : off+(lseq+1)/2+lseq]
	if q[0] == 0xff {
		return append(b, '*')
	}
	for ; len(q) >= 8; q = q[8:] { // + 33, byte by byte
		const low = 0x7f7f7f7f_7f7f7f7f
		x := le64(q)
		b = binary.LittleEndian.AppendUint64(b, (x&low+0x21212121_21212121)^x&^low)
	}
	for _, v := range q {
		b = append(b, v+33)
	}
	return b
}

// recordKey identifies a record by its content rather than its place in
// the file: the first 16 hex digits of SHA-256 over its 11 mandatory SAM
// fields joined by tabs. It survives recompression, re-blocking and
// re-indexing (the record_id, a BGZF virtual offset, does not).
func recordKey(buf, rec, cig []byte, refs []Ref) ([]byte, string) {
	buf = appendSAMFields(buf[:0], rec, cig, refs)
	h := sha256.Sum256(buf)
	return buf, hex.EncodeToString(h[:8])
}

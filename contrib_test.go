package main

import (
	"crypto/sha256"
	"encoding/hex"
	"reflect"
	"strings"
	"testing"
)

func sp(v ...int64) []span {
	var out []span
	for i := 0; i+1 < len(v); i += 2 {
		out = append(out, span{v[i], v[i+1]})
	}
	return out
}

func TestSpanAlgebra(t *testing.T) {
	a := sp(0, 10, 20, 30, 40, 50)
	b := sp(5, 25, 45, 60)
	if got := spanSub(nil, a, b); !reflect.DeepEqual(got, sp(0, 5, 25, 30, 40, 45)) {
		t.Errorf("a∖b = %v", got)
	}
	if got := spanAnd(nil, a, b); !reflect.DeepEqual(got, sp(5, 10, 20, 25, 45, 50)) {
		t.Errorf("a∩b = %v", got)
	}
	if got := spanSub(nil, a, nil); !reflect.DeepEqual(got, a) {
		t.Errorf("a∖∅ = %v", got)
	}
	if got := spanSub(nil, sp(0, 10), sp(0, 10)); len(got) != 0 {
		t.Errorf("a∖a = %v", got)
	}
	regs := []Region{{Start: 8, End: 22}, {Start: 48, End: 70}}
	if got := clipTo(nil, a, regs); !reflect.DeepEqual(got, sp(8, 10, 20, 22, 48, 50)) {
		t.Errorf("clip = %v", got)
	}
	if spansMeet(sp(10, 20, 30, 48), regs) != true || spansMeet(sp(22, 48), regs) {
		t.Error("spansMeet")
	}
}

// TestAppendBlocks: base qualities split M/=/X blocks; D is unaffected.
func TestAppendBlocks(t *testing.T) {
	cig := cat(le32b(op(3, 'M')), le32b(op(2, 'D')), le32b(op(1, 'I')), le32b(op(4, 'M')), le32b(op(5, 'N')), le32b(op(2, '=')))
	qual := []byte{30, 5, 30, 9, 30, 30, 5, 30, 30, 30} // 3 M, 1 I, 4 M, 2 =
	got, end := appendBlocks(nil, 100, cig, false, qual, 20)
	// M 100-103 (q 30,5,30), D 103-105, I (q 9), M 105-109 (q 30,30,5,30), N 109-114, = 114-116
	if want := sp(100, 101, 102, 103, 105, 107, 108, 109, 114, 116); !reflect.DeepEqual(got, want) || end != 116 {
		t.Errorf("bq 20: %v end %d", got, end)
	}
	got, _ = appendBlocks(nil, 100, cig, true, qual, 20)
	if want := sp(100, 101, 102, 107, 108, 109, 114, 116); !reflect.DeepEqual(got, want) {
		t.Errorf("bq 20 + D: %v", got)
	}
	got, _ = appendBlocks(nil, 100, cig, false, nil, 20) // no qualities: every base
	if want := sp(100, 103, 105, 109, 114, 116); !reflect.DeepEqual(got, want) {
		t.Errorf("no QUAL: %v", got)
	}
	got, _ = appendBlocks(nil, 100, cig, false, qual, 30) // inclusive threshold
	if want := sp(100, 101, 102, 103, 105, 107, 108, 109, 114, 116); !reflect.DeepEqual(got, want) {
		t.Errorf("bq 30: %v", got)
	}
}

func le32b(v uint32) []byte { return []byte{byte(v), byte(v >> 8), byte(v >> 16), byte(v >> 24)} }

// TestCountingParts: the review's minimal cases, by cause.
func TestCountingParts(t *testing.T) {
	cw := &cmpWorker{}
	// read 2 of a fully overlapping pair; A subtracts the overlap (read 1 eligible), B does not
	cw.blA, cw.blB = sp(100, 200), sp(100, 200)
	cw.ovA, cw.ovB = sp(100, 200), nil
	cw.countingParts(100, le32b(op(100, 'M')), false, false, cntTransfer)
	if len(cw.parts) != 1 || cw.parts[0].sign != -1 || cw.parts[0].cause != cntTransfer || !reflect.DeepEqual(cw.parts[0].sp, sp(100, 200)) {
		t.Errorf("transfer: %+v", cw.parts)
	}
	// D inside the overlap: own D counted under A only, but subtracted there too -> no difference at the D
	cig := cat(le32b(op(50, 'M')), le32b(op(10, 'D')), le32b(op(50, 'M')))
	cw.blA, cw.blB = sp(100, 210), sp(100, 150, 160, 210)
	cw.ovA, cw.ovB = sp(120, 210), sp(120, 150, 160, 210)
	cw.countingParts(100, cig, true, false, cntTransfer)
	if len(cw.parts) != 0 {
		t.Errorf("D in overlap: %+v", cw.parts)
	}
	// D outside the overlap (A counts D, no overlap): count_deletions only
	cw.ovA, cw.ovB = nil, nil
	cw.countingParts(100, cig, true, false, cntTransfer)
	if len(cw.parts) != 1 || cw.parts[0].cause != cntDeletion || !reflect.DeepEqual(cw.parts[0].sp, sp(150, 160)) {
		t.Errorf("D: %+v", cw.parts)
	}
	// D and quality both differ: split by position kind
	cw.blA, cw.blB = sp(100, 210), sp(100, 120, 125, 150, 160, 210) // B: bq removes 120-125, D not counted
	cw.countingParts(100, cig, true, true, cntTransfer)
	causes := map[uint32][]span{}
	for _, p := range cw.parts {
		causes[p.cause] = append(causes[p.cause], p.sp...)
	}
	if !reflect.DeepEqual(causes[cntDeletion], sp(150, 160)) || !reflect.DeepEqual(causes[cntQuality], sp(120, 125)) {
		t.Errorf("D + quality: %+v", causes)
	}
}

func TestRecordKey(t *testing.T) {
	cig := []uint32{op(4, 'M')}
	rec := mkRec(60, 0x10, cig, 4, nil)
	// sequence ACGT, qualities 30 31 32 33
	off := 32 + int(rec[8]) + 4
	rec[off], rec[off+1] = 0x12, 0x48
	copy(rec[off+2:], []byte{30, 31, 32, 33})
	refs := []Ref{{Name: "chr1", Len: 1000}}
	_, key := recordKey(nil, rec, rec[32+int(rec[8]):32+int(rec[8])+4], refs)
	line := "read1\t16\tchr1\t101\t60\t4M\t=\t1\t0\tACGT\t?@AB"
	h := sha256.Sum256([]byte(line))
	if want := hex.EncodeToString(h[:8]); key != want {
		t.Errorf("key %s, want %s (%s)", key, want, line)
	}
	fields := string(appendSAMFields(nil, rec, rec[32+int(rec[8]):32+int(rec[8])+4], refs))
	if fields != line {
		t.Errorf("fields %q", fields)
	}
}

func TestStableHasher(t *testing.T) {
	cols := strings.Split(strings.TrimSpace(strings.TrimPrefix(evidHeader, "#")), "\t")
	row := func(id, mate string) string {
		f := make([]string, len(cols))
		for i, c := range cols {
			switch c {
			case "record_id":
				f[i] = id
			case "mate_record":
				f[i] = mate
			default:
				f[i] = c + "_v"
			}
		}
		return strings.Join(f, "\t") + "\n"
	}
	a, b := newStableHasher(), newStableHasher()
	a.Write([]byte("# A: policy one\n" + evidHeader + row("v:10", "v:5")))
	text := "# A: policy one, recompressed\n" + evidHeader + row("v:99", "v:77")
	b.Write([]byte(text[:13]))
	b.Write([]byte(text[13:])) // split writes
	if a.sum() != b.sum() {
		t.Error("stable digest depends on record_id/mate_record or comments")
	}
	c := newStableHasher()
	c.Write([]byte(evidHeader + strings.Replace(row("v:10", "v:5"), "class_v", "class_w", 1)))
	if c.sum() == a.sum() {
		t.Error("stable digest ignores other columns")
	}
}

package main

import (
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"math/rand"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// A reference compressed with bgzip gives the same bases as the plain file,
// with and without its .gzi index.
func TestBgzipFasta(t *testing.T) {
	rnd := rand.New(rand.NewSource(3))
	var b bytes.Buffer
	for i, n := range []int{300_000, 0, 7, 250_000} {
		b.WriteString([]string{">one a b", ">empty", ">short", ">two"}[i] + "\n")
		for n > 0 {
			k := min(n, 61)
			for j := 0; j < k; j++ {
				b.WriteByte("ACGTacgtN"[rnd.Intn(9)])
			}
			b.WriteByte('\n')
			n -= k
		}
	}
	dir := t.TempDir()
	plain, packed := filepath.Join(dir, "x.fa"), filepath.Join(dir, "x.fa.gz")
	os.WriteFile(plain, b.Bytes(), 0o644)
	var z bytes.Buffer
	w := newBGZFWriter(&z, 2)
	w.Write(b.Bytes())
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	os.WriteFile(packed, z.Bytes(), 0o644)
	gzi := binary.LittleEndian.AppendUint64(nil, 0)
	n, uoff := uint64(0), 0
	for p := 0; ; { // as `bgzip -r` writes it: every block but the first and the empty last
		bsize, _, err := bgzfHeader(z.Bytes()[p:])
		if err != nil {
			t.Fatal(err)
		}
		uoff += int(le32(z.Bytes()[p+bsize-4:]))
		if p += bsize; p >= z.Len() {
			break
		}
		if uoff < b.Len() {
			gzi = binary.LittleEndian.AppendUint64(gzi, uint64(p))
			gzi = binary.LittleEndian.AppendUint64(gzi, uint64(uoff))
			n++
		}
	}
	binary.LittleEndian.PutUint64(gzi, n)
	want, err := OpenFasta(plain)
	if err != nil {
		t.Fatal(err)
	}
	for _, x := range []struct {
		name string
		gzi  []byte
	}{{"no index", nil}, {"index", gzi}, {"index of another file", append(bytes.Clone(gzi[:8]), gzi[24:]...)}, {"wrong index", append(gzi[:24:24], bytes.Repeat([]byte{1}, len(gzi)-24)...)}} {
		os.Remove(packed + ".gzi")
		if x.gzi != nil {
			os.WriteFile(packed+".gzi", x.gzi, 0o644)
		}
		os.Remove(packed + ".fai")
		got, err := OpenFasta(packed)
		if err != nil {
			t.Fatal(x.name, err)
		}
		if got.size != int64(b.Len()) || len(got.seqs) != len(want.seqs) {
			t.Fatalf("%s: %d bytes, %d sequences", x.name, got.size, len(got.seqs))
		}
		for i := 0; i < 400; i++ {
			c := []string{"one", "two", "short", "empty"}[rnd.Intn(4)]
			a := int64(rnd.Intn(300_000))
			e := a + int64(rnd.Intn(1<<uint(rnd.Intn(18))))
			if !bytes.Equal(got.Fetch(c, a, e, nil), want.Fetch(c, a, e, nil)) {
				t.Fatalf("%s: %s:%d-%d differs", x.name, c, a, e)
			}
		}
	}
	var p bytes.Buffer
	g := gzip.NewWriter(&p)
	g.Write(b.Bytes())
	g.Close()
	os.WriteFile(filepath.Join(dir, "g.fa.gz"), p.Bytes(), 0o644)
	if _, err := OpenFasta(filepath.Join(dir, "g.fa.gz")); err == nil || !strings.Contains(err.Error(), "bgzip") {
		t.Error("plain gzip:", err)
	}
	os.WriteFile(filepath.Join(dir, "cut.fa.gz"), z.Bytes()[:z.Len()-40], 0o644)
	if _, err := OpenFasta(filepath.Join(dir, "cut.fa.gz")); err == nil {
		t.Error("a cut file is accepted")
	}
}

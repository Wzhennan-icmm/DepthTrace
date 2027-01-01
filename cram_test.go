package main

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"math/rand"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// samText decodes a whole file into the text of `samtools view`.
func samText(bf *BamFile, need cramNeed) ([]byte, error) {
	var b []byte
	each := func(rec []byte, _, _ uint64) bool {
		cig, _ := recordCigar(rec)
		b = appendSAMFields(b, rec, cig, bf.Refs)
		b = append(appendAux(b, auxData(rec)), '\n')
		return true
	}
	var err error
	if bf.cram != nil {
		err = bf.cramScanAll(context.Background(), bf.FirstVoff, 2, nil, need, each)
	} else {
		err = bf.parallelScan(context.Background(), bf.FirstVoff, 2, nil, each)
	}
	return b, err
}

// cramFixtures returns the files of testdata/cram, with the reference set
// for the test.
func cramFixtures(t *testing.T) []string {
	t.Helper()
	t.Setenv("REF_PATH", "/nonexistent")
	t.Setenv("REF_CACHE", "")
	fa, err := OpenFasta("testdata/cram/ref.fa")
	if err != nil {
		t.Fatal(err)
	}
	inputRef.Store(fa)
	t.Cleanup(func() { inputRef.Store(nil) })
	all, _ := filepath.Glob("testdata/cram/*.cram")
	var files []string
	for _, f := range all {
		switch filepath.Base(f) { // other data, for testdata/test_index.py
		case "none.cram", "unaligned.cram", "spliced.cram":
		default:
			files = append(files, f)
		}
	}
	if len(files) < 14 {
		t.Fatalf("%d files", len(files))
	}
	return files
}

// Every version and compression method gives the records that samtools gives.
func TestCramDecode(t *testing.T) {
	files := cramFixtures(t)
	want := map[string]string{}
	tab, err := os.ReadFile("testdata/cram/expected.tsv")
	if err != nil {
		t.Fatal(err)
	}
	for _, l := range strings.Split(string(tab), "\n") {
		if c := strings.Split(l, "\t"); len(c) == 3 {
			want[c[0]] = c[2]
		}
	}
	for _, p := range files {
		bf, err := OpenBam(p)
		if err != nil {
			t.Fatal(err)
		}
		b, err := samText(bf, cnAll)
		if err != nil {
			t.Errorf("%s: %v", p, err)
			continue
		}
		if s := sha256.Sum256(b); hex.EncodeToString(s[:]) != want[filepath.Base(p)] {
			t.Errorf("%s: other records than samtools", p)
		}
		bf.Close()
	}
}

// Depth under any rule is the same from BAM and from every CRAM file, with
// the reference and, unless the rule needs it, without.
func TestCramDepth(t *testing.T) {
	files := cramFixtures(t)
	depth := func(p, rule string) (string, error) {
		bf, err := OpenBam(p)
		if err != nil {
			t.Fatal(err)
		}
		defer bf.Close()
		if bf.index() == nil {
			ix, err := bf.BuildIndex(context.Background(), 2, nil)
			if err != nil {
				t.Fatal(p, err)
			}
			bf.setIndex(ix, "", ix.Kind, "")
		}
		pol, err := ParsePolicy(rule, "A")
		if err != nil {
			t.Fatal(err)
		}
		f, err := pol.Filter()
		if err != nil {
			t.Fatal(err)
		}
		var b bytes.Buffer
		for tid, r := range bf.Refs {
			w := getWorker(bf)
			for ts := int64(0); ts < r.Len; ts += 1500 {
				te := min(ts+1500, r.Len)
				tk := &task{file: bf, seg: &Segment{Tid: tid, Start: 0, End: r.Len}, ts: ts, te: te, chunks: bf.index().Query(tid, ts, te)}
				if err := w.fill(tk, &f); err != nil {
					return "", err
				}
				d := int32(0)
				for _, x := range w.diff[:te-ts] {
					d += x
					b.WriteByte(byte(d))
				}
				b.Write([]byte{byte(w.reads), byte(w.noIdent), byte(w.noQual), byte(w.mapq255)})
			}
			putWorker(w)
		}
		s := sha256.Sum256(b.Bytes())
		return hex.EncodeToString(s[:]), nil
	}
	fa := inputRef.Load()
	for _, rule := range []string{"default", "q=20", "x=0", "s", "s,bq=20", "bq=13,noqual=drop", "x=0,bq=13,noqual=noseq", "u", "P", "J", "x=8,incl=1", "incl=32", "minlen=80", "minid=0.97", "u,mapq255=drop", "minid=0.95,noid=drop,s"} {
		small, err := depth("testdata/cram/small.bam", rule)
		if err != nil {
			t.Fatal(rule, err)
		}
		// samtools does not store NM where it can compute it, so that reads
		// without the tag have it when they come out of a CRAM file
		restored, err := depth("testdata/cram/restored.bam", rule)
		if err != nil {
			t.Fatal(rule, err)
		}
		for _, p := range files {
			if strings.Contains(p, "quals") {
				continue
			}
			if strings.Contains(p, "v21") && strings.Contains(rule, "noseq") {
				continue // CRAM 2.1 cannot say that a read has no sequence: samtools restores one from the reference
			}
			want := restored
			if strings.Contains(p, "noref") {
				want = small
			}
			if got, err := depth(p, rule); err != nil || got != want {
				t.Errorf("%s, %s: differs from the BAM file (%v)", rule, filepath.Base(p), err)
			}
			inputRef.Store(nil)
			got, err := depth(p, rule)
			inputRef.Store(fa)
			free := strings.Contains(p, "noref") || strings.Contains(p, "embed")
			if strings.Contains(rule, "minid") && !free {
				if err == nil || !strings.Contains(err.Error(), "参考") {
					t.Errorf("%s, %s: no error without the reference (%v)", rule, filepath.Base(p), err)
				}
			} else if err != nil || got != want {
				t.Errorf("%s, %s: differs without the reference (%v)", rule, filepath.Base(p), err)
			}
		}
	}
}

// A reference that is not the one of the alignments is refused.
func TestCramWrongReference(t *testing.T) {
	cramFixtures(t)
	fa, err := os.ReadFile("testdata/cram/ref.fa")
	if err != nil {
		t.Fatal(err)
	}
	try := func(name string, b []byte, file, want string) {
		p := filepath.Join(t.TempDir(), "x.fa")
		if err := os.WriteFile(p, b, 0o644); err != nil {
			t.Fatal(err)
		}
		x, err := OpenFasta(p)
		if err != nil {
			t.Fatal(err)
		}
		inputRef.Store(x)
		bf, err := OpenBam("testdata/cram/" + file)
		if err != nil {
			t.Fatal(err)
		}
		defer bf.Close()
		if _, err := samText(bf, cnAll); err == nil || !strings.Contains(err.Error(), want) {
			t.Errorf("%s, %s: %v", name, file, err)
		}
	}
	one := bytes.Clone(fa)
	i := bytes.IndexByte(one, '\n') + 2000
	for one[i] == '\n' || one[i] == 'N' {
		i++
	}
	one[i] = 'N'
	try("one other base", one, "small.v30.cram", "MD5")
	try("one other base", one, "small.multi.cram", "MD5") // no checksum in the slices: that of the header
	seq := bytes.ReplaceAll(fa[6:bytes.Index(fa, []byte(">chrB"))], []byte("\n"), nil)
	short := []byte(">chrA\n")
	for q := seq[1:]; len(q) > 0; q = q[min(80, len(q)):] {
		short = append(append(short, q[:min(80, len(q))]...), '\n')
	}
	try("a missing base", append(short, fa[bytes.Index(fa, []byte(">chrB")):]...), "small.v31.cram", "长 8999")
	try("another name", bytes.Replace(fa, []byte(">chrA"), []byte(">other"), 1), "small.v31.cram", "没有序列 chrA")
	try("the same bases in lower case", bytes.ToLower(bytes.ReplaceAll(fa, []byte(">chr"), []byte(">CHR"))), "small.v31.cram", "没有序列")
}

// Damaged files give an error or the right records, but no crash, no endless
// loop and no wrong records: every block has a checksum.
func TestCramDamaged(t *testing.T) {
	cramFixtures(t)
	rnd := rand.New(rand.NewSource(1))
	for _, name := range []string{"small.v30.cram", "small.archive.cram", "small.multi.cram", "small.slices.cram", "small.bzip2.cram", "small.xz.cram", "quals.fqz.cram"} {
		orig, err := os.ReadFile("testdata/cram/" + name)
		if err != nil {
			t.Fatal(err)
		}
		bf, err := OpenBam("testdata/cram/" + name)
		if err != nil {
			t.Fatal(err)
		}
		want, _ := samText(bf, cnAll)
		bf.Close()
		p := filepath.Join(t.TempDir(), name)
		failed := 0
		for i := 0; i < 150; i++ {
			b := bytes.Clone(orig)
			switch i % 3 {
			case 0:
				b[rnd.Intn(len(b))] ^= 1 << rnd.Intn(8)
			case 1:
				b = b[:rnd.Intn(len(b))]
			case 2:
				a := rnd.Intn(len(b) - 20)
				rnd.Read(b[a : a+rnd.Intn(20)+1])
			}
			if err := os.WriteFile(p, b, 0o644); err != nil {
				t.Fatal(err)
			}
			bf, err := OpenBam(p)
			if err != nil {
				failed++
				continue
			}
			got, err := samText(bf, cnAll)
			if err == nil {
				_, err = bf.BuildIndex(context.Background(), 2, nil)
			}
			bf.Close()
			if err != nil {
				failed++
			} else if !bytes.Equal(got, want) {
				t.Errorf("%s, change %d: other records without an error", name, i)
			}
		}
		if failed < 120 {
			t.Errorf("%s: only %d of 150 damaged files were noticed", name, failed)
		}
	}
}

// The codecs themselves see damaged data only if a checksum matches by
// chance or was made for it: they may return anything but must return.
func TestCramCodecsDamaged(t *testing.T) {
	files := cramFixtures(t)
	rnd := rand.New(rand.NewSource(2))
	seen := map[byte]int{}
	var m codecMem
	for _, p := range files {
		bf, err := OpenBam(p)
		if err != nil {
			t.Fatal(err)
		}
		c := bf.cram
		err = c.eachContainer(c.first, func(h *cramCont) (bool, error) {
			b := make([]byte, h.next-h.data)
			if _, err := bf.f.ReadAt(b, h.data); err != nil {
				return false, err
			}
			for r := (&crBuf{b: b}); r.p < len(b); {
				k, err := c.block(r)
				if err != nil {
					return false, err
				}
				for i := 0; i < 20 && k.method > 0; i++ {
					d := bytes.Clone(k.comp)
					for j := rnd.Intn(3); j >= 0; j-- {
						d[rnd.Intn(len(d))] ^= byte(1 + rnd.Intn(255))
					}
					if i%5 == 0 {
						d = d[:rnd.Intn(len(d))]
					}
					m.inflate(k.method, d, k.raw)
					m.reset()
					seen[k.method]++
				}
				if k.kind == 1 { // the compression header
					d, err := k.data(c, new(codecMem))
					if err != nil {
						return false, err
					}
					for i := 0; i < 300; i++ {
						x := bytes.Clone(d)
						x[rnd.Intn(len(x))] ^= byte(1 + rnd.Intn(255))
						parseCramComp(x)
					}
				}
			}
			return true, nil
		})
		if err != nil {
			t.Error(p, err)
		}
		bf.Close()
	}
	for k := byte(1); k <= 8; k++ {
		if seen[k] == 0 {
			t.Errorf("no block with method %d", k)
		}
	}
}

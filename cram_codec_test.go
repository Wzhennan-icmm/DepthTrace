package main

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// TestCramCodecs decodes the vectors of hts-specs/test/cram/codecs:
// CODECS=dir go test -run CramCodecs
func TestCramCodecs(t *testing.T) {
	dir := os.Getenv("CODECS")
	if dir == "" {
		t.Skip("CODECS is not set")
	}
	count := map[string]int{}
	for d, method := range map[string]byte{"rans4x8": 4, "ransNx16": 5, "range": 6, "fqzcomp": 7, "tok3": 8} {
		files, _ := filepath.Glob(filepath.Join(dir, d, "*"))
		for _, p := range files {
			base := filepath.Base(p)
			name := base[:strings.LastIndexByte(base, '.')]
			z, err := os.ReadFile(filepath.Join(dir, "gzip", name+".gz"))
			if err != nil {
				t.Logf("%s: no original", p)
				continue
			}
			want := gunzip(t, z)
			if strings.HasPrefix(name, "q") {
				var q []byte
				for _, l := range bytes.Split(want, []byte("\n")) {
					if f := bytes.Fields(l); len(f) > 0 {
						q = append(q, f[0]...)
					}
				}
				want = q
			}
			in, _ := os.ReadFile(p)
			n := len(want)
			got, err := new(codecMem).inflate(method, in, n)
			if err != nil && method == 5 || method == 6 {
				got, err = new(codecMem).inflate(method, in, n)
			}
			if err != nil {
				t.Errorf("%s: %v", p, err)
				continue
			}
			if method == 7 {
				for i := range got {
					got[i] += 33
				}
			}
			if method == 8 {
				got = bytes.ReplaceAll(got, []byte{0}, []byte("\n"))
			}
			if !bytes.Equal(got, want) {
				t.Errorf("%s: differs (%d bytes, want %d)", p, len(got), len(want))
				continue
			}
			count[d]++
		}
	}
	t.Log(count)
}

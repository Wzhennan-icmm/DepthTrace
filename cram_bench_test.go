package main

import (
	"context"
	"os"
	"strconv"
	"testing"
	"time"
)

// TestCramSpeed times the decoder alone: CRAM=in NEED=mask T=threads
func TestCramSpeed(t *testing.T) {
	in := os.Getenv("CRAM")
	if in == "" || os.Getenv("SPEED") == "" {
		t.Skip("CRAM and SPEED are not set")
	}
	inputRefPath = os.Getenv("REF")
	bf, err := OpenBam(in)
	if err != nil {
		t.Fatal(err)
	}
	n, _ := strconv.Atoi(os.Getenv("NEED"))
	th, _ := strconv.Atoi(os.Getenv("T"))
	for i := 0; i < 5; i++ {
		t0 := time.Now()
		recs := 0
		if err := bf.cramScanAll(context.Background(), bf.FirstVoff, th, nil, cramNeed(n), func(rec []byte, _, _ uint64) bool { recs++; return true }); err != nil {
			t.Fatal(err)
		}
		t.Logf("%d records %.0f ms", recs, float64(time.Since(t0))/1e6)
	}
}

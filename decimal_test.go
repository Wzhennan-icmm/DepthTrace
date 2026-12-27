package main

import (
	"math"
	"math/rand"
	"strconv"
	"testing"
)

func TestDecimal(t *testing.T) {
	check := func(v uint64) {
		if got, want := string(appendDec([]byte("x"), v)), "x"+strconv.FormatUint(v, 10); got != want {
			t.Fatalf("%s, want %s", got, want)
		}
		if got, want := string(appendInt(nil, int64(v))), strconv.FormatInt(int64(v), 10); got != want {
			t.Fatalf("%s, want %s", got, want)
		}
	}
	for v := uint64(0); v < 200000; v++ {
		check(v)
	}
	for p := uint64(1); p < math.MaxUint64/10; p *= 10 {
		check(p - 1)
		check(p)
		check(p + 1)
	}
	check(math.MaxUint64)
	check(math.MaxInt64)
	check(1 << 63)
	r := rand.New(rand.NewSource(1))
	for i := 0; i < 1000000; i++ {
		check(r.Uint64() >> r.Intn(64))
	}
}

func TestAppendF2(t *testing.T) {
	r := rand.New(rand.NewSource(4))
	check := func(v float64) {
		if got, want := string(appendF2(nil, v)), strconv.FormatFloat(math.Round(v*100)/100, 'f', -1, 64); got != want {
			t.Fatalf("%v: %s, want %s", v, got, want)
		}
	}
	for _, v := range []float64{0, math.Copysign(0, -1), -0.001, 0.004, 0.005, 0.1, 0.99, 0.995, 1, -1, 10.1, 100, 1e13, 1e15, -1e17, math.NaN(), math.Inf(1), 0.285} {
		check(v)
	}
	for i := 0; i < 500000; i++ {
		check((r.Float64() - 0.3) * math.Pow(10, float64(r.Intn(17)-3)))
		check(float64(r.Intn(1e6)) / 200)
	}
}

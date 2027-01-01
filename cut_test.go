package main

import "testing"

// TestCutter: tasks follow one another, end at multiples of the unit, and only
// the last ones are shorter.
func TestCutter(t *testing.T) {
	for _, c := range []struct {
		t, unit int64
		threads int
		least   int64
		regions [][2]int64
	}{
		{1 << 20, 1, 4, shortTask, [][2]int64{{0, 50 << 20}}},
		{1 << 20, 1000, 8, shortTask, [][2]int64{{0, 50 << 20}, {123_456, 9_000_000}, {5, 6}}},
		{512_000, 500, 15, 100_000, [][2]int64{{77, 20_000_000}, {19_999_999, 30_000_001}}},
		{300_000, 3 << 20, 4, shortTask, [][2]int64{{1, 9_999_999}}},
		{1 << 20, 1, 1, shortTask, [][2]int64{{0, 50 << 20}}},
	} {
		if c.unit <= maxAlignedBin {
			c.t = (c.t + c.unit - 1) / c.unit * c.unit
		}
		total := int64(0)
		for _, r := range c.regions {
			total += r[1] - r[0]
		}
		cut := newCutter(c.t, c.unit, total, c.threads, taskLimits{least: c.least})
		left, short := total, 0
		for _, r := range c.regions {
			for a := r[0]; a < r[1]; {
				b := cut.next(a, r[1])
				unit := c.unit
				if unit > maxAlignedBin {
					unit = 1
				}
				switch {
				case b <= a || b > r[1] || b-a > c.t:
					t.Fatalf("%+v: task %d-%d", c, a, b)
				case b < r[1] && b%unit != 0:
					t.Fatalf("%+v: task %d-%d does not end at a multiple of %d", c, a, b, unit)
				case b < r[1] && b-a <= c.t-unit:
					short++
					if left >= int64(c.threads)*c.t {
						t.Fatalf("%+v: short task %d-%d with %d positions to come", c, a, b, left)
					}
					if b-a <= max(c.t/4, c.least)-unit {
						t.Fatalf("%+v: task %d-%d is too short", c, a, b)
					}
				}
				left -= b - a
				a = b
			}
		}
		if left != 0 || cut.left != 0 {
			t.Fatalf("%+v: %d and %d positions left", c, left, cut.left)
		}
		if (c.threads > 1 && c.unit < c.t) != (short > 0) {
			t.Fatalf("%+v: %d short tasks", c, short)
		}
	}
}

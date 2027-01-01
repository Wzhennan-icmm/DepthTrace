package main

import (
	"math"
	"os"
	"path"
	"strconv"
	"strings"
)

// cgroupLimits returns the CPU quota in cores and the memory limit in bytes
// of the control group of the process, or 0: the lowest of the group and
// those it is in, for version 2 and version 1. root is where the groups are
// mounted, self the list of the groups of the process.
func cgroupLimits(root, self string) (cpu float64, mem int64) {
	b, err := os.ReadFile(self)
	if err != nil {
		return 0, 0
	}
	num := func(s string) (float64, bool) {
		v, err := strconv.ParseFloat(strings.TrimSpace(s), 64)
		return v, err == nil && v > 0 && v < 1<<60 // version 1 writes a huge number for "none"
	}
	read := func(parts ...string) string {
		b, _ := os.ReadFile(path.Join(parts...))
		return string(b)
	}
	setCPU := func(quota, period string) {
		q, ok1 := num(quota)
		p, ok2 := num(period)
		if ok1 && ok2 && (cpu == 0 || q/p < cpu) {
			cpu = q / p
		}
	}
	setMem := func(s string) {
		if v, ok := num(s); ok && (mem == 0 || int64(v) < mem) {
			mem = int64(math.Min(v, 1<<60))
		}
	}
	// up calls fn for the group and those above it. In a container the path
	// may be the one outside, of which only the end of the way exists.
	up := func(p string, fn func(dir string)) {
		for p = path.Clean("/" + p); ; p = path.Dir(p) {
			fn(p)
			if p == "/" {
				return
			}
		}
	}
	for _, line := range strings.Split(string(b), "\n") {
		f := strings.SplitN(line, ":", 3)
		if len(f) != 3 {
			continue
		}
		if f[1] == "" {
			up(f[2], func(dir string) {
				if v := strings.Fields(read(root, dir, "cpu.max")); len(v) == 2 {
					setCPU(v[0], v[1])
				}
				setMem(read(root, dir, "memory.max"))
			})
			continue
		}
		for _, c := range strings.Split(f[1], ",") {
			switch c {
			case "cpu":
				up(f[2], func(dir string) {
					for _, m := range []string{"cpu", f[1]} {
						setCPU(read(root, m, dir, "cpu.cfs_quota_us"), read(root, m, dir, "cpu.cfs_period_us"))
					}
				})
			case "memory":
				up(f[2], func(dir string) { setMem(read(root, "memory", dir, "memory.limit_in_bytes")) })
			}
		}
	}
	return cpu, mem
}

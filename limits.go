package main

// How many threads to use, and how much memory, if the user does not say.
// Containers and batch jobs often get a part of a machine only: a CPU quota
// is not visible in the number of cores, and with more threads than the quota
// allows the system stops all of them for a part of the time.

import (
	"fmt"
	"math"
	"os"
	"runtime"
	"runtime/debug"
	"strconv"
	"sync"
)

// jobCPUs are the variables in which batch systems give the number of cores
// of a job: Slurm (-c), PBS Pro, Torque, Grid Engine, LSF.
var jobCPUs = []string{"SLURM_CPUS_PER_TASK", "NCPUS", "PBS_NUM_PPN", "NSLOTS", "LSB_DJOB_NUMPROC"}

const (
	threadMem = 24 << 20 // what a thread needs at most in most tasks
	baseMem   = 64 << 20
)

type cpuLimits struct {
	threads int    // threads to use without -t
	quota   int    // cores that the control group allows, rounded up; 0: any number
	mem     int64  // bytes that it allows; 0: any number
	why     string // what the number of threads comes from; empty: all cores
}

var limits = sync.OnceValue(func() cpuLimits {
	cpu, mem := cgroupLimits("/sys/fs/cgroup", "/proc/self/cgroup")
	return limitsFrom(runtime.NumCPU(), cpu, mem, os.Getenv)
})

// limitsFrom works out the number of threads from the number of cores, the
// limits of the control group (0: none) and the environment.
func limitsFrom(cores int, cpu float64, mem int64, env func(string) string) cpuLimits {
	l := cpuLimits{threads: cores, mem: mem}
	if cpu > 0 {
		if l.quota = max(int(math.Ceil(cpu-0.01)), 1); l.quota < l.threads {
			l.threads, l.why = l.quota, "容器配额"
		}
	}
	for _, name := range jobCPUs {
		if n, err := strconv.Atoi(env(name)); err == nil && n > 0 && n < l.threads {
			l.threads, l.why = n, name
		}
	}
	if mem > 0 {
		if n := max(int((mem-baseMem)/threadMem), 1); n < l.threads {
			l.threads, l.why = n, "内存配额"
		}
	}
	return l
}

// coresText describes the threads used without -t for the help of the option.
func coresText() string {
	l, n := limits(), runtime.NumCPU()
	why := l.why
	if english() {
		switch why {
		case "":
			return fmt.Sprintf("%d here", n)
		case "容器配额":
			why = "the container's quota"
		case "内存配额":
			why = "the memory limit"
		}
		return fmt.Sprintf("%d here, %d used because of %s", n, l.threads, why)
	}
	if why == "" {
		return fmt.Sprintf("本机 %d 个", n)
	}
	if why[0] < 0x80 { // the name of a variable
		why = " " + why + " "
	}
	return fmt.Sprintf("本机 %d 个，按%s用 %d 个", n, why, l.threads)
}

// lateGC keeps the garbage collector from running before the heap has reached
// 16 MB instead of the usual 4: small queries are done by then. From the first
// collection on it works as usual.
func lateGC() {
	if os.Getenv("GOGC") != "" {
		return
	}
	old := debug.SetGCPercent(400)
	first := new([16]byte)
	runtime.SetFinalizer(first, func(*[16]byte) { debug.SetGCPercent(old) })
}

// applyMemoryLimit makes the garbage collector work harder before the memory
// limit of the control group is reached.
func applyMemoryLimit() {
	if m := limits().mem; m > 0 && os.Getenv("GOMEMLIMIT") == "" {
		debug.SetMemoryLimit(m - m/8)
	}
}

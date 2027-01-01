package main

import (
	"os"
	"path/filepath"
	"testing"
)

// The limits come from the control groups as Docker, Kubernetes, systemd and
// Slurm lay them out.
func TestLimits(t *testing.T) {
	none := func(string) string { return "" }
	for _, x := range []struct {
		name  string
		self  string
		files map[string]string
		cores int
		env   map[string]string
		cpu   float64
		mem   int64
		n     int
		why   string
	}{
		{name: "no limit, version 2", self: "0::/user.slice/a.scope\n", files: map[string]string{"user.slice/cpu.max": "max 100000\n", "user.slice/memory.max": "max\n"}, cores: 16, n: 16},
		{name: "Docker, version 2", self: "0::/\n", files: map[string]string{"cpu.max": "250000 100000\n", "memory.max": "8589934592\n"}, cores: 64, cpu: 2.5, mem: 8 << 30, n: 3, why: "容器配额"},
		{name: "Slurm, version 2: the limit of the job", self: "0::/system.slice/slurmstepd.scope/job_7/step_0/user/task_0\n",
			files: map[string]string{"system.slice/slurmstepd.scope/job_7/cpu.max": "800000 100000", "system.slice/slurmstepd.scope/job_7/step_0/user/task_0/cpu.max": "max 100000", "system.slice/slurmstepd.scope/job_7/memory.max": "17179869184"},
			cores: 128, cpu: 8, mem: 16 << 30, n: 8, why: "容器配额"},
		{name: "Docker, version 1: the path is the one outside", self: "5:memory:/docker/abc\n4:cpu,cpuacct:/docker/abc\n1:name=systemd:/docker/abc\n0::/\n",
			files: map[string]string{"cpu,cpuacct/cpu.cfs_quota_us": "50000", "cpu,cpuacct/cpu.cfs_period_us": "100000", "memory/memory.limit_in_bytes": "536870912"}, cores: 32, cpu: 0.5, mem: 512 << 20, n: 1, why: "容器配额"},
		{name: "version 1 without limits", self: "4:cpu:/\n5:memory:/\n", files: map[string]string{"cpu/cpu.cfs_quota_us": "-1", "cpu/cpu.cfs_period_us": "100000", "memory/memory.limit_in_bytes": "9223372036854771712"}, cores: 4, n: 4},
		{name: "little memory", self: "0::/\n", files: map[string]string{"memory.max": "268435456"}, cores: 64, mem: 256 << 20, n: 8, why: "内存配额"},
		{name: "batch job", self: "0::/\n", cores: 64, env: map[string]string{"SLURM_CPUS_PER_TASK": "12"}, n: 12, why: "SLURM_CPUS_PER_TASK"},
		{name: "batch job on fewer cores", self: "0::/\n", cores: 8, env: map[string]string{"NSLOTS": "12"}, n: 8},
		{name: "quota above the cores", self: "0::/\n", files: map[string]string{"cpu.max": "1600000 100000"}, cores: 8, cpu: 16, n: 8},
	} {
		dir := t.TempDir()
		for p, s := range x.files {
			p = filepath.Join(dir, "cg", p)
			os.MkdirAll(filepath.Dir(p), 0o755)
			os.WriteFile(p, []byte(s), 0o644)
		}
		self := filepath.Join(dir, "self")
		os.WriteFile(self, []byte(x.self), 0o644)
		cpu, mem := cgroupLimits(filepath.Join(dir, "cg"), self)
		env := none
		if x.env != nil {
			env = func(k string) string { return x.env[k] }
		}
		l := limitsFrom(x.cores, cpu, mem, env)
		if cpu != x.cpu || mem != x.mem || l.threads != x.n || l.why != x.why {
			t.Errorf("%s: cpu %v, memory %v, %d threads (%s); want %v, %v, %d (%s)", x.name, cpu, mem, l.threads, l.why, x.cpu, x.mem, x.n, x.why)
		}
	}
	if cpu, mem := cgroupLimits("/nowhere", "/nowhere/self"); cpu != 0 || mem != 0 {
		t.Error("limits without control groups", cpu, mem)
	}
}

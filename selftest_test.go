package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

// TestSelftest builds the program and lets it check itself, with the
// assembly loops and without. When an output format changes on purpose the
// message shows the new selftestDigest.
func TestSelftest(t *testing.T) {
	if testing.Short() {
		t.Skip("builds the program")
	}
	exe := filepath.Join(t.TempDir(), "depthtrace.exe")
	if b, err := exec.Command("go", "build", "-o", exe, ".").CombinedOutput(); err != nil {
		t.Fatalf("%v\n%s", err, b)
	}
	for _, env := range []string{"", "DEPTHTRACE_NOASM=1"} {
		c := exec.Command(exe, "selftest", "-t", "2")
		c.Env = append(os.Environ(), "DEPTHTRACE_LANG=en", env)
		b, err := c.CombinedOutput()
		if err != nil || !strings.Contains(string(b), "All passed") {
			t.Fatalf("%s: %v\n%s", env, err, b)
		}
	}
}

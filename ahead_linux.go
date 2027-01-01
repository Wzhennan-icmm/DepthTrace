//go:build linux && (amd64 || arm64)

package main

import (
	"runtime"
	"syscall"
	"unsafe"
)

// inMemory tells whether the page of the file at off is in the page cache:
// preadv2 with RWF_NOWAIT returns data only if it does not have to wait. known
// is false where the kernel or the file system cannot say.
func (d *dataFile) inMemory(off int64) (yes, known bool) {
	const nowait = 8 // RWF_NOWAIT
	nr := uintptr(327)
	if runtime.GOARCH == "arm64" {
		nr = 286
	}
	if readHook != nil || d.raw == nil {
		return false, false
	}
	var b [1]byte
	var e syscall.Errno
	if d.raw.Control(func(fd uintptr) {
		v := syscall.Iovec{Base: &b[0], Len: 1}
		_, _, e = syscall.Syscall6(nr, fd, uintptr(unsafe.Pointer(&v)), 1, uintptr(off), 0, nowait)
	}) != nil {
		return false, false
	}
	return e == 0, e == 0 || e == syscall.EAGAIN
}

// willNeed has the kernel read a piece of the file into the page cache and
// does not wait for it. The kernel may cut a request down to the read-ahead
// size of the disk, so they are not larger than its usual value.
func (d *dataFile) willNeed(off, n int64) {
	const willneed, most = 3, 128 << 10 // POSIX_FADV_WILLNEED
	d.raw.Control(func(fd uintptr) {
		for ; n > 0; off, n = off+most, n-most {
			syscall.Syscall6(syscall.SYS_FADVISE64, fd, uintptr(off), uintptr(min(n, most)), willneed, 0, 0)
		}
	})
}

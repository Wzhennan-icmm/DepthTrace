//go:build !linux || !(amd64 || arm64)

package main

func (d *dataFile) inMemory(off int64) (yes, known bool) { return false, false }

func (d *dataFile) willNeed(off, n int64) {}

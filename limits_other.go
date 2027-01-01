//go:build !linux

package main

func cgroupLimits(root, self string) (cpu float64, mem int64) { return 0, 0 }

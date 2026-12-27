//go:build !amd64

package main

var useAsm = false // no assembly loops for this processor

// run decodes the first n lanes until one needs attention.
func (z *laneSet) run(n int) int { return z.runGo(n) }

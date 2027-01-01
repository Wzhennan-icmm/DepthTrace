//go:build !amd64 && !arm64

package main

const (
	maxLanes = 4
	maxBatch = 8

	useLanes = maxLanes
	useBatch = maxBatch
)

const loopsName = ""

var useAsm = false // no assembly loops for this processor

// run decodes the first n lanes until one needs attention.
func (z *laneSet) run(n int, _ bool) int { return z.runGo(n) }

func loopKinds() []loopKind { return []loopKind{{maxLanes, false}} }

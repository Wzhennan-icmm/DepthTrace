package main

// blockCache keeps recently decompressed BGZF blocks so that work which
// touches the same part of a file again does not decompress it again:
// adjacent tasks share the blocks around their common boundary (long reads
// that start before a task overlap it), a viewer pans or re-filters the same
// region, a batch of figures has overlapping regions, and `compare` /
// `evidence` re-read a candidate region. It is a sharded LRU with a byte
// budget; entries are keyed by file and compressed offset, and hold the
// decompressed bytes and the compressed size (to step to the next block).

import (
	"cmp"
	"container/list"
	"slices"
	"sync"
	"sync/atomic"
)

type blockKeyC struct {
	file uint64
	off  int64
}

type cacheEntry struct {
	key   blockKeyC
	csize int64
	data  []byte
}

type cacheShard struct {
	mu    sync.Mutex
	m     map[blockKeyC]*list.Element
	lru   list.List
	bytes int64
	max   int64
}

const cacheShards = 16

type blockCache struct {
	shards [cacheShards]cacheShard
	hits   atomic.Int64
	misses atomic.Int64
}

// newBlockCache returns a cache of about maxBytes, or nil for maxBytes <= 0.
func newBlockCache(maxBytes int64) *blockCache {
	if maxBytes <= 0 {
		return nil
	}
	c := &blockCache{}
	for i := range c.shards {
		c.shards[i].m = make(map[blockKeyC]*list.Element)
		c.shards[i].max = maxBytes / cacheShards
	}
	return c
}

func (c *blockCache) shard(k blockKeyC) *cacheShard {
	h := uint64(k.off>>10)*0x9E3779B97F4A7C15 ^ k.file*0xC2B2AE3D27D4EB4F
	return &c.shards[h>>60]
}

// bufPool recycles the buffers of evicted entries.
var bufPool = sync.Pool{New: func() any { b := make([]byte, 0, 65536); return &b }}

// appendBlock appends the decompressed block at (file, off) to dst and
// returns the compressed size. The copy is made under the shard lock, so
// an entry evicted at the same time cannot be overwritten while copied.
func (c *blockCache) appendBlock(dst []byte, file uint64, off int64) ([]byte, int64, bool) {
	k := blockKeyC{file, off}
	s := c.shard(k)
	s.mu.Lock()
	el, ok := s.m[k]
	if !ok {
		s.mu.Unlock()
		c.misses.Add(1)
		return dst, 0, false
	}
	s.lru.MoveToFront(el)
	e := el.Value.(*cacheEntry)
	dst = append(dst, e.data...)
	s.mu.Unlock()
	c.hits.Add(1)
	return dst, e.csize, true
}

// put stores a copy of data.
func (c *blockCache) put(file uint64, off, csize int64, data []byte) {
	k := blockKeyC{file, off}
	s := c.shard(k)
	bp := bufPool.Get().(*[]byte)
	cp := append((*bp)[:0], data...)
	s.mu.Lock()
	if _, ok := s.m[k]; ok {
		s.mu.Unlock()
		bufPool.Put(bp)
		return
	}
	s.m[k] = s.lru.PushFront(&cacheEntry{key: k, csize: csize, data: cp})
	s.bytes += int64(cap(cp)) + 64
	var freed [][]byte
	for s.bytes > s.max && s.lru.Len() > 0 {
		el := s.lru.Back()
		e := el.Value.(*cacheEntry)
		s.lru.Remove(el)
		delete(s.m, e.key)
		s.bytes -= int64(cap(e.data)) + 64
		freed = append(freed, e.data)
	}
	s.mu.Unlock()
	for _, b := range freed {
		b := b[:0]
		bufPool.Put(&b)
	}
}

// dropFile forgets the blocks of one file (closed or changed on disk).
func (c *blockCache) dropFile(file uint64) {
	if c == nil {
		return
	}
	for i := range c.shards {
		s := &c.shards[i]
		s.mu.Lock()
		for k, el := range s.m {
			if k.file == file {
				e := el.Value.(*cacheEntry)
				s.lru.Remove(el)
				delete(s.m, k)
				s.bytes -= int64(cap(e.data)) + 64
			}
		}
		s.mu.Unlock()
	}
}

// tooBig reports whether the blocks of so many compressed bytes would only
// push each other out of the cache.
func (c *blockCache) tooBig(cbytes int64) bool {
	return c != nil && cbytes*3 > c.shards[0].max*cacheShards
}

func (c *blockCache) size() (n int, bytes int64) {
	if c == nil {
		return 0, 0
	}
	for i := range c.shards {
		s := &c.shards[i]
		s.mu.Lock()
		n += s.lru.Len()
		bytes += s.bytes
		s.mu.Unlock()
	}
	return
}

// cacheRange marks compressed offsets [lo, hi) whose blocks are shared with
// a neighbouring task.
type cacheRange struct {
	lo, hi int64
	after  bool // shared with the task after this one, not with the one before
}

// shareBlocks reports whether several regions read much of the file more than
// once, so that keeping its blocks saves more than it costs.
func shareBlocks(bf *BamFile, regions []plotRegion) bool {
	if len(regions) < 2 {
		return false
	}
	var parts []cacheRange
	var sum, union, end int64
	for _, r := range regions {
		if lo, hi, ok := chunkSpan(bf.index().Query(r.Tid, r.Start, r.End)); ok {
			hi += 32 << 10 // its last block
			parts = append(parts, cacheRange{lo: lo, hi: hi})
			sum += hi - lo
		}
	}
	slices.SortFunc(parts, func(a, b cacheRange) int { return cmp.Compare(a.lo, b.lo) })
	for _, p := range parts {
		union += max(p.hi-max(p.lo, end), 0)
		end = max(end, p.hi)
	}
	return sum > union+union/7
}

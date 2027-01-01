package main

// Profiling counters for -profile (roadmap section 4): how many BGZF blocks
// were decompressed and how many of them more than once, the bytes read from
// disk, records parsed again by a later task, and where the time went.

import (
	"fmt"
	"io"
	"runtime"
	"sync"
	"sync/atomic"
	"time"
	"unsafe"
)

// profCounters are per-worker (not shared) and merged into a profile.
type profCounters struct {
	records  uint64 // records parsed
	reparsed uint64 // records parsed by a task that does not hold their start
}

type profile struct {
	on        bool
	start     time.Time
	tasks     atomic.Int64
	blocks    atomic.Int64 // BGZF blocks decompressed
	cacheHit  atomic.Int64 // blocks served from the block cache
	physical  atomic.Int64 // bytes read from files
	ahead     atomic.Int64 // bytes fetched in advance (ahead.go)
	comp      atomic.Int64 // compressed bytes decoded
	uncomp    atomic.Int64 // uncompressed bytes produced
	records   atomic.Int64
	reparsed  atomic.Int64
	tRead     atomic.Int64 // ns in file reads
	tInflate  atomic.Int64 // ns decompressing
	tParse    atomic.Int64 // ns in record callbacks (filters, CIGAR, depth)
	tReduce   atomic.Int64 // ns reducing per-base depth to windows/bins/text
	tWait     atomic.Int64 // ns workers waited for the ordered consumer
	tConsume  atomic.Int64 // ns in the ordered consumer (formatting, writing)
	workerMax atomic.Int64 // largest per-worker buffer footprint (bytes)

	mu     sync.Mutex
	unique map[blockKey]struct{}
}

type blockKey struct {
	file *BamFile
	off  int64
}

// prof is the process-wide profile; disabled unless -profile is given.
var prof = &profile{}

func (p *profile) enable() {
	p.on = true
	p.start = time.Now()
	p.unique = make(map[blockKey]struct{})
}

func (p *profile) noteBlock(f *BamFile, off int64) {
	if !p.on {
		return
	}
	p.mu.Lock()
	p.unique[blockKey{f, off}] = struct{}{}
	p.mu.Unlock()
}

func (p *profile) addWorker(w *worker) {
	if !p.on {
		return
	}
	p.records.Add(int64(w.prof.records))
	p.reparsed.Add(int64(w.prof.reparsed))
	w.prof = profCounters{}
	n := int64(cap(w.diff)) * 4
	if w.hist != nil {
		n += int64(unsafe.Sizeof(*w.hist))
	}
	if w.rr != nil {
		n += int64(cap(w.rr.mem)) + int64(cap(w.rr.br.buf))
	}
	if len(w.depths) > 1 { // a single file uses diff
		for _, d := range w.depths {
			n += int64(cap(d)) * 4
		}
	}
	n += int64(cap(w.site))
	for {
		old := p.workerMax.Load()
		if n <= old || p.workerMax.CompareAndSwap(old, n) {
			break
		}
	}
}

func mb(n int64) float64 { return float64(n) / 1e6 }

func (p *profile) report(w io.Writer, threads int) {
	if !p.on {
		return
	}
	wall := time.Since(p.start)
	p.mu.Lock()
	uniq := int64(len(p.unique))
	p.mu.Unlock()
	blocks := p.blocks.Load()
	dup := blocks - uniq
	rss := peakRSS()
	var ms runtime.MemStats
	runtime.ReadMemStats(&ms)
	sec := func(a *atomic.Int64) float64 { return float64(a.Load()) / 1e9 }
	pctOf := func(a, b int64) float64 {
		if b <= 0 {
			return 0
		}
		return 100 * float64(a) / float64(b)
	}
	fmt.Fprintf(w, "\n性能剖析 (profile)  用时 %.2f s，线程 %d，任务 %d\n", wall.Seconds(), threads, p.tasks.Load())
	p.mu.Lock()
	unit := "BGZF 块"
	for k := range p.unique {
		if k.file.cram != nil {
			unit = "CRAM 切片"
			break
		}
	}
	p.mu.Unlock()
	fmt.Fprintf(w, "  %s: 解压 %d 个，唯一 %d 个，重复解压 %d 个 (%.1f%%)，缓存命中 %d 个\n", unit, blocks, uniq, dup, pctOf(dup, blocks), p.cacheHit.Load())
	fmt.Fprintf(w, "  数据量: 磁盘读取 %.1f MB，解压输入 %.1f MB，解压输出 %.1f MB\n", mb(p.physical.Load()), mb(p.comp.Load()), mb(p.uncomp.Load()))
	if n := p.ahead.Load(); n > 0 {
		fmt.Fprintf(w, "  提前读取: %.1f MB 不在内存中，在线程用到之前已向磁盘请求\n", mb(n))
	}
	rec := p.records.Load()
	fmt.Fprintf(w, "  记录: 解析 %d 条，跨任务重复解析 %d 条 (%.2f%%)\n", rec, p.reparsed.Load(), pctOf(p.reparsed.Load(), rec))
	fmt.Fprintf(w, "  时间（各线程累计）: 读文件 %.2f s，解压 %.2f s，记录解析与过滤 %.2f s，归并/格式化 %.2f s，等待有序输出 %.2f s，输出 %.2f s\n",
		sec(&p.tRead), sec(&p.tInflate), sec(&p.tParse), sec(&p.tReduce), sec(&p.tWait), sec(&p.tConsume))
	if t := sec(&p.tInflate); t > 0 && unit == "BGZF 块" {
		code := "通用代码"
		if useAsm {
			code = loopsName + " 汇编"
		}
		fmt.Fprintf(w, "  解压速度: 每线程 %.0f MB/s（%d 路交织，%s）\n", mb(p.uncomp.Load())/t, loops.best().lanes, code)
	}
	fmt.Fprintf(w, "  内存: 峰值 RSS %.0f MB，Go 堆 %.0f MB，单个工作线程缓冲最多 %.1f MB\n", mb(rss), mb(int64(ms.HeapSys)), mb(p.workerMax.Load()))
}

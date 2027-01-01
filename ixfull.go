package main

// Comparing an index with every record of its file, and what happens when an
// index file turns out to be wrong during a run.

import (
	"cmp"
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"slices"
	"strings"
	"sync"
	"time"
)

// leads tells whether an index leads every query to the alignments it needs.
type leads struct {
	ix    *Index
	limit int64 // of the positions
	// the chunk of the last one, and the range of its bin
	c      Chunk
	tid    int32
	lo, hi int64
}

func newLeads(ix *Index) *leads {
	return &leads{ix: ix, limit: int64(1) << (ix.MinShift + 3*ix.Depth), tid: -1}
}

// record is to for a record, without its length; those that are not aligned
// do not matter.
func (l *leads) record(rec []byte, voff uint64) bool {
	tid, pos := int32(le32(rec)), int64(int32(le32(rec[4:])))
	return tid < 0 || int(tid) >= len(l.ix.Refs) || le16(rec[14:])&fUnmapped != 0 || l.to(tid, pos, recordEnd(rec, pos), voff)
}

func (l *leads) to(tid int32, pos, end int64, voff uint64) bool {
	ix := l.ix
	pos, end = max(pos, 0), max(end, 1)
	if end > l.limit {
		return false
	}
	ri := &ix.Refs[tid]
	for w := pos >> ix.MinShift; w <= (end-1)>>ix.MinShift; w++ {
		if ix.minOffset(ri, w<<ix.MinShift) > voff {
			return false
		}
	}
	if l.tid == tid && voff >= l.c.Beg && voff < l.c.End && pos >= l.lo && end <= l.hi {
		return true
	}
	for b := reg2bin(pos, end, ix.MinShift, ix.Depth); ; b = (b - 1) >> 3 {
		for i := ri.from(b); i < len(ri.Bins) && ri.Bins[i].num == b; i++ {
			cs := ri.chunks(&ri.Bins[i])
			k, _ := slices.BinarySearchFunc(cs, voff, func(c Chunk, v uint64) int { return cmp.Compare(c.End, v+1) })
			if k == len(cs) || voff < cs[k].Beg {
				k = slices.IndexFunc(cs, func(c Chunk) bool { return voff >= c.Beg && voff < c.End }) // not in order
			}
			if k >= 0 {
				l.c, l.tid = cs[k], tid
				l.lo, l.hi = ix.binRange(b)
				return true
			}
		}
		if b == 0 {
			return false
		}
	}
}

// checkAll compares indexes with every record of the file. It returns an
// index made from the file and what is wrong with each of the others (nil:
// nothing), or why the file could not be read.
func (bf *BamFile) checkAll(ctx context.Context, ixs []*Index, threads int, prog *Progress) (own *Index, wrong []error, err error) {
	if bf.cram != nil {
		return bf.checkAllCram(ctx, ixs, threads, prog)
	}
	wrong = make([]error, len(ixs))
	ls := make([]*leads, len(ixs))
	for i, ix := range ixs {
		if len(ix.Refs) != len(bf.Refs) {
			wrong[i] = bf.fits(ix)
		} else {
			ls[i] = newLeads(ix)
		}
	}
	own, err = bf.buildBai(ctx, threads, prog, func(tid int, pos, end int64, unmapped bool, voff uint64) {
		if tid < 0 || unmapped {
			return
		}
		for i, l := range ls {
			if wrong[i] == nil && !l.to(int32(tid), pos, end, voff) {
				wrong[i] = &wrongIndex{bf: bf, at: bf.point(int32(tid), pos)}
			}
		}
	})
	if err != nil {
		return nil, nil, err
	}
	own.own = true
	for i, ix := range ixs { // the numbers of reads are shown as well
		for t := range ix.Refs {
			a, b := &ix.Refs[t], &own.Refs[t]
			if wrong[i] == nil && a.HasMeta && (a.Mapped != b.Mapped || a.Unmapped != b.Unmapped) {
				wrong[i] = &wrongIndex{bf: bf, at: bf.Refs[t].Name + " 的 reads 条数不同"}
			}
		}
	}
	return own, wrong, nil
}

func (bf *BamFile) checkAllCram(ctx context.Context, ixs []*Index, threads int, prog *Progress) (*Index, []error, error) {
	own, err := bf.buildCrai(ctx, threads, prog, true) // the ranges of the alignments, not of the headers
	if err != nil {
		return nil, nil, err
	}
	own.own = true
	return own, bf.compareCrai(own, ixs), nil
}

// compareCrai tells what is wrong with indexes, given the right one.
func (bf *BamFile) compareCrai(own *Index, ixs []*Index) []error {
	wrong := make([]error, len(ixs))
	for i, ix := range ixs {
		l := newCraiLines(ix.crai)
		for _, e := range own.crai {
			k, ok := slices.BinarySearchFunc(l.at[:l.n()], e.addr(), func(i int32, a int64) int { return cmp.Compare(l.es[i].addr(), a) })
			if e.tid >= 0 && (!ok || !bf.cram.covers(l, k, e)) {
				wrong[i] = &wrongIndex{bf: bf, at: bf.point(e.tid, e.start-1)}
				break
			}
		}
	}
	return wrong
}

// indexCheck is how far index files are compared with their data files before
// they are used: quick (see ixcheck.go; the rest while reading, see proof.go)
// or full.
var indexCheck = "quick"

// addIndexFlag registers -check-index.
func addIndexFlag(fs *flag.FlagSet) {
	fs.Func("check-index", "使用索引文件前核对到什么程度: quick 核对其内部是否一致，计算时再核对用到的位置（默认）；\nfull 先与文件中的每一条记录核对，要多读一遍文件", func(v string) error {
		if v != "quick" && v != "full" {
			return errors.New("只能是 quick 或 full")
		}
		indexCheck = v
		return nil
	})
}

// distrusted are the index files that turned out to be wrong during this run,
// with the reason, and the CRAM files whose slice headers did.
var distrusted = struct {
	sync.Mutex
	files map[string]distrustedFile
	spans map[string]bool
}{files: map[string]distrustedFile{}, spans: map[string]bool{}}

type distrustedFile struct {
	err  error
	size int64 // of the index file: it may be replaced by a right one
	mod  time.Time
}

func fileState(path string) (size int64, mod time.Time) {
	if st, err := os.Stat(path); err == nil {
		return st.Size(), st.ModTime()
	}
	return -1, mod
}

func distrustOf(path string) error {
	distrusted.Lock()
	defer distrusted.Unlock()
	d, ok := distrusted.files[path]
	if size, mod := fileState(path); !ok || size != d.size || !mod.Equal(d.mod) {
		delete(distrusted.files, path)
		return nil
	}
	return d.err
}

// distrust notes what is wrong. It returns false if that is known already, so
// that another try would end like this one.
func (e *wrongIndex) distrust() bool {
	e.bf.mu.RLock()
	path, own := e.bf.IdxPath, e.ix != nil && e.ix.own
	e.bf.mu.RUnlock()
	distrusted.Lock()
	defer distrusted.Unlock()
	fresh := false
	if e.spans && !distrusted.spans[e.bf.Path] {
		distrusted.spans[e.bf.Path], fresh = true, true
	}
	if path != "" && !own {
		size, mod := fileState(path)
		if d, ok := distrusted.files[path]; !ok || d.size != size || !d.mod.Equal(mod) {
			distrusted.files[path], fresh = distrustedFile{e, size, mod}, true
		}
	}
	return fresh
}

// again is set when a command has to be repeated.
var again bool

// wrongFile tells whether an index file is to blame for an error, says so and
// has it not used any more.
func wrongFile(err error) bool {
	var w *wrongIndex
	if !errors.As(err, &w) || !w.distrust() {
		return false
	}
	fmt.Fprintf(os.Stderr, "提示: %s 的%s。不再使用这个索引，重新计算\n", w.bf.Name, w)
	return true
}

// printError reports the error of a command. If an index file is to blame, it
// has the command repeated instead.
func printError(err error) {
	if again = wrongFile(err); !again {
		fmt.Fprintln(os.Stderr, "错误:", err)
	}
}

// run runs a command, and once more for every index file that turns out to be
// wrong.
func run(cmd func(args []string) int, args []string) int {
	for {
		again = false
		code := cmd(slices.Clone(args))
		if !again {
			return code
		}
		textOut.rewind()
	}
}

// replayWriter is the output of something that may be repeated: what has been
// written the first time is not written again.
type replayWriter struct {
	w    io.Writer
	done int64 // bytes written
	skip int64 // bytes that come again
}

var textOut = &replayWriter{w: os.Stdout}

func (w *replayWriter) Write(b []byte) (int, error) {
	n := int(min(w.skip, int64(len(b))))
	w.skip -= int64(n)
	if n == len(b) {
		return n, nil
	}
	m, err := w.w.Write(b[n:])
	w.done += int64(m)
	return n + m, err
}

func (w *replayWriter) rewind() { w.skip = w.done }

// renew replaces, in memory, the index of a file that turned out to be wrong
// while the viewer used it, unless that has just been done. It returns err if
// a new one does not help.
func (e *wrongIndex) renew(ctx context.Context, threads int, prog *Progress, err error) error {
	bf := e.bf
	bf.renewing.Lock()
	defer bf.renewing.Unlock()
	if bf.index() != e.ix {
		return nil
	}
	bf.mu.RLock()
	path := bf.IdxPath
	bf.mu.RUnlock()
	if !e.distrust() {
		return err
	}
	ix, berr := bf.BuildIndex(ctx, threads, prog)
	if berr != nil {
		return berr
	}
	note := bf.IdxNote
	if path != "" {
		note = bf.reject(path, e) + "；已按文件内容重建，只在内存中"
	}
	bf.setIndex(ix, "", ix.Kind, note)
	tiles.dropFile(bf.ID)
	return nil
}

// reject notes that an index file is not used, and returns a remark on that.
func (bf *BamFile) reject(path string, err error) string {
	why := strings.TrimPrefix(err.Error(), "索引")
	bf.mu.Lock()
	bf.rejected = append(bf.rejected, rejectedIndex{path, why})
	bf.mu.Unlock()
	return "没有使用索引 " + path + "：" + why
}

// fullCheck compares the index file in use with all records and replaces it
// in memory if it is wrong.
func (bf *BamFile) fullCheck(ctx context.Context, threads int) error {
	ix := bf.index()
	if ix == nil || ix.own {
		return nil
	}
	t0 := time.Now()
	fmt.Fprintf(os.Stderr, "正在用 %s 的全部记录核对索引 %s…\n", bf.Name, bf.IdxPath)
	own, wrong, err := bf.checkAll(ctx, []*Index{ix}, threads, nil)
	if err != nil {
		return err
	}
	if wrong[0] == nil {
		bf.checked = "full"
		ix.own, ix.exact, ix.lines = true, bf.cram != nil, nil
		bf.setIndex(ix, bf.IdxPath, ix.Kind, bf.IdxNote)
		fmt.Fprintf(os.Stderr, "索引与全部记录相符（%.1fs）\n", time.Since(t0).Seconds())
		return nil
	}
	note := bf.reject(bf.IdxPath, wrong[0])
	bf.setIndex(own, "", own.Kind, note)
	fmt.Fprintf(os.Stderr, "提示: %s\n已按 %s 的内容重新建立索引（%s，%.1fs），只在内存中使用；运行 depthtrace index %s 可更新索引文件\n",
		note, bf.Name, own.Kind, time.Since(t0).Seconds(), shellQuote(bf.Path))
	return nil
}

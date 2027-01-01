package main

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"
	"strings"
	"sync"
)

// Fasta gives random access to a FASTA file, plain or compressed with bgzip,
// through its .fai index (built in memory, and saved if possible, when
// missing).
type Fasta struct {
	Path string
	f    io.ReaderAt // of the uncompressed text
	size int64       // its length
	seqs map[string]faiEntry
}

type faiEntry struct {
	length, offset, lineBases, lineWidth int64
}

func OpenFasta(path string) (*Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	st, err := f.Stat()
	if err != nil {
		f.Close()
		return nil, err
	}
	fa := &Fasta{Path: path, f: f, size: st.Size(), seqs: map[string]faiEntry{}}
	var head [2]byte
	if n, _ := f.ReadAt(head[:], 0); n == 2 && head[0] == 0x1f && head[1] == 0x8b {
		z, err := openBgzip(f, st.Size(), path+".gzi")
		if err != nil {
			f.Close()
			return nil, err
		}
		fa.f, fa.size = z, z.total
	}
	if err := fa.loadFai(path + ".fai"); err != nil {
		if err := fa.buildFai(); err != nil {
			f.Close()
			return nil, err
		}
	}
	return fa, nil
}

func (fa *Fasta) loadFai(p string) error {
	fh, err := os.Open(p)
	if err != nil {
		return err
	}
	defer fh.Close()
	sc := bufio.NewScanner(fh)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	for sc.Scan() {
		c := strings.Split(sc.Text(), "\t")
		if len(c) < 5 {
			continue
		}
		var e faiEntry
		var errs [4]error
		e.length, errs[0] = strconv.ParseInt(c[1], 10, 64)
		e.offset, errs[1] = strconv.ParseInt(c[2], 10, 64)
		e.lineBases, errs[2] = strconv.ParseInt(c[3], 10, 64)
		e.lineWidth, errs[3] = strconv.ParseInt(c[4], 10, 64)
		for _, er := range errs {
			if er != nil {
				return er
			}
		}
		fa.seqs[c[0]] = e
	}
	if len(fa.seqs) == 0 {
		return errors.New("empty fai")
	}
	return sc.Err()
}

// buildFai scans the FASTA once (like samtools faidx).
func (fa *Fasta) buildFai() error {
	r := bufio.NewReaderSize(io.NewSectionReader(fa.f, 0, fa.size), 4<<20)
	var off int64
	var name string
	var e faiEntry
	var lines []string
	inSeq, irregular := false, false
	flush := func() error {
		if inSeq {
			fa.seqs[name] = e
			lines = append(lines, fmt.Sprintf("%s\t%d\t%d\t%d\t%d", name, e.length, e.offset, e.lineBases, e.lineWidth))
		}
		return nil
	}
	lastShort := false
	for {
		line, err := r.ReadSlice('\n')
		if err == bufio.ErrBufferFull {
			return errors.New("FASTA 行过长，无法建立 .fai")
		}
		n := int64(len(line))
		if n == 0 && err != nil {
			break
		}
		if line[0] == '>' {
			flush()
			name = strings.Fields(string(line[1:]))[0]
			e = faiEntry{offset: off + n}
			inSeq, lastShort, irregular = true, false, false
		} else if inSeq {
			bases := int64(len(strings.TrimRight(string(line), "\r\n")))
			if e.lineBases == 0 {
				e.lineBases, e.lineWidth = bases, n
			} else if lastShort && bases > 0 {
				irregular = true
			} else if bases > e.lineBases {
				irregular = true
			}
			if bases < e.lineBases {
				lastShort = true
			}
			e.length += bases
			if irregular {
				return fmt.Errorf("FASTA 序列 %s 的行长度不一致，请用 samtools faidx 检查", name)
			}
		}
		off += n
		if err != nil {
			break
		}
	}
	flush()
	if len(fa.seqs) == 0 {
		return errors.New("不是有效的 FASTA 文件")
	}
	if fh, err := os.Create(fa.Path + ".fai"); err == nil {
		fh.WriteString(strings.Join(lines, "\n") + "\n")
		fh.Close()
	}
	return nil
}

func (fa *Fasta) lookup(name string) (faiEntry, bool) {
	if e, ok := fa.seqs[name]; ok {
		return e, true
	}
	if strings.HasPrefix(name, "chr") {
		e, ok := fa.seqs[name[3:]]
		return e, ok
	}
	e, ok := fa.seqs["chr"+name]
	return e, ok
}

// Fetch returns the bases of [start, end) (0-based); missing parts are 'N'.
func (fa *Fasta) Fetch(name string, start, end int64, buf []byte) []byte {
	buf = buf[:0]
	e, ok := fa.lookup(name)
	if !ok || e.lineBases == 0 {
		for i := start; i < end; i++ {
			buf = append(buf, 'N')
		}
		return buf
	}
	s, t := max(start, 0), min(end, e.length)
	if s < t {
		o0 := e.offset + s/e.lineBases*e.lineWidth + s%e.lineBases
		o1 := e.offset + (t-1)/e.lineBases*e.lineWidth + (t-1)%e.lineBases + 1
		raw := make([]byte, o1-o0)
		n, _ := fa.f.ReadAt(raw, o0)
		for _, c := range raw[:n] {
			if c != '\n' && c != '\r' {
				buf = append(buf, c)
			}
		}
	}
	for int64(len(buf)) < end-start {
		buf = append(buf, 'N')
	}
	return buf
}

// gcTable[c] = 1 for G/C, acgtTable[c] = 1 for A/C/G/T (any case).
var gcTable, acgtTable [256]uint8

func init() {
	for _, c := range "GCgc" {
		gcTable[c] = 1
	}
	for _, c := range "ACGTacgt" {
		acgtTable[c] = 1
	}
}

// isFastaName goes by the (lower-case) name of a file.
func isFastaName(s string) bool {
	s = strings.TrimSuffix(strings.TrimSuffix(s, ".gz"), ".bgz")
	return strings.HasSuffix(s, ".fa") || strings.HasSuffix(s, ".fasta") || strings.HasSuffix(s, ".fna")
}

// bgzipReader reads a file compressed with bgzip at offsets of its text.
type bgzipReader struct {
	f     io.ReaderAt
	size  int64
	at    []bgzipMark // where the blocks begin
	total int64       // length of the text

	mu    sync.Mutex
	z     inflater
	raw   []byte
	block int // the block in text, or -1
	text  []byte
}

type bgzipMark struct{ coff, uoff int64 }

// openBgzip finds the blocks of the file: in its .gzi index, or by going
// from block to block (each says how long it is, packed and unpacked).
func openBgzip(f io.ReaderAt, size int64, gzi string) (*bgzipReader, error) {
	r := &bgzipReader{f: f, size: size, block: -1}
	var h [22]byte // the last four bytes of a block and the header of the next
	if n, _ := f.ReadAt(h[4:], 0); n < 18 {
		return nil, io.ErrUnexpectedEOF
	}
	if _, _, err := bgzfHeader(h[4:]); err != nil {
		return nil, errors.New("这个 .gz 文件不是 bgzip 格式，不能随机读取；请先解压（gunzip），或用 bgzip 重新压缩")
	}
	if b, err := os.ReadFile(gzi); err == nil && len(b) >= 8 && uint64(len(b)-8)/16 == le64(b) {
		r.at = append(r.at, bgzipMark{})
		for b = b[8:]; len(b) >= 16; b = b[16:] {
			m := bgzipMark{int64(le64(b)), int64(le64(b[8:]))}
			if last := r.at[len(r.at)-1]; m.coff <= last.coff || m.uoff < last.uoff || m.coff >= size {
				r.at = nil // not the index of this file
				break
			}
			r.at = append(r.at, m)
		}
	}
	coff, uoff := int64(0), int64(0)
	if n := len(r.at); n > 0 {
		coff, uoff = r.at[n-1].coff, r.at[n-1].uoff
		r.at = r.at[:n-1]
		if _, err := f.ReadAt(h[4:], coff); err != nil && err != io.EOF {
			return nil, err
		}
	}
	for coff < size {
		bsize, _, err := bgzfHeader(h[4:])
		if err != nil || coff+int64(bsize) > size {
			return nil, fmt.Errorf("bgzip 文件在 %d 处损坏或不完整", coff)
		}
		r.at = append(r.at, bgzipMark{coff, uoff})
		coff += int64(bsize)
		if n, _ := f.ReadAt(h[:], coff-4); n < 4 {
			return nil, io.ErrUnexpectedEOF
		}
		uoff += int64(le32(h[:]))
	}
	r.total = uoff
	return r, nil
}

func (r *bgzipReader) ReadAt(p []byte, off int64) (n int, err error) {
	r.mu.Lock()
	defer r.mu.Unlock()
	i := sort.Search(len(r.at), func(i int) bool { return r.at[i].uoff > off }) - 1
	for ; n < len(p); i++ {
		if i < 0 || i >= len(r.at) || off+int64(n) >= r.total {
			return n, io.EOF
		}
		if i != r.block {
			end := r.size
			if i+1 < len(r.at) {
				end = r.at[i+1].coff
			}
			r.block = -1
			if k := int(end - r.at[i].coff); cap(r.raw) < k+inSlack {
				r.raw = make([]byte, k+inSlack)
			}
			raw := r.raw[:end-r.at[i].coff]
			if _, err := r.f.ReadAt(raw, r.at[i].coff); err != nil && err != io.EOF {
				return n, err
			}
			_, hlen, err := bgzfHeader(raw)
			if err != nil {
				return n, err
			}
			if r.text, err = r.z.inflateBlock(raw, hlen, r.text[:0], true); err != nil {
				return n, err
			}
			r.block = i
		}
		if k := off + int64(n) - r.at[i].uoff; k >= 0 && k < int64(len(r.text)) {
			n += copy(p[n:], r.text[k:])
		}
	}
	return n, nil
}

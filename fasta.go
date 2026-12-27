package main

import (
	"bufio"
	"errors"
	"fmt"
	"os"
	"strconv"
	"strings"
)

// Fasta gives random access to an uncompressed FASTA file through its .fai
// index (built in memory, and saved if possible, when missing).
type Fasta struct {
	Path string
	f    *os.File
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
	var head [2]byte
	if n, _ := f.ReadAt(head[:], 0); n == 2 && head[0] == 0x1f && head[1] == 0x8b {
		f.Close()
		return nil, errors.New("暂不支持压缩的 FASTA，请先解压 (gunzip)")
	}
	fa := &Fasta{Path: path, f: f, seqs: map[string]faiEntry{}}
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
	r := bufio.NewReaderSize(fa.f, 4<<20)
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

package main

// manifest.json: everything needed to recompute and check a result — input
// identity (file fingerprints and, on request, content digests of the file
// and of the records read), the reference sequence list, the complete
// counting policies (defaults written out), regions, parameters,
// definitions and a digest of the numeric content of every output file.
// Presentation (file compression, threads, the viewer's view, creation
// time) is kept apart from the numbers: digests are taken over the
// uncompressed text, and evidence also gets a digest without the columns
// that depend on the BGZF layout (record_id, mate_record).

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"fmt"
	"hash"
	"io"
	"os"
	"path/filepath"
	"runtime"
	"sort"
	"strings"
	"sync"
	"time"
)

const manifestFormat = "deptrace-manifest/2"

type Manifest struct {
	Format      string            `json:"format"`
	Tool        toolInfo          `json:"tool"`
	Command     []string          `json:"command"`
	Workdir     string            `json:"workdir,omitempty"`
	Created     string            `json:"created"`
	Coordinates string            `json:"coordinates"`
	Inputs      []inputInfo       `json:"inputs"`
	Reference   *referenceInfo    `json:"reference,omitempty"`
	Policies    map[string]Policy `json:"policies"`
	Regions     []RegionInfo      `json:"regions,omitempty"`
	Params      map[string]any    `json:"params,omitempty"`
	Definitions map[string]string `json:"definitions,omitempty"`
	Counts      map[string]uint64 `json:"counts,omitempty"`
	Outputs     []outputInfo      `json:"outputs"`
	Summary     map[string]any    `json:"summary,omitempty"`
	// not part of the result: how it was computed or shown
	Presentation map[string]any `json:"presentation,omitempty"`
}

type toolInfo struct {
	Name     string `json:"name"`
	Version  string `json:"version"`
	Contract string `json:"counting_contract"`
	Policy   string `json:"policy_format"`
	Go       string `json:"go"`
	Platform string `json:"platform"`
}

type inputInfo struct {
	Role         string     `json:"role"`
	Path         string     `json:"path"`
	AbsPath      string     `json:"abs_path"`
	Size         int64      `json:"size"`
	Mtime        string     `json:"mtime"`
	HeaderSHA256 string     `json:"header_sha256"`
	Samples      []string   `json:"samples,omitempty"`
	ReadGroups   int        `json:"read_groups"`
	SortOrder    string     `json:"sort_order,omitempty"`
	Index        *indexInfo `json:"index,omitempty"`
	// identity: "light" (size, mtime, header, index), "records" (+ digest of
	// the records read) or "file" (+ SHA-256 of the whole file)
	Identity   string       `json:"identity,omitempty"`
	FileSHA256 string       `json:"file_sha256,omitempty"`
	Records    *recordsInfo `json:"records,omitempty"`
}

// recordsInfo digests the alignment records themselves, independent of the
// BGZF blocks that hold them (recompression, re-blocking, a new index):
// SHA-256 over the SHA-256 of every record (its bytes after block_size),
// in file order, for the records in Scope.
type recordsInfo struct {
	Scope  string `json:"scope"`
	Count  int64  `json:"count"`
	SHA256 string `json:"sha256"`
}

type indexInfo struct {
	Path   string `json:"path"`
	Kind   string `json:"kind"`
	Size   int64  `json:"size"`
	SHA256 string `json:"sha256"`
}

type referenceInfo struct {
	Source    string    `json:"source"`
	Sequences int       `json:"sequences"`
	SQSHA256  string    `json:"sq_sha256"` // name, length and M5 of every @SQ line, in order
	Used      []seqInfo `json:"used,omitempty"`
}

type seqInfo struct {
	Name   string `json:"name"`
	Length int64  `json:"length"`
	M5     string `json:"m5,omitempty"`
}

// RegionInfo is a region in 0-based half-open coordinates; Region repeats
// it in the 1-based inclusive form used on the command line.
type RegionInfo struct {
	ID     int    `json:"id"`
	Name   string `json:"name,omitempty"`
	Chrom  string `json:"chrom"`
	Start  int64  `json:"start"`
	End    int64  `json:"end"`
	Region string `json:"region"`
}

type outputInfo struct {
	File          string `json:"file"`
	Kind          string `json:"kind,omitempty"`
	Bytes         int64  `json:"bytes"`
	Lines         int64  `json:"lines"`
	ContentSHA256 string `json:"content_sha256"`          // of the uncompressed text
	StableSHA256  string `json:"stable_sha256,omitempty"` // evidence without record_id and mate_record
}

func newManifest(cmd string, argv []string) *Manifest {
	wd, _ := os.Getwd()
	return &Manifest{
		Format:      manifestFormat,
		Tool:        toolInfo{Name: "DepthTrace", Version: version, Contract: countingContract, Policy: policyFormat, Go: runtime.Version(), Platform: runtime.GOOS + "/" + runtime.GOARCH},
		Command:     append([]string{"depthtrace"}, argv[1:]...),
		Workdir:     wd,
		Created:     time.Now().Format(time.RFC3339),
		Coordinates: "输出文件为 0-based 左闭右开（bedGraph、TSV 的 start/end），区域参数按 1-based 闭区间书写；region 字段给出 1-based 形式",
	}
}

func regionInfo(bf *BamFile, r Region, id int) RegionInfo {
	name := bf.Refs[r.Tid].Name
	return RegionInfo{ID: id, Name: r.Name, Chrom: name, Start: r.Start, End: r.End, Region: fmt.Sprintf("%s:%d-%d", name, r.Start+1, r.End)}
}

func fileSHA256(path string) (string, int64, error) {
	f, err := os.Open(path)
	if err != nil {
		return "", 0, err
	}
	defer f.Close()
	h := sha256.New()
	n, err := io.Copy(h, f)
	return hex.EncodeToString(h.Sum(nil)), n, err
}

// sqLines returns the @SQ name/length/M5 list of a BAM header.
func sqLines(bf *BamFile) []seqInfo {
	m5 := map[string]string{}
	for _, line := range strings.Split(bf.Header, "\n") {
		if !strings.HasPrefix(line, "@SQ") {
			continue
		}
		var sn, md string
		for _, f := range strings.Split(strings.TrimRight(line, "\r"), "\t")[1:] {
			switch {
			case strings.HasPrefix(f, "SN:"):
				sn = f[3:]
			case strings.HasPrefix(f, "M5:"):
				md = strings.ToLower(f[3:])
			}
		}
		if sn != "" && md != "" {
			m5[sn] = md
		}
	}
	out := make([]seqInfo, len(bf.Refs))
	for i, r := range bf.Refs {
		out[i] = seqInfo{Name: r.Name, Length: r.Len, M5: m5[r.Name]}
	}
	return out
}

func (m *Manifest) addInput(bf *BamFile) {
	abs, _ := filepath.Abs(bf.Path)
	h := sha256.New()
	io.WriteString(h, bf.Header)
	for _, r := range bf.Refs {
		fmt.Fprintf(h, "%s\t%d\n", r.Name, r.Len)
	}
	in := inputInfo{Role: "bam", Path: bf.Path, AbsPath: abs, Size: bf.Size, Mtime: bf.ModTime.UTC().Format(time.RFC3339Nano),
		HeaderSHA256: hex.EncodeToString(h.Sum(nil)), ReadGroups: bf.ReadGroups, SortOrder: bf.SortOrder}
	for _, line := range strings.Split(bf.Header, "\n") {
		if strings.HasPrefix(line, "@RG") {
			for _, f := range strings.Split(strings.TrimRight(line, "\r"), "\t") {
				if strings.HasPrefix(f, "SM:") && !contains(in.Samples, f[3:]) {
					in.Samples = append(in.Samples, f[3:])
				}
			}
		}
	}
	if bf.IdxPath != "" {
		if sum, n, err := fileSHA256(bf.IdxPath); err == nil {
			in.Index = &indexInfo{Path: bf.IdxPath, Kind: bf.IdxKind, Size: n, SHA256: sum}
		}
	}
	m.Inputs = append(m.Inputs, in)
	if m.Reference == nil {
		sq := sqLines(bf)
		h := sha256.New()
		for _, s := range sq {
			fmt.Fprintf(h, "%s\t%d\t%s\n", s.Name, s.Length, s.M5)
		}
		m.Reference = &referenceInfo{Source: "BAM 头部 @SQ", Sequences: len(sq), SQSHA256: hex.EncodeToString(h.Sum(nil))}
	}
}

// useSeqs lists the reference sequences the regions touch.
func (m *Manifest) useSeqs(bf *BamFile, tids []int) {
	if m.Reference == nil {
		return
	}
	sq := sqLines(bf)
	seen := map[int]bool{}
	sort.Ints(tids)
	for _, t := range tids {
		if !seen[t] && t >= 0 && t < len(sq) {
			seen[t] = true
			m.Reference.Used = append(m.Reference.Used, sq[t])
		}
	}
}

func contains(a []string, s string) bool {
	for _, x := range a {
		if x == s {
			return true
		}
	}
	return false
}

// contentDigest hashes the uncompressed text of a (possibly BGZF) file.
func contentDigest(path string) (sum string, lines int64, err error) {
	f, err := os.Open(path)
	if err != nil {
		return "", 0, err
	}
	defer f.Close()
	var r io.Reader = bufio.NewReaderSize(f, 1<<20)
	if strings.HasSuffix(path, ".gz") {
		zr, err := gzip.NewReader(r)
		if err != nil {
			return "", 0, err
		}
		defer zr.Close()
		r = zr
	}
	h := sha256.New()
	buf := make([]byte, 1<<20)
	for {
		n, e := r.Read(buf)
		h.Write(buf[:n])
		for _, c := range buf[:n] {
			if c == '\n' {
				lines++
			}
		}
		if e == io.EOF {
			break
		}
		if e != nil {
			return "", 0, e
		}
	}
	return hex.EncodeToString(h.Sum(nil)), lines, nil
}

// hashWriter digests the uncompressed text while it is written, so the
// manifest need not read the outputs again.
type hashWriter struct {
	w     io.Writer
	h     hash.Hash
	n     int64
	lines int64
	z     inflater // see writeZipped
	text  []byte
}

func newHashWriter(w io.Writer) *hashWriter { return &hashWriter{w: w, h: sha256.New()} }

func (hw *hashWriter) Write(p []byte) (int, error) {
	hw.digest(p)
	return hw.w.Write(p)
}

func (hw *hashWriter) digest(p []byte) {
	hw.h.Write(p)
	hw.n += int64(len(p))
	hw.lines += int64(bytes.Count(p, []byte{'\n'}))
}

// writeZipped writes text that comes in BGZF blocks, with inSlack bytes behind
// them. What is digested is what the blocks contain.
func (hw *hashWriter) writeZipped(z []byte) error {
	bw, ok := hw.w.(*bgzfWriter)
	if !ok {
		return fmt.Errorf("writeZipped: %T", hw.w)
	}
	if hw.text == nil {
		hw.text = make([]byte, window+maxBatch*bgzfMaxBlock)
	}
	var jobs [maxBatch]infJob
	for p := 0; p < len(z); {
		n, o := 0, window
		for ; n < maxBatch && p < len(z); n++ {
			size, hlen, err := bgzfHeader(z[p:])
			if err != nil {
				return err
			}
			foot := z[p+size-8 : p+size]
			l := int(le32(foot[4:]))
			jobs[n] = infJob{in: z[p+hlen : p+size-8], out: hw.text[o : o+l], crc: le32(foot), check: true}
			o += l
			p += size
		}
		hw.z.decode(jobs[:n])
		for i := range jobs[:n] {
			if err := jobs[i].err; err != nil {
				return err
			}
		}
		hw.digest(hw.text[window:o])
	}
	bw.writeBlocks(z)
	return nil
}

func (hw *hashWriter) sum() string { return hex.EncodeToString(hw.h.Sum(nil)) }

// digests of outputs taken while they were written (several viewer exports
// may run at once)
var (
	digestMu sync.Mutex
	digested = map[string]*hashWriter{}
	stableOf = map[string]*stableHasher{}
)

func setDigest(path string, hw *hashWriter) {
	digestMu.Lock()
	digested[path] = hw
	digestMu.Unlock()
}

func setStable(path string, st *stableHasher) {
	digestMu.Lock()
	stableOf[path] = st
	digestMu.Unlock()
}

func takeDigest(path string) (*hashWriter, *stableHasher) {
	digestMu.Lock()
	defer digestMu.Unlock()
	hw, st := digested[path], stableOf[path]
	delete(digested, path)
	delete(stableOf, path)
	return hw, st
}

// stableHasher digests evidence rows without the columns that are BGZF
// virtual offsets (record_id, mate_record), so the same records read from
// a recompressed or re-blocked copy of the BAM give the same digest.
type stableHasher struct {
	h    hash.Hash
	part []byte // an incomplete line
	buf  []byte // to be digested
	drop []bool // by column
}

func newStableHasher() *stableHasher {
	cols := strings.Split(strings.TrimSpace(strings.TrimPrefix(evidHeader, "#")), "\t")
	drop := make([]bool, len(cols))
	for i, c := range cols {
		drop[i] = c == "record_id" || c == "mate_record"
	}
	return &stableHasher{h: sha256.New(), drop: drop}
}

func (s *stableHasher) Write(p []byte) (int, error) {
	n := len(p)
	for len(p) > 0 {
		i := bytes.IndexByte(p, '\n')
		if i < 0 {
			s.part = append(s.part, p...)
			break
		}
		line := p[:i]
		if len(s.part) > 0 {
			s.part = append(s.part, line...)
			line = s.part
		}
		s.line(line)
		s.part = s.part[:0]
		p = p[i+1:]
	}
	return n, nil
}

func (s *stableHasher) line(l []byte) {
	if len(l) > 0 && l[0] == '#' && !bytes.HasPrefix(l, []byte("#interval_ids")) {
		return // comments: the file name and policies, presentation
	}
	b := s.buf
	for i := 0; ; i++ {
		k := bytes.IndexByte(l, '\t')
		f := l
		if k >= 0 {
			f = l[:k]
		}
		if i >= len(s.drop) || !s.drop[i] {
			b = append(b, f...)
		}
		if k < 0 {
			break
		}
		b = append(b, '\t')
		l = l[k+1:]
	}
	s.buf = append(b, '\n')
	if len(s.buf) >= 32<<10 {
		s.h.Write(s.buf)
		s.buf = s.buf[:0]
	}
}

func (s *stableHasher) sum() string {
	if len(s.part) > 0 {
		s.line(s.part)
		s.part = nil
	}
	s.h.Write(s.buf)
	s.buf = nil
	return hex.EncodeToString(s.h.Sum(nil))
}

func (m *Manifest) addOutput(path, kind string) error {
	if hw, st := takeDigest(path); hw != nil {
		fi, err := os.Stat(path)
		if err != nil {
			return err
		}
		oi := outputInfo{File: path, Kind: kind, Bytes: fi.Size(), Lines: hw.lines, ContentSHA256: hw.sum()}
		if st != nil {
			oi.StableSHA256 = st.sum()
		}
		m.Outputs = append(m.Outputs, oi)
		return nil
	}
	st, err := os.Stat(path)
	if err != nil {
		return err
	}
	sum, lines, err := contentDigest(path)
	if err != nil {
		return err
	}
	name := path
	m.Outputs = append(m.Outputs, outputInfo{File: name, Kind: kind, Bytes: st.Size(), Lines: lines, ContentSHA256: sum})
	return nil
}

func (m *Manifest) write(path string) error {
	data, err := json.MarshalIndent(m, "", "  ")
	if err != nil {
		return err
	}
	return os.WriteFile(path, append(data, '\n'), 0o644)
}

func readManifest(path string) (*Manifest, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	var m Manifest
	if err := json.Unmarshal(data, &m); err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	if m.Format != manifestFormat && m.Format != "bamdepth-manifest/1" {
		return nil, fmt.Errorf("%s 不是 DepthTrace 清单（format=%q）", path, m.Format)
	}
	return &m, nil
}

// checkInputs compares a manifest's input fingerprints with the files now
// on disk and returns the differences (empty when they match).
func checkInputs(m *Manifest, files []*BamFile) []string {
	var diffs []string
	for i, in := range m.Inputs {
		if i >= len(files) {
			break
		}
		bf := files[i]
		var now Manifest
		now.addInput(bf)
		cur := now.Inputs[0]
		if cur.HeaderSHA256 != in.HeaderSHA256 {
			diffs = append(diffs, fmt.Sprintf("%s: BAM 头部（样本、参考序列列表）已改变", in.Path))
		}
		if cur.Size != in.Size {
			diffs = append(diffs, fmt.Sprintf("%s: 文件大小已改变（%d → %d 字节）", in.Path, in.Size, cur.Size))
		} else if cur.Mtime != in.Mtime {
			diffs = append(diffs, fmt.Sprintf("%s: 修改时间已改变（%s → %s）", in.Path, in.Mtime, cur.Mtime))
		}
		if in.Index != nil && cur.Index != nil && in.Index.SHA256 != cur.Index.SHA256 {
			diffs = append(diffs, fmt.Sprintf("%s: 索引文件已改变", in.Path))
		}
		if m.Reference != nil && now.Reference != nil && m.Reference.SQSHA256 != now.Reference.SQSHA256 {
			diffs = append(diffs, fmt.Sprintf("%s: 参考序列列表（@SQ 名称、长度、M5）已改变", in.Path))
		}
	}
	return diffs
}

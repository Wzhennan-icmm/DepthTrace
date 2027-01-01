package main

// selftest: does this program, on this machine, compute what it should?
//
// It writes a small simulated BAM, counts the expected depth from the
// simulated alignments with a few plain loops that share nothing with the
// engine, and then runs this same executable the way a user would: index,
// depth, compare, evidence, figures, intervals, replay, verify, scan, cohort,
// bamdiff and the viewer. Every number is compared with the expected one; a
// digest over the numeric tables shows that the results are the same, byte
// for byte, as on the platform the release was made on.

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"embed"
	"encoding/binary"
	"encoding/hex"
	"encoding/json"
	"encoding/xml"
	"errors"
	"flag"
	"fmt"
	"io"
	"math/rand"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"runtime"
	"slices"
	"sort"
	"strconv"
	"strings"
	"time"
)

// selftestDigest is the digest of the numeric tables; TestSelftest reports
// the new one when an output format changes.
const selftestDigest = "a9516b0e973ee246"

// ---------------------------------------------------------------- the data

var stRefs = []struct {
	name string
	len  int64
}{{"demo1", 40000}, {"demo2", 15000}}

type stRead struct {
	name  string
	tid   int
	pos   int64
	flag  uint16
	mapq  uint8
	cigar []uint32
	nm    int // NM tag; -1: none
	nh    int // NH tag; 0: none
	qual  []byte
	mtid  int
	mpos  int64
}

func stCig(v ...any) (c []uint32) {
	for i := 0; i < len(v); i += 2 {
		c = append(c, uint32(v[i].(int))<<4|uint32(v[i+1].(int)))
	}
	return
}

func (r *stRead) end() int64 {
	e := r.pos
	for _, c := range r.cigar {
		switch c & 15 {
		case cMatch, cEqual, cDiff, cDel, cRefSkip:
			e += int64(c >> 4)
		}
	}
	return e
}

// stReads simulates paired 100 bp reads at about 30×: a repeat whose reads
// have MAPQ 0, a deletion, a poorly covered place, duplicates, MAPQ 255,
// split reads, short insertions, deletions and introns, low base qualities,
// reads without NM or qualities.
func stReads() []stRead {
	r := rand.New(rand.NewSource(20260101))
	var out []stRead
	for tid, ref := range stRefs {
		pairs := int(ref.len * 30 / 200)
		for i := 0; i < pairs; i++ {
			ins := 150 + r.Int63n(140) // many mates overlap
			start := r.Int63n(ref.len - ins)
			if tid == 0 && start < 23000 && start+ins > 22400 && r.Intn(20) > 0 {
				continue // deletion
			}
			if tid == 0 && start > 26000 && start < 27000 && r.Intn(3) > 0 {
				continue // poorly covered
			}
			name := fmt.Sprintf("p%d_%d", tid, i)
			mapq, nh := uint8(60), 0
			if tid == 0 && start >= 12000 && start < 14000 {
				mapq, nh = 0, 2
			} else if x := r.Intn(100); x < 5 {
				mapq = 255
			} else if x < 12 {
				mapq = uint8(r.Intn(30))
			}
			var dup uint16
			if r.Intn(20) == 0 {
				dup = fDup
			}
			if r.Intn(100) == 0 {
				dup |= fQCFail
			}
			two := [2]stRead{}
			for m := range two {
				q := &two[m]
				*q = stRead{name: name, tid: tid, mapq: mapq, nh: nh, nm: r.Intn(4), mtid: tid, flag: dup | fPaired | 0x42}
				q.pos = start
				if m == 1 {
					q.pos, q.flag = start+ins-100, dup|fPaired|0x92
				} else {
					q.flag |= 0x20
				}
				k := 20 + r.Intn(60)
				switch r.Intn(12) {
				case 0:
					q.cigar = stCig(k, cMatch, 3, cIns, 97-k, cMatch)
					q.nm += 3
				case 1:
					q.cigar = stCig(k, cMatch, 1+r.Intn(8), cDel, 100-k, cMatch)
					q.nm += int(q.cigar[1] >> 4)
				case 2:
					q.cigar = stCig(k, cMatch, 200+r.Intn(200), cRefSkip, 100-k, cMatch)
				case 3:
					q.cigar = stCig(k/3, cSoft, 100-k/3, cMatch)
				default:
					q.cigar = stCig(100, cMatch)
				}
				if q.end() > ref.len {
					q.cigar = stCig(100, cMatch)
				}
				if r.Intn(50) == 0 {
					q.nm = -1
				}
				if r.Intn(100) > 0 {
					q.qual = make([]byte, 100)
					v := byte(20 + r.Intn(20))
					for j := range q.qual {
						if r.Intn(6) == 0 {
							v = byte(2 + r.Intn(39))
						}
						q.qual[j] = v
					}
				}
			}
			two[0].mpos, two[1].mpos = two[1].pos, two[0].pos
			out = append(out, two[0], two[1])
			if r.Intn(40) == 0 { // the other part of a split read
				s := two[0]
				s.flag |= fSupp
				s.pos = r.Int63n(ref.len - 100)
				s.cigar = stCig(60, 5, 40, cMatch)
				if s.qual != nil {
					s.qual = s.qual[60:]
				}
				out = append(out, s)
			}
			if nh == 2 && r.Intn(2) == 0 {
				s := two[1]
				s.flag |= fSecondary
				s.pos, s.cigar, s.qual = 30000+r.Int63n(2000), stCig(100, cMatch), nil
				out = append(out, s)
			}
		}
	}
	stSort(out)
	return out
}

func stSort(v []stRead) {
	sort.SliceStable(v, func(i, j int) bool {
		if v[i].tid != v[j].tid {
			return v[i].tid < v[j].tid
		}
		return v[i].pos < v[j].pos
	})
}

// stSecond is the "other workflow": some reads moved, some lost.
func stSecond(v []stRead) []stRead {
	var out []stRead
	for _, r := range v {
		if r.tid == 1 && r.flag&(fSecondary|fSupp) == 0 {
			var n int
			fmt.Sscanf(r.name, "p1_%d", &n)
			switch {
			case n%25 == 0:
				continue
			case n%25 == 1:
				r.pos, r.mpos = (r.pos+3000)%(stRefs[1].len-1200), (r.mpos+3000)%(stRefs[1].len-1200)
			}
		}
		out = append(out, r)
	}
	stSort(out)
	return out
}

func stWrite(path, sample string, reads []stRead) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := newBGZFWriter(f, 1)
	le := binary.LittleEndian
	text := "@HD\tVN:1.6\tSO:coordinate\n"
	for _, r := range stRefs {
		text += fmt.Sprintf("@SQ\tSN:%s\tLN:%d\n", r.name, r.len)
	}
	text += "@RG\tID:1\tSM:" + sample + "\n"
	b := le.AppendUint32([]byte("BAM\x01"), uint32(len(text)))
	b = le.AppendUint32(append(b, text...), uint32(len(stRefs)))
	for _, r := range stRefs {
		b = le.AppendUint32(b, uint32(len(r.name)+1))
		b = le.AppendUint32(append(append(b, r.name...), 0), uint32(r.len))
	}
	for i := range reads {
		r := &reads[i]
		lseq := 0
		for _, c := range r.cigar {
			switch c & 15 {
			case cMatch, cEqual, cDiff, cIns, cSoft:
				lseq += int(c >> 4)
			}
		}
		x := make([]byte, 32)
		le.PutUint32(x[0:], uint32(r.tid))
		le.PutUint32(x[4:], uint32(r.pos))
		x[8], x[9] = byte(len(r.name)+1), r.mapq
		le.PutUint16(x[12:], uint16(len(r.cigar)))
		le.PutUint16(x[14:], r.flag)
		le.PutUint32(x[16:], uint32(lseq))
		le.PutUint32(x[20:], uint32(r.mtid))
		le.PutUint32(x[24:], uint32(r.mpos))
		x = append(append(x, r.name...), 0)
		for _, c := range r.cigar {
			x = le.AppendUint32(x, c)
		}
		for j := 0; j < (lseq+1)/2; j++ {
			x = append(x, 0x12)
		}
		for j := 0; j < lseq; j++ {
			if r.qual == nil {
				x = append(x, 0xff)
			} else {
				x = append(x, r.qual[j])
			}
		}
		if r.nm >= 0 {
			x = append(x, 'N', 'M', 'C', byte(r.nm))
		}
		if r.nh > 0 {
			x = append(x, 'N', 'H', 'C', byte(r.nh))
		}
		b = append(le.AppendUint32(b, uint32(len(x))), x...)
	}
	if _, err := w.Write(b); err != nil {
		return err
	}
	return w.Close()
}

// ------------------------------------------------------------ expectation

// stPasses: the filter conditions, one after the other as documented.
func stPasses(r *stRead, f Filter) bool {
	aligned, gaps, gapLen, query := 0, 0, 0, 0
	for _, c := range r.cigar {
		n := int(c >> 4)
		switch c & 15 {
		case cMatch, cEqual, cDiff:
			aligned += n
			query += n
		case cIns:
			query += n
			gaps++
			gapLen += n
		case cDel:
			gaps++
			gapLen += n
		}
	}
	if r.flag&(fUnmapped|f.Excl) != 0 || r.flag&f.Incl != f.Incl {
		return false
	}
	if f.Primary && r.flag&(fSecondary|fSupp) != 0 {
		return false
	}
	if f.MinMapQ > 0 || f.Unique {
		if r.mapq == 255 {
			if f.MapQ255Drop {
				return false
			}
		} else if int(r.mapq) < f.MinMapQ {
			return false
		}
	}
	if f.Unique && (r.mapq == 0 || r.flag&fSecondary != 0 || r.nh > 1) {
		return false
	}
	if f.MinLen > 0 && query < f.MinLen {
		return false
	}
	if f.MinIdent > 0 {
		if r.nm < 0 {
			if f.NoIdentDrop {
				return false
			}
		} else if float64(aligned-(r.nm-gapLen))/float64(aligned+gaps) < f.MinIdent {
			return false
		}
	}
	if f.MinBaseQ > 0 && r.qual == nil && f.NoQualDrop {
		return false
	}
	return true
}

// stCount returns, for every read, the reference positions it adds to the
// depth under rule f. With "mate overlap once" the later mate of a pair does
// not count what the earlier one has counted.
func stCount(reads []stRead, f Filter) [][]int64 {
	out := make([][]int64, len(reads))
	first := map[string]map[int64]bool{}
	for i := range reads {
		r := &reads[i]
		if !stPasses(r, f) {
			continue
		}
		p, q := r.pos, 0
		var v []int64
		for _, c := range r.cigar {
			for n := c >> 4; n > 0; n-- {
				switch c & 15 {
				case cMatch, cEqual, cDiff:
					if f.MinBaseQ == 0 || r.qual == nil || int(r.qual[q]) >= f.MinBaseQ {
						v = append(v, p)
					}
					p++
					q++
				case cIns, cSoft:
					q++
				case cDel:
					if f.CountDel {
						v = append(v, p)
					}
					p++
				case cRefSkip:
					p++
				}
			}
		}
		if f.NoOverlap && r.flag&(fSecondary|fSupp) == 0 {
			if seen, ok := first[r.name]; ok {
				v = slices.DeleteFunc(v, func(x int64) bool { return seen[x] })
			} else {
				seen = make(map[int64]bool, len(v))
				for _, x := range v {
					seen[x] = true
				}
				first[r.name] = seen
			}
		}
		out[i] = v
	}
	return out
}

func stDepth(reads []stRead, counts [][]int64) [][]int32 {
	d := make([][]int32, len(stRefs))
	for t, r := range stRefs {
		d[t] = make([]int32, r.len)
	}
	for i, v := range counts {
		for _, x := range v {
			d[reads[i].tid][x]++
		}
	}
	return d
}

// stCram are small CRAM files that samtools wrote (testdata/cram_gen.py),
// with their reference and the same alignments as a BAM file.
//
//go:embed testdata/cram/restored.bam testdata/cram/small.v30.cram testdata/cram/small.archive.cram testdata/cram/ref.fa
var stCram embed.FS

// stRules are the rules checked, as compare writes them and as options.
var stRules = []struct{ spec, opts string }{
	{"default", ""},
	{"q=30", "-q 30"},
	{"q=30,mapq255=drop", "-q 30 -mapq255 drop"},
	{"P", "-P"},
	{"u", "-u"},
	{"J", "-J"},
	{"s", "-s"},
	{"bq=20", "-bq 20"},
	{"bq=20,noqual=drop,x=0", "-bq 20 -noqual drop -x 0"},
	{"minid=0.97", "-minid 0.97"},
	{"minid=97,noid=drop,minlen=90", "-minid 97 -noid drop -minlen 90"},
	{"q=20,P,J,s,bq=15", "-q 20 -P -J -s -bq 15"},
}

// ---------------------------------------------------------------- running

type selfTest struct {
	exe, dir string
	threads  int
	env      []string
	failed   int
	checks   int
	sum      map[string]string // digests of numeric tables
	log      bytes.Buffer
	said     []string // output of the commands that failed
	en       bool
	report   []stStep
}

type stStep struct {
	Name   string  `json:"name"`
	OK     bool    `json:"ok"`
	Detail string  `json:"detail"`
	Sec    float64 `json:"seconds"`
}

func (t *selfTest) tr(zh, en string) string {
	if t.en {
		return en
	}
	return zh
}

// run starts this program and returns what it printed; code is its exit code.
func (t *selfTest) run(args ...string) (string, int, error) {
	c := exec.Command(t.exe, args...)
	c.Dir, c.Env = t.dir, t.env
	b, err := c.CombinedOutput()
	fmt.Fprintf(&t.log, "$ depthtrace %s\n%s\n", strings.Join(args, " "), b)
	var ee *exec.ExitError
	if errors.As(err, &ee) {
		return string(b), ee.ExitCode(), nil
	}
	return string(b), 0, err
}

func (t *selfTest) ok(args ...string) error {
	if slices.Contains([]string{"depth", "compare", "scan", "cohort", "bamdiff", "intervals", "figure", "replay", "index"}, args[0]) {
		args = append(args, "-t", strconv.Itoa(t.threads))
	}
	out, code, err := t.run(args...)
	if err != nil {
		return err
	}
	if code != 0 {
		return fmt.Errorf("%s: exit code %d: %s", args[0], code, lastLine(out))
	}
	return nil
}

func lastLine(s string) string {
	s = strings.TrimSpace(s)
	return s[strings.LastIndexByte(s, '\n')+1:]
}

func (t *selfTest) step(zh, en string, f func() (string, error)) {
	t0, mark0 := time.Now(), t.log.Len()
	msg, err := func() (m string, err error) {
		defer func() {
			if x := recover(); x != nil {
				err = fmt.Errorf("panic: %v", x)
			}
		}()
		return f()
	}()
	name := t.tr(zh, en)
	st := stStep{Name: name, OK: err == nil, Detail: msg, Sec: time.Since(t0).Seconds()}
	mark := t.tr("通过", "OK  ")
	if err != nil {
		mark, st.Detail = t.tr("失败", "FAIL"), err.Error()
		t.failed++
		l := t.log.String()[mark0:] // what the last commands of this step said
		if i := strings.LastIndex(l, "$ depthtrace"); i > 0 {
			l = l[i:]
		}
		t.said = append(t.said, l)
	}
	t.report = append(t.report, st)
	fmt.Printf("  %s  %s", mark, name)
	if st.Detail != "" {
		fmt.Printf("  %s", st.Detail)
	}
	fmt.Println()
}

func (t *selfTest) expect(what string, got, want any) error {
	t.checks++
	if g, w := fmt.Sprint(got), fmt.Sprint(want); g != w {
		if len(g)+len(w) > 300 {
			return fmt.Errorf("%s: %s", what, t.tr("与预期不同", "differs from the expected values"))
		}
		return fmt.Errorf("%s: %s %s, %s %s", what, t.tr("得到", "got"), g, t.tr("应为", "expected"), w)
	}
	return nil
}

func (t *selfTest) read(name string) ([]byte, error) {
	b, err := os.ReadFile(filepath.Join(t.dir, filepath.FromSlash(name)))
	if err != nil || !strings.HasSuffix(name, ".gz") {
		return b, err
	}
	z, err := gzip.NewReader(bytes.NewReader(b)) // the standard library, not our own decoder
	if err != nil {
		return nil, err
	}
	return io.ReadAll(z)
}

// table reads a TSV: the comment line right above the data names the
// columns. Its rows go into the digest.
func (t *selfTest) table(name string) (head map[string]int, rows [][]string, err error) {
	b, err := t.read(name)
	if err != nil {
		return nil, nil, err
	}
	head = map[string]int{}
	h := sha256.New()
	sc := bufio.NewScanner(bytes.NewReader(b))
	sc.Buffer(nil, 1<<24)
	for sc.Scan() {
		l := sc.Text()
		if strings.HasPrefix(l, "track") || strings.HasPrefix(l, "# ") || l == "#" {
			continue
		}
		io.WriteString(h, l+"\n")
		f := strings.Split(l, "\t")
		if strings.HasPrefix(l, "#") {
			for i, x := range f {
				head[strings.TrimPrefix(x, "#")] = i
			}
			continue
		}
		rows = append(rows, f)
	}
	t.sum[name] = hex.EncodeToString(h.Sum(nil))
	return head, rows, sc.Err()
}

func runSelftest(args []string) int {
	fs := flag.NewFlagSet("selftest", flag.ExitOnError)
	threads := addThreadsFlag(fs)
	keep := fs.String("keep", "", "把测试数据和全部结果留在这个目录（默认用临时目录，结束后删除）")
	asJSON := fs.String("json", "", "把结果写成 JSON 文件")
	noGUI := fs.Bool("no-gui", false, "不测试图形界面的服务（不监听端口）")
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace selftest [-keep 目录] [-json report.json] [-no-gui]

在本机核对这个程序：生成一份小的模拟 BAM，用独立的简单循环算出应有的深度，再像用户一样依次运行
index、depth、compare、evidence、figure、intervals、replay、verify、scan、cohort、bamdiff 和图形界面，
逐项对照；另用附带的小 CRAM 文件核对 CRAM 读取。数据是合成的，不需要网络，也不读取你的文件。全部通过时退出码为 0。`)
		fs.PrintDefaults()
	}
	localize(fs, "selftest")
	fs.Parse(args)
	if err := useThreads(threads); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	t := &selfTest{threads: *threads, sum: map[string]string{}, en: english()}
	fail := func(err error) int { fmt.Fprintln(os.Stderr, t.tr("错误:", "error:"), err); return 1 }
	var err error
	if t.exe, err = os.Executable(); err != nil {
		return fail(err)
	}
	if e := getenv("SELFTEST_EXE"); e != "" { // a script that starts this program, for instance in an emulator
		t.exe = e
	}
	if *keep != "" {
		if err := os.MkdirAll(*keep, 0o755); err != nil {
			return fail(err)
		}
		t.dir, _ = filepath.Abs(*keep)
	} else {
		if t.dir, err = os.MkdirTemp("", "depthtrace_selftest_"); err != nil {
			return fail(err)
		}
		defer os.RemoveAll(t.dir)
	}
	// the viewer keeps its token in the user's settings: not in this test
	t.env = append(os.Environ(), "HOME="+t.dir, "XDG_CONFIG_HOME="+t.dir, "AppData="+t.dir, "DEPTHTRACE_CPUPROFILE=")
	cpu := t.tr("通用代码", "portable code")
	if useAsm {
		cpu = loopsName
	}
	fmt.Printf("DepthTrace %s  %s/%s  %s  %d %s\n\n", version, runtime.GOOS, runtime.GOARCH, cpu, t.threads, t.tr("线程", "threads"))
	t0 := time.Now()
	t.all(!*noGUI)
	names := make([]string, 0, len(t.sum))
	for n := range t.sum {
		names = append(names, n)
	}
	sort.Strings(names)
	h := sha256.New()
	for _, n := range names {
		fmt.Fprintf(h, "%s %s\n", n, t.sum[n])
	}
	digest := hex.EncodeToString(h.Sum(nil))[:16]
	if t.failed == 0 {
		t.step("与发布平台逐字节一致", "same bytes as on the release platform", func() (string, error) {
			if digest != selftestDigest {
				return "", fmt.Errorf("%s (%s, %s %s)", t.tr("数值表的摘要不同", "digest of the numeric tables differs"), digest, t.tr("应为", "expected"), selftestDigest)
			}
			return fmt.Sprintf(t.tr("%d 个数值表，摘要 %s", "%d numeric tables, digest %s"), len(names), digest), nil
		})
	}
	if *keep != "" {
		os.WriteFile(filepath.Join(t.dir, "selftest.log"), t.log.Bytes(), 0o644)
	}
	if *asJSON != "" {
		b, _ := json.MarshalIndent(map[string]any{"version": version, "os": runtime.GOOS, "arch": runtime.GOARCH, "code": cpu, "threads": t.threads,
			"ok": t.failed == 0, "checks": t.checks, "digest": digest, "expected_digest": selftestDigest, "steps": t.report, "tables": t.sum}, "", "  ")
		if err := os.WriteFile(*asJSON, append(b, '\n'), 0o644); err != nil {
			return fail(err)
		}
	}
	fmt.Println()
	if t.failed > 0 {
		for _, l := range t.said {
			fmt.Fprint(os.Stderr, l)
		}
		fmt.Printf(t.tr("%d 项失败。请把以上输出（或 -keep 目录中的 selftest.log）发给开发者。\n", "%d steps failed. Please report the output above (or selftest.log in the -keep directory).\n"), t.failed)
		return 1
	}
	fmt.Printf(t.tr("全部通过（%d 项核对，%.1f 秒）。\n", "All passed (%d checks, %.1f s).\n"), t.checks, time.Since(t0).Seconds())
	return 0
}

func (t *selfTest) all(gui bool) {
	reads := stReads()
	second := stSecond(reads)
	var nCounted int
	t.step("写测试数据、建索引", "write test data, index", func() (string, error) {
		if err := stWrite(filepath.Join(t.dir, "demo.bam"), "demo", reads); err != nil {
			return "", err
		}
		if err := stWrite(filepath.Join(t.dir, "second.bam"), "second", second); err != nil {
			return "", err
		}
		gff := "##gff-version 3\n"
		for i, g := range [][3]int{{0, 11001, 15000}, {0, 21001, 24000}, {1, 5001, 9000}} {
			ref := stRefs[g[0]].name
			gff += fmt.Sprintf("%s\tt\tgene\t%d\t%d\t.\t+\t.\tID=g%d;Name=GENE%d\n%s\tt\tmRNA\t%d\t%d\t.\t+\t.\tID=t%d;Parent=g%d\n", ref, g[1], g[2], i+1, i+1, ref, g[1], g[2], i+1, i+1)
			for _, e := range [][2]int{{g[1], g[1] + 799}, {g[2] - 999, g[2]}} {
				gff += fmt.Sprintf("%s\tt\texon\t%d\t%d\t.\t+\t.\tParent=t%d\n%s\tt\tCDS\t%d\t%d\t.\t+\t0\tParent=t%d\n", ref, e[0], e[1], i+1, ref, e[0], e[1], i+1)
			}
		}
		if err := os.WriteFile(filepath.Join(t.dir, "genes.gff3"), []byte(gff), 0o644); err != nil {
			return "", err
		}
		// overlapping and unnamed targets, one base, two contigs
		if err := os.WriteFile(filepath.Join(t.dir, "targets.bed"), []byte("demo1\t11000\t15000\trepeat\ndemo1\t12500\t13500\t\ndemo1\t22000\t23500\tdeletion\ndemo1\t39999\t40000\tlast\ndemo2\t0\t15000\tdemo2\n"), 0o644); err != nil {
			return "", err
		}
		if err := t.ok("index", "demo.bam", "second.bam"); err != nil {
			return "", err
		}
		return fmt.Sprintf(t.tr("%d 条比对", "%d alignments"), len(reads)), nil
	})
	t.step("逐碱基深度", "depth of every base", func() (string, error) {
		for i, rl := range stRules {
			p, err := ParsePolicy(rl.spec, "")
			if err != nil {
				return "", err
			}
			f, err := p.Filter()
			if err != nil {
				return "", err
			}
			want := stDepth(reads, stCount(reads, f))
			args := append([]string{"depth", "-i", "demo.bam", "-a", "-w", "1000", "-o", "d"}, strings.Fields(rl.opts)...)
			if err := t.ok(args...); err != nil {
				return "", err
			}
			_, rows, err := t.table("d.site.gz")
			if err != nil {
				return "", err
			}
			k := 0
			for tid, d := range want {
				var sum int64
				for x, v := range d {
					if k >= len(rows) || rows[k][0] != stRefs[tid].name || rows[k][1] != strconv.Itoa(x+1) || rows[k][2] != strconv.Itoa(int(v)) {
						return "", fmt.Errorf("%s %s:%d: %s %v, %s %d", rl.spec, stRefs[tid].name, x+1, t.tr("得到", "got"), rows[min(k, len(rows)-1)], t.tr("应为", "expected"), v)
					}
					k++
					sum += int64(v)
				}
				nCounted += len(d)
				t.checks += len(d)
				head, st, err := t.table("d.chr.stat.gz")
				if err != nil {
					return "", err
				}
				if err := t.expect(rl.spec+" TotalDepth", st[tid][head["TotalDepth"]], sum); err != nil {
					return "", err
				}
			}
			if _, _, err := t.table("d.win.stat.gz"); err != nil {
				return "", err
			}
			for _, n := range []string{"d.site.gz", "d.chr.stat.gz", "d.win.stat.gz"} { // keep one digest per rule
				t.sum[fmt.Sprintf("rule%02d/%s", i, n)] = t.sum[n]
				delete(t.sum, n)
			}
		}
		return fmt.Sprintf(t.tr("%d 套规则 × %d bp", "%d rules × %d bp"), len(stRules), nCounted/len(stRules)), nil
	})

	const T = 20
	pa, _ := ParsePolicy("default", "A")
	pb, _ := ParsePolicy("q=30,P,s,bq=15", "B")
	fa, _ := pa.Filter()
	fb, _ := pb.Filter()
	ca, cb := stCount(reads, fa), stCount(reads, fb)
	da, db := stDepth(reads, ca), stDepth(reads, cb)
	type total struct{ a, b, aOnly, bOnly, counting, lost, gained, evid int64 }
	expect := func(tid int, s, e int64) (x total) {
		in := func(v []int64) (n int64) {
			for _, p := range v {
				if p >= s && p < e {
					n++
				}
			}
			return
		}
		for i := range reads {
			if reads[i].tid != tid {
				continue
			}
			na, nb := in(ca[i]), in(cb[i])
			x.a += na
			x.b += nb
			passA, passB := stPasses(&reads[i], fa), stPasses(&reads[i], fb)
			switch {
			case passA && passB:
				x.counting += na - nb
			case passA:
				x.aOnly += na
			case passB:
				x.bOnly += nb
			}
			if !slices.Equal(ca[i], cb[i]) && (na > 0 || nb > 0) {
				same := true
				for _, v := range [2][2][]int64{{ca[i], cb[i]}, {cb[i], ca[i]}} {
					for _, p := range v[0] {
						if p >= s && p < e && !slices.Contains(v[1], p) {
							same = false
						}
					}
				}
				if !same {
					x.evid++
				}
			}
		}
		for p := s; p < e; p++ {
			if da[tid][p] >= T && db[tid][p] < T {
				x.lost++
			}
			if da[tid][p] < T && db[tid][p] >= T {
				x.gained++
			}
		}
		return
	}
	targets := []struct {
		tid  int
		s, e int64
	}{{0, 11000, 15000}, {0, 12500, 13500}, {0, 22000, 23500}, {0, 39999, 40000}, {1, 0, 15000}}
	t.step("两套规则对比、原因与证据", "two rules, reasons, evidence", func() (string, error) {
		if err := t.ok("compare", "-i", "demo.bam", "-b", "targets.bed", "-A", "default", "-B", "q=30,P,s,bq=15", "-T", "20", "-tracks", "all", "-gz", "no", "-evidence", "-o", "cmp"); err != nil {
			return "", err
		}
		h, rows, err := t.table("cmp/intervals.tsv")
		if err != nil {
			return "", err
		}
		if err := t.expect("intervals", len(rows), len(targets)); err != nil {
			return "", err
		}
		var byRow, byUnion total
		plus := func(x *total, y total) {
			x.a, x.b, x.aOnly, x.bOnly, x.counting = x.a+y.a, x.b+y.b, x.aOnly+y.aOnly, x.bOnly+y.bOnly, x.counting+y.counting
			x.lost, x.gained, x.evid = x.lost+y.lost, x.gained+y.gained, x.evid+y.evid
		}
		line := func(h map[string]int, r []string) string {
			var v []string
			for _, c := range []string{"A_sum", "B_sum", "A_only_bases", "B_only_bases", "counting_bases", "lost_20", "gained_20"} {
				v = append(v, r[h[c]])
			}
			return strings.Join(v, " ")
		}
		want := func(x total) string {
			return fmt.Sprint(x.a, x.b, x.aOnly, x.bOnly, x.counting, x.lost, x.gained)
		}
		for i, g := range targets {
			x := expect(g.tid, g.s, g.e)
			plus(&byRow, x)
			if i != 1 { // lies within the first
				plus(&byUnion, x)
			}
			if err := t.expect(fmt.Sprintf("interval %d", i+1), line(h, rows[i]), want(x)); err != nil {
				return "", err
			}
		}
		h, rows, err = t.table("cmp/totals.tsv")
		if err != nil {
			return "", err
		}
		if err := t.expect("by_row", line(h, rows[0]), want(byRow)); err != nil {
			return "", err
		}
		if err := t.expect("by_union", line(h, rows[1]), want(byUnion)); err != nil {
			return "", err
		}
		if _, _, err := t.table("cmp/reasons.tsv"); err != nil {
			return "", err
		}
		h, rows, err = t.table("cmp/evidence.tsv")
		if err != nil {
			return "", err
		}
		if err := t.expect("evidence", len(rows), byUnion.evid); err != nil {
			return "", err
		}
		for _, n := range []string{"depth_A", "depth_B", "depth_delta"} {
			if _, _, err := t.table("cmp/" + n + ".bedGraph"); err != nil {
				return "", err
			}
		}
		return fmt.Sprintf("Δ = %d, %s %d", byUnion.a-byUnion.b, t.tr("证据", "evidence"), len(rows)), nil
	})
	t.step("阈值变化区间", "threshold intervals", func() (string, error) {
		if err := t.ok("intervals", "-manifest", "cmp/manifest.json", "-state", "all", "-g", "genes.gff3", "-o", "flips.bed"); err != nil {
			return "", err
		}
		h, rows, err := t.table("flips.bed")
		if err != nil {
			return "", err
		}
		seen := make([]map[int64]string, len(stRefs))
		for i := range seen {
			seen[i] = map[int64]string{}
		}
		n := 0
		for _, r := range rows {
			tid := slices.IndexFunc(stRefs, func(x struct {
				name string
				len  int64
			}) bool {
				return x.name == r[0]
			})
			s, _ := strconv.ParseInt(r[1], 10, 64)
			e, _ := strconv.ParseInt(r[2], 10, 64)
			for p := s; p < e; p++ {
				seen[tid][p] = r[h["state"]]
				n++
			}
		}
		union := 0
		for i, g := range targets {
			if i == 1 {
				continue
			}
			for p := g.s; p < g.e; p++ {
				a, b := da[g.tid][p] >= T, db[g.tid][p] >= T
				want := map[[2]bool]string{{true, true}: "always_sufficient", {true, false}: "newly_below", {false, true}: "newly_above", {false, false}: "always_low"}[[2]bool{a, b}]
				if seen[g.tid][p] != want {
					return "", fmt.Errorf("%s:%d: %s %q, %s %s", stRefs[g.tid].name, p+1, t.tr("得到", "got"), seen[g.tid][p], t.tr("应为", "expected"), want)
				}
				union++
			}
		}
		t.checks += union
		return fmt.Sprintf(t.tr("%d 段", "%d intervals"), len(rows)), t.expect("bases", n, union)
	})
	t.step("静态对比图 SVG / PDF", "static figure, SVG and PDF", func() (string, error) {
		if err := t.ok("figure", "-manifest", "cmp/manifest.json", "-R", "demo1:11001-15000", "-g", "genes.gff3", "-o", "fig.svg"); err != nil {
			return "", err
		}
		if err := t.ok("figure", "-manifest", "cmp/manifest.json", "-R", "demo1:11001-15000", "-g", "genes.gff3", "-o", "fig.pdf"); err != nil {
			return "", err
		}
		b, err := t.read("fig.svg")
		if err != nil {
			return "", err
		}
		d := xml.NewDecoder(bytes.NewReader(b))
		for {
			if _, err := d.Token(); err == io.EOF {
				break
			} else if err != nil {
				return "", fmt.Errorf("fig.svg: %w", err)
			}
		}
		if b, err = t.read("fig.pdf"); err != nil {
			return "", err
		}
		if !bytes.HasPrefix(b, []byte("%PDF-1.")) || !bytes.HasSuffix(bytes.TrimSpace(b), []byte("%%EOF")) {
			return "", errors.New("fig.pdf: not a complete PDF")
		}
		t.checks += 2
		_, _, err = t.table("fig.tsv")
		return "", err
	})
	t.step("复算与核对", "replay and verify", func() (string, error) {
		if err := t.ok("replay", "-manifest", "cmp/manifest.json"); err != nil {
			return "", err
		}
		if err := t.ok("verify", "-manifest", "cmp/manifest.json"); err != nil {
			return "", err
		}
		// a changed number must be noticed
		b, err := t.read("cmp/intervals.tsv")
		if err != nil {
			return "", err
		}
		p := filepath.Join(t.dir, "cmp", "intervals.tsv")
		if err := os.WriteFile(p, bytes.Replace(b, []byte("\t4000\t"), []byte("\t4001\t"), 1), 0o644); err != nil {
			return "", err
		}
		_, code, err := t.run("verify", "-manifest", "cmp/manifest.json")
		if err != nil {
			return "", err
		}
		if err := t.expect(t.tr("改动一个数字后 verify 的退出码", "exit code of verify after changing a number"), code, 1); err != nil {
			return "", err
		}
		return "", os.WriteFile(p, b, 0o644)
	})
	t.step("敏感性分析", "sensitivity analysis", func() (string, error) {
		if err := t.ok("compare", "-i", "demo.bam", "-R", "demo1", "-A", "u,minid=0.97,bq=20", "-sensitivity", "-T", "20", "-o", "sens"); err != nil {
			return "", err
		}
		b, err := t.read("sens/manifest.json")
		if err != nil {
			return "", err
		}
		var m struct {
			Summary struct {
				A int64 `json:"A_sum"`
				B int64 `json:"B_sum"`
				C struct {
					N *int64 `json:"positions_B_gt_A"`
				} `json:"sensitivity_check"`
			} `json:"summary"`
		}
		if err := json.Unmarshal(b, &m); err != nil {
			return "", err
		}
		p1, _ := ParsePolicy("u,minid=0.97,bq=20", "")
		p2, _ := ParsePolicy("u,minid=0.97,bq=20,mapq255=drop,noid=drop,noqual=drop", "")
		var w [2]int64
		for i, p := range []Policy{p1, p2} {
			f, _ := p.Filter()
			for _, v := range stDepth(reads, stCount(reads, f))[0] {
				w[i] += int64(v)
			}
		}
		if m.Summary.C.N == nil || *m.Summary.C.N != 0 {
			return "", errors.New("B > A")
		}
		return "", t.expect("A, B", []int64{m.Summary.A, m.Summary.B}, w)
	})
	t.step("多规则扫描", "rule scan", func() (string, error) {
		if err := t.ok("scan", "-i", "demo.bam", "-R", "demo1", "-P", "default", "-vary", "q=20,30", "-vary", "s", "-vary", "P", "-T", "20", "-fig", "svg", "-o", "scan"); err != nil {
			return "", err
		}
		h, rows, err := t.table("scan/changes.tsv")
		if err != nil {
			return "", err
		}
		for i, spec := range []string{"q=20", "q=30", "s", "P"} {
			p, _ := ParsePolicy(spec, "")
			f, _ := p.Filter()
			d := stDepth(reads, stCount(reads, f))[0]
			below, above := 0, 0
			for x, v := range d {
				if da[0][x] >= T && v < T {
					below++
				}
				if da[0][x] < T && v >= T {
					above++
				}
			}
			if err := t.expect(spec, []string{rows[i][h["newly_below"]], rows[i][h["newly_above"]]}, []int{below, above}); err != nil {
				return "", err
			}
		}
		for _, n := range []string{"rules", "intervals", "interval_rules", "pairs", "positions"} {
			if _, _, err := t.table("scan/" + n + ".tsv"); err != nil {
				return "", err
			}
		}
		return "", nil
	})
	t.step("批量样本 × 靶区", "cohort: samples × targets", func() (string, error) {
		if err := os.WriteFile(filepath.Join(t.dir, "samples.tsv"), []byte("path\tsample\tbatch\ndemo.bam\tdemo\tx\nsecond.bam\tsecond\ty\n"), 0o644); err != nil {
			return "", err
		}
		if err := t.ok("cohort", "-l", "samples.tsv", "-b", "targets.bed", "-T", "20", "-fig", "svg", "-o", "cohort"); err != nil {
			return "", err
		}
		h, rows, err := t.table("cohort/matrix_reach_20.tsv")
		if err != nil {
			return "", err
		}
		two := [2][][]int32{da, stDepth(second, stCount(second, fa))}
		for i, g := range targets {
			for k, name := range []string{"demo", "second"} {
				n := 0
				for p := g.s; p < g.e; p++ {
					if two[k][g.tid][p] >= T {
						n++
					}
				}
				if err := t.expect(name, rows[i][h[name]], strconv.FormatFloat(100*float64(n)/float64(g.e-g.s), 'f', 2, 64)); err != nil {
					return "", err
				}
			}
		}
		for _, n := range []string{"matrix_mean", "targets", "recurrent", "batches"} {
			if _, _, err := t.table("cohort/" + n + ".tsv"); err != nil {
				return "", err
			}
		}
		b, err := t.read("cohort/cohort.html")
		if err == nil && !bytes.Contains(b, []byte("</html>")) {
			err = errors.New("cohort.html is not complete")
		}
		return "", err
	})
	t.step("两个 BAM 的比较", "two BAM files of the same reads", func() (string, error) {
		if err := t.ok("bamdiff", "-1", "demo.bam", "-2", "second.bam", "-R", "demo2", "-T", "20", "-o", "diff"); err != nil {
			return "", err
		}
		h, rows, err := t.table("diff/classes.tsv")
		if err != nil {
			return "", err
		}
		d2 := stDepth(second, stCount(second, fa))
		var want, got int64
		for x := range da[1] {
			want += int64(da[1][x]) - int64(d2[1][x])
		}
		for _, r := range rows {
			v, _ := strconv.ParseInt(r[h["delta"]], 10, 64)
			got += v
		}
		return fmt.Sprintf("Δ = %d", want), t.expect("Δ", got, want)
	})
	t.step("CRAM 输入", "CRAM input", func() (string, error) {
		names, err := stCram.ReadDir("testdata/cram")
		if err != nil {
			return "", err
		}
		for _, n := range names {
			b, err := stCram.ReadFile("testdata/cram/" + n.Name())
			if err == nil {
				err = os.WriteFile(filepath.Join(t.dir, n.Name()), b, 0o644)
			}
			if err != nil {
				return "", err
			}
		}
		crams := []string{"small.v30.cram", "small.archive.cram"}
		if err := t.ok("index", "restored.bam", crams[0], crams[1]); err != nil {
			return "", err
		}
		rules := []string{"", "-q 20 -s", "-bq 15", "-u -J", "-minid 0.97 -r ref.fa"}
		for i, o := range rules {
			var want [3][][]string
			for _, in := range append([]string{"restored.bam"}, crams...) {
				if err := t.ok(append([]string{"depth", "-i", in, "-a", "-w", "500", "-o", "k"}, strings.Fields(o)...)...); err != nil {
					return "", err
				}
				for k, n := range []string{"k.site.gz", "k.chr.stat.gz", "k.win.stat.gz"} {
					_, rows, err := t.table(n)
					if err != nil {
						return "", err
					}
					t.sum[fmt.Sprintf("cram%d/%s", i, n)] = t.sum[n]
					delete(t.sum, n)
					if in == "restored.bam" {
						want[k] = rows
					} else if err := t.expect(in+" "+o+" "+n, rows, want[k]); err != nil {
						return "", err
					}
					t.checks += len(rows)
				}
			}
		}
		// what the reference is needed for fails without it, and with another
		b, err := t.read("ref.fa")
		if err != nil {
			return "", err
		}
		i := bytes.IndexByte(b, '\n') + 3000
		for b[i] == '\n' || b[i] == 'N' {
			i++
		}
		b[i] = 'N'
		if err := os.WriteFile(filepath.Join(t.dir, "other.fa"), b, 0o644); err != nil {
			return "", err
		}
		for _, o := range []string{"", "-r other.fa"} {
			out, code, err := t.run(append([]string{"depth", "-i", crams[0], "-minid", "0.97", "-o", "k"}, strings.Fields(o)...)...)
			if err != nil {
				return "", err
			}
			if err := t.expect(fmt.Sprintf("-minid %s: %s", o, lastLine(out)), code, 1); err != nil {
				return "", err
			}
		}
		return fmt.Sprintf(t.tr("%d 套规则与 BAM 相同", "%d rules, same as BAM"), len(rules)), nil
	})
	t.step("不完整或写错的索引", "incomplete or wrong indexes", t.badIndexes)
	t.step("解压速度", "decompression speed", t.inflateSpeed)
	if gui {
		t.step("图形界面", "viewer", func() (string, error) { return t.viewer(da) })
	}
}

// inflateSpeed decompresses the test file again and again on one thread, with
// the loops for this processor and with the portable ones; every block is
// checked.
func (t *selfTest) inflateSpeed() (string, error) {
	raw, err := os.ReadFile(filepath.Join(t.dir, "demo.bam"))
	if err != nil {
		return "", err
	}
	raw = append(raw, make([]byte, inSlack)...)
	var jobs []infJob
	size := 0
	for p := 0; p < len(raw)-inSlack; {
		n, hlen, err := bgzfHeader(raw[p:])
		if err != nil {
			return "", err
		}
		foot := raw[p+n-8:]
		if k := int(le32(foot[4:])); k > 0 {
			jobs = append(jobs, infJob{in: raw[p+hlen : p+n-8], out: make([]byte, window+k)[window:], crc: le32(foot), check: true})
			size += k
		}
		p += n
	}
	speed := func() (float64, error) {
		var z inflater
		n, t0 := 0, time.Now()
		for ; n < 3 || time.Since(t0) < 80*time.Millisecond; n++ {
			for i := 0; i < len(jobs); i += useBatch {
				z.decode(jobs[i:min(i+useBatch, len(jobs))])
			}
			for i := range jobs {
				if jobs[i].err != nil {
					return 0, jobs[i].err
				}
			}
		}
		return float64(size) * float64(n) / 1e6 / time.Since(t0).Seconds(), nil
	}
	if !useAsm {
		v, err := speed()
		return fmt.Sprintf(t.tr("每线程 %.0f MB/s（通用代码）", "%.0f MB/s per thread (portable code)"), v), err
	}
	fast, err := speed()
	if err != nil {
		return "", err
	}
	useAsm = false
	defer func() { useAsm = true }()
	slow, err := speed()
	return fmt.Sprintf(t.tr("每线程 %.0f MB/s（%s 汇编，%d 路交织），通用代码 %.0f MB/s", "%.0f MB/s per thread (%s assembly, %d blocks at a time), portable code %.0f MB/s"),
		fast, loopsName, loops.best().lanes, slow), err
}

// badIndexes gives the program index files that can be read but are wrong:
// something is missing, or a number is not that of the file. The results must
// stay the same, and the program must say that it did not use the index.
func (t *selfTest) badIndexes() (string, error) {
	n := 0
	for _, in := range []string{"small.v30.cram", "demo.bam"} {
		path, region := filepath.Join(t.dir, in)+".crai", "chrA:8001-8900"
		if in == "demo.bam" {
			path, region = filepath.Join(t.dir, in)+".bai", "demo1:20001-30000"
		}
		good, err := os.ReadFile(path)
		if err != nil {
			return "", err
		}
		var bad [][]byte
		if in == "demo.bam" {
			change := func(edit func(ix *Index, have []int)) error { // have: the sequences with reads
				ix, err := LoadIndex(path)
				if err != nil {
					return err
				}
				var have []int
				for i := range ix.Refs {
					if len(ix.Refs[i].Bins) > 0 {
						have = append(have, i)
					}
				}
				edit(ix, have)
				tmp := filepath.Join(t.dir, "bad.bai")
				if err := ix.WriteIndex(tmp); err != nil {
					return err
				}
				b, err := os.ReadFile(tmp)
				bad = append(bad, b)
				return err
			}
			for _, edit := range []func(ix *Index, have []int){
				func(ix *Index, have []int) { ix.Refs[have[0]] = RefIndex{} },
				func(ix *Index, have []int) { ix.Refs[have[len(have)-1]] = RefIndex{} },
				func(ix *Index, have []int) { // reads begin further on than they do
					for i := range ix.Refs[have[0]].Bins {
						if b := &ix.Refs[have[0]].Bins[i]; int64(b.num) >= binFirst(ix.Depth) {
							b.num++
						}
					}
				},
				func(ix *Index, have []int) { // or on another sequence
					a, b := have[0], have[len(have)-1]
					ix.Refs[a], ix.Refs[b] = ix.Refs[b], ix.Refs[a]
				},
			} {
				if err := change(edit); err != nil {
					return "", err
				}
			}
		} else {
			text, err := gunzipFile(good)
			if err != nil {
				return "", err
			}
			l := bytes.SplitAfter(bytes.TrimSuffix(text, []byte("\n")), []byte("\n"))
			if len(l) < 4 {
				return "", fmt.Errorf("%s: %d lines", path, len(l))
			}
			bad = [][]byte{nil, l[0], bytes.Join(l[1:], nil), append(bytes.Join(l[:2], nil), bytes.Join(l[3:], nil)...)}
			for _, x := range []struct{ line, field, add int }{{1, 2, -3000}, {2, 1, 1000}} { // a range that is too short, one that begins too late
				f := bytes.Split(l[x.line], []byte("\t"))
				v, err := strconv.Atoi(string(f[x.field]))
				if err != nil {
					return "", err
				}
				f[x.field] = strconv.AppendInt(nil, int64(v+x.add), 10)
				m := slices.Clone(l)
				m[x.line] = bytes.Join(f, []byte("\t"))
				bad = append(bad, bytes.Join(m, nil))
			}
		}
		table := func() ([][]string, string, error) {
			var all [][]string
			said := ""
			for _, where := range [][]string{nil, {"-R", region}} {
				out, code, err := t.run(append([]string{"depth", "-i", in, "-w", "500", "-o", "k"}, where...)...)
				if err != nil || code != 0 {
					return nil, "", fmt.Errorf("%s: exit %d %s %v", in, code, lastLine(out), err)
				}
				_, rows, err := t.table("k.win.stat.gz")
				delete(t.sum, "k.win.stat.gz")
				if err != nil {
					return nil, "", err
				}
				all, said = append(all, rows...), said+out
			}
			return all, said, nil
		}
		want, _, err := table()
		if err != nil {
			return "", err
		}
		for i, b := range bad {
			if err := os.WriteFile(path, b, 0o644); err != nil {
				return "", err
			}
			rows, out, err := table()
			if err == nil {
				err = t.expect(fmt.Sprintf("%s, index %d", in, i+1), rows, want)
			}
			if err == nil && !strings.Contains(out, filepath.Base(path)) {
				err = fmt.Errorf("%s, index %d: no message", in, i+1)
			}
			if err != nil {
				return "", err
			}
			t.checks += len(rows)
			n++
		}
		if err := os.WriteFile(path, good, 0o644); err != nil {
			return "", err
		}
	}
	return fmt.Sprintf(t.tr("%d 种，结果都不变", "%d kinds, same results"), n), nil
}

// viewer starts the graphical viewer without a browser and asks it for the
// page and for a depth track.
func (t *selfTest) viewer(da [][]int32) (string, error) {
	c := exec.Command(t.exe, "gui", "-no-browser", "-p", "0", "-g", "genes.gff3", "demo.bam")
	c.Dir, c.Env = t.dir, t.env
	out, err := c.StdoutPipe()
	if err != nil {
		return "", err
	}
	if err := c.Start(); err != nil {
		return "", err
	}
	defer func() { c.Process.Kill(); c.Wait() }()
	url := make(chan string, 1)
	go func() {
		sc := bufio.NewScanner(out)
		for sc.Scan() {
			if m := regexp.MustCompile(`http://127\.0\.0\.1:\d+/\?token=\w+`).FindString(sc.Text()); m != "" {
				url <- m
			}
		}
	}()
	var u string
	select {
	case u = <-url:
	case <-time.After(30 * time.Second):
		return "", errors.New(t.tr("30 秒内没有启动", "did not start within 30 s"))
	}
	base, token, _ := strings.Cut(u, "/?token=")
	cl := &http.Client{Timeout: 30 * time.Second, Transport: &http.Transport{Proxy: nil}}
	get := func(path, tok, body string) ([]byte, int, error) {
		req, _ := http.NewRequest("GET", base+path, nil)
		if body != "" {
			req, _ = http.NewRequest("POST", base+path, strings.NewReader(body))
			req.Header.Set("Content-Type", "application/json")
		}
		req.Header.Set("X-Token", tok)
		r, err := cl.Do(req)
		if err != nil {
			return nil, 0, err
		}
		defer r.Body.Close()
		b, err := io.ReadAll(r.Body)
		return b, r.StatusCode, err
	}
	b, code, err := get("/", token, "")
	if err != nil {
		return "", err
	}
	if code != 200 || !bytes.Contains(b, []byte("</html>")) {
		return "", fmt.Errorf("page: HTTP %d", code)
	}
	if _, code, _ = get("/api/info", "wrong", ""); code != 401 {
		return "", fmt.Errorf("%s: HTTP %d", t.tr("没有令牌也能访问", "accessible without the token"), code)
	}
	var info struct {
		Files []struct {
			ID string `json:"id"`
		} `json:"files"`
	}
	if b, _, err = get("/api/info", token, ""); err != nil {
		return "", err
	}
	if err := json.Unmarshal(b, &info); err != nil || len(info.Files) != 1 {
		return "", fmt.Errorf("/api/info: %s", b)
	}
	if b, _, err = get("/api/depth", token, fmt.Sprintf(`{"files":["%s"],"mode":"region","chrom":"demo1","start":12000,"end":12400,"bin":1,"px":1000,"filter":{"excl":1796}}`, info.Files[0].ID)); err != nil {
		return "", err
	}
	var j struct {
		Job    string `json:"job"`
		Result *stTracks
	}
	if err := json.Unmarshal(b, &j); err != nil || j.Job == "" {
		return "", fmt.Errorf("/api/depth: %s", b)
	}
	for i := 0; i < 100; i++ {
		if b, _, err = get("/api/job?wait=1000&id="+j.Job, token, ""); err != nil {
			return "", err
		}
		var s struct {
			State  string    `json:"state"`
			Error  string    `json:"error"`
			Result *stTracks `json:"result"`
		}
		if err := json.Unmarshal(b, &s); err != nil {
			return "", err
		}
		if s.State == "running" {
			continue
		}
		if s.Result == nil || len(s.Result.Tracks) != 1 || len(s.Result.Tracks[0].Segs) != 1 {
			return "", fmt.Errorf("/api/job: %s %s", s.State, s.Error)
		}
		want := make([]float64, 400)
		for x := range want {
			want[x] = float64(da[0][12000+x])
		}
		return "", t.expect("demo1:12001-12400", s.Result.Tracks[0].Segs[0].Mean, want)
	}
	return "", errors.New("/api/job: timeout")
}

type stTracks struct {
	Tracks []struct {
		Segs []struct {
			Mean []float64 `json:"mean"`
		} `json:"segs"`
	} `json:"tracks"`
}

package main

import (
	"context"
	"crypto/rand"
	"embed"
	"encoding/hex"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"io/fs"
	"math"
	"net"
	"net/http"
	"net/url"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"runtime/debug"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"time"
	"unicode"
)

//go:embed web/index.html
var webFS embed.FS

type server struct {
	appMode  bool
	lastSeen atomic.Int64
	cache    *resultCache
	thr      atomic.Int32 // worker threads, changeable from the page (/api/threads)
	thrFixed bool         // started with an explicit -t
	token    string
	mu       sync.Mutex
	files    map[string]*BamFile
	order    []string
	nextID   atomic.Int64
	jobs     map[string]*Job
	slots    map[string]*Job
	fasta    *Fasta
	annot    *Annotation
	startDir string
	pages    map[string][]byte // cohort pages, by ID
}

type Job struct {
	ID       string
	Kind     string
	started  time.Time
	finished time.Time
	prog     Progress
	cancel   context.CancelFunc
	done     chan struct{}
	result   any
	err      error
	stage    atomic.Value
	renewed  []*BamFile // files that got another index
}

func runGUI(args []string) {
	fset := flag.NewFlagSet("gui", flag.ExitOnError)
	port := fset.Int("p", 8765, "端口（被占用时自动换一个）")
	host := fset.String("host", "127.0.0.1", "监听地址；在服务器上供他人访问可用 0.0.0.0")
	threads := addThreadsFlag(fset)
	noBrowser := fset.Bool("no-browser", false, "不自动打开浏览器")
	noToken := fset.Bool("no-token", false, "不使用访问令牌（不推荐）")
	ref := fset.String("r", "", "参考基因组 FASTA：GC 含量；打开 CRAM 时，一致度过滤和 reads 证据也需要它")
	gff := fset.String("g", "", "启动时加载基因注释 GFF3 / GTF / BED")
	app := fset.Bool("app", false, "桌面应用模式：关闭页面几分钟后自动退出（macOS .app 自动启用）")
	cacheMB := fset.Int("cache", 512, "内存缓存 (MB)：看过的区域保留比对摘要，换过滤条件、窗口大小或平移缩放时直接由摘要计算，不再读文件；0 = 关闭")
	fset.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace gui [-p 端口] [-host 地址] [-t 线程] [-r ref.fa] [-g genes.gff3] [a.bam b.bam ...]")
		fset.PrintDefaults()
	}
	localize(fset, "gui")
	fset.Parse(args)
	fixed := false
	fset.Visit(func(f *flag.Flag) { fixed = fixed || f.Name == "t" || f.Name == "threads" })
	if err := useThreads(threads); err != nil {
		printError(err)
		os.Exit(2)
	}
	// most of the memory goes to summary tiles; blocks are for base-quality
	// filters, comparisons and evidence
	blkCache, cacheAll = newBlockCache(int64(*cacheMB)<<20/4), true
	tiles = newTileStore(int64(*cacheMB) << 20 / 4 * 3)
	cramSliceCache.limit = max(int64(*cacheMB)<<20/4, cramSliceCache.limit)
	s := &server{thrFixed: fixed, files: map[string]*BamFile{}, jobs: map[string]*Job{}, slots: map[string]*Job{}, cache: newResultCache(48)}
	s.thr.Store(int32(*threads))
	if !*noToken {
		s.token = loadToken()
	}
	s.startDir, _ = os.Getwd()
	exe, _ := os.Executable()
	s.appMode = *app || (runtime.GOOS == "darwin" && strings.Contains(exe, ".app/Contents/MacOS/"))
	if home, err := os.UserHomeDir(); err == nil && (s.appMode || s.startDir == "/" || s.startDir == "") {
		s.startDir = home // apps launched from Finder / menus start in "/"
	}
	s.lastSeen.Store(time.Now().UnixNano())
	// single instance: reuse a depthtrace that is already serving this port
	if s.token != "" && (*host == "127.0.0.1" || *host == "localhost") && reuseRunning(*port, s.token, fset.Args(), !*noBrowser) {
		return
	}
	for _, p := range fset.Args() {
		if _, err := s.open(p); err != nil {
			fmt.Fprintln(os.Stderr, "无法打开", p, ":", err)
		} else if abs, err := filepath.Abs(p); err == nil {
			s.startDir = filepath.Dir(abs)
		}
	}
	if *ref != "" {
		fa, err := OpenFasta(*ref)
		if err != nil {
			fmt.Fprintln(os.Stderr, "无法打开参考基因组:", err)
		} else {
			s.fasta = fa
			inputRef.Store(fa)
		}
	}
	if *gff != "" {
		if a, err := LoadAnnotation(*gff, nil); err != nil {
			fmt.Fprintln(os.Stderr, "无法读取基因注释:", err)
		} else {
			s.annot = a
		}
	}
	ln, err := net.Listen("tcp", net.JoinHostPort(*host, strconv.Itoa(*port)))
	if err != nil {
		ln, err = net.Listen("tcp", net.JoinHostPort(*host, "0"))
		if err != nil {
			fmt.Fprintln(os.Stderr, "无法监听端口:", err)
			os.Exit(1)
		}
	}
	addr := ln.Addr().(*net.TCPAddr)
	shown := *host
	if shown == "0.0.0.0" || shown == "::" || shown == "" {
		if h, err := os.Hostname(); err == nil {
			shown = h
		}
	}
	u := fmt.Sprintf("http://%s/", net.JoinHostPort(shown, strconv.Itoa(addr.Port)))
	if s.token != "" {
		u += "?token=" + s.token
	}
	fmt.Printf("depthtrace %s 图形界面已启动（%d 线程，可在界面状态栏修改）\n\n  在浏览器中打开:  %s\n\n", version, *threads, u)
	if *host == "127.0.0.1" || *host == "localhost" {
		fmt.Printf("  在远程服务器上运行时，可在本地电脑执行:\n    ssh -L %d:127.0.0.1:%d 用户名@服务器\n  然后在本地浏览器打开上面的链接。\n\n", addr.Port, addr.Port)
	}
	fmt.Println("  按 Ctrl+C 退出。")
	if !*noBrowser {
		go func() {
			time.Sleep(300 * time.Millisecond)
			openBrowser(strings.Replace(u, shown, "127.0.0.1", 1))
		}()
	}
	go s.reaper()
	if s.appMode {
		go s.idleExit()
	}
	srv := &http.Server{Handler: s.routes(), ReadHeaderTimeout: 20 * time.Second}
	if err := srv.Serve(ln); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func loadToken() string {
	dir, err := os.UserConfigDir()
	if err == nil {
		p := filepath.Join(dir, "depthtrace", "token")
		if b, err := os.ReadFile(p); err == nil && len(strings.TrimSpace(string(b))) >= 16 {
			return strings.TrimSpace(string(b))
		}
		t := randHex(12)
		if os.MkdirAll(filepath.Dir(p), 0o700) == nil {
			os.WriteFile(p, []byte(t), 0o600)
		}
		return t
	}
	return randHex(12)
}

func randHex(n int) string {
	b := make([]byte, n)
	rand.Read(b)
	return hex.EncodeToString(b)
}

func openBrowser(u string) {
	var cmd *exec.Cmd
	switch runtime.GOOS {
	case "windows":
		cmd = exec.Command("rundll32", "url.dll,FileProtocolHandler", u)
	case "darwin":
		cmd = exec.Command("open", u)
	default:
		if os.Getenv("DISPLAY") == "" && os.Getenv("WAYLAND_DISPLAY") == "" {
			return
		}
		cmd = exec.Command("xdg-open", u)
	}
	cmd.Start()
}

func (s *server) routes() http.Handler {
	mux := http.NewServeMux()
	mux.HandleFunc("/", s.handleIndex)
	api := func(p string, h func(http.ResponseWriter, *http.Request) (any, error)) {
		mux.HandleFunc(p, func(w http.ResponseWriter, r *http.Request) {
			if !s.authorized(r) {
				http.Error(w, "unauthorized: 请使用启动时显示的完整链接（含 token）打开", http.StatusUnauthorized)
				return
			}
			s.lastSeen.Store(time.Now().UnixNano())
			v, err := h(w, r)
			if err == errStreamed {
				return
			}
			w.Header().Set("Content-Type", "application/json; charset=utf-8")
			w.Header().Set("Cache-Control", "no-store")
			if err != nil {
				w.WriteHeader(http.StatusBadRequest)
				json.NewEncoder(w).Encode(map[string]string{"error": err.Error()})
				return
			}
			json.NewEncoder(w).Encode(v)
		})
	}
	api("/api/info", s.apiInfo)
	api("/api/ls", s.apiLs)
	api("/api/open", s.apiOpen)
	api("/api/close", s.apiClose)
	api("/api/index", s.apiIndex)
	api("/api/depth", s.apiDepth)
	api("/api/job", s.apiJob)
	api("/api/cancel", s.apiCancel)
	api("/api/ref", s.apiRef)
	api("/api/export", s.apiExport)
	api("/api/annot", s.apiAnnot)
	api("/api/ping", func(w http.ResponseWriter, r *http.Request) (any, error) { return map[string]bool{"ok": true}, nil })
	api("/api/quit", s.apiQuit)
	api("/api/threads", s.apiThreads)
	api("/api/genes", s.apiGenes)
	api("/api/genesearch", s.apiGeneSearch)
	api("/api/genestats", s.apiGeneStats)
	api("/api/compare", s.apiCompare)
	api("/api/evidence", s.apiEvidence)
	api("/api/cmpmanifest", s.apiCmpManifest)
	api("/api/stats", s.apiStats)
	s.analysisRoutes(api)
	return mux
}

var errStreamed = errors.New("streamed")

// apiStats reports resources for benchmarks and diagnostics: use and hit
// counts of the block cache and the summary tiles, jobs, goroutines and memory.
func (s *server) apiStats(w http.ResponseWriter, r *http.Request) (any, error) {
	if r.URL.Query().Get("gc") == "1" { // return freed memory first (resource reclamation checks)
		runtime.GC()
		debug.FreeOSMemory()
	}
	var ms runtime.MemStats
	runtime.ReadMemStats(&ms)
	out := map[string]any{"goroutines": runtime.NumGoroutine(), "heap_inuse": ms.HeapInuse, "heap_sys": ms.HeapSys,
		"heap_released": ms.HeapReleased, "rss": currentRSS(), "peak_rss": peakRSS()}
	if c := blkCache; c != nil {
		n, b := c.size()
		var max int64
		for i := range c.shards {
			max += c.shards[i].max
		}
		out["cache"] = map[string]int64{"blocks": int64(n), "bytes": b, "budget": max, "hits": c.hits.Load(), "misses": c.misses.Load()}
	}
	if tiles != nil {
		n, b, hits, misses := tiles.stats()
		out["tiles"] = map[string]int64{"tiles": int64(n), "bytes": b, "budget": tiles.max, "hits": hits, "misses": misses}
	}
	s.mu.Lock()
	running := 0
	for _, j := range s.jobs {
		select {
		case <-j.done:
		default:
			running++
		}
	}
	out["jobs"], out["running"] = len(s.jobs), running
	s.mu.Unlock()
	return out, nil
}

func (s *server) authorized(r *http.Request) bool {
	if s.token == "" {
		return true
	}
	if c, err := r.Cookie("bdtoken"); err == nil && c.Value == s.token {
		return true
	}
	return r.Header.Get("X-Token") == s.token || r.URL.Query().Get("token") == s.token
}

func (s *server) handleIndex(w http.ResponseWriter, r *http.Request) {
	if r.URL.Path != "/" && r.URL.Path != "/index.html" {
		http.NotFound(w, r)
		return
	}
	if s.token != "" {
		if t := r.URL.Query().Get("token"); t != "" {
			if t != s.token {
				http.Error(w, "token 不正确", http.StatusForbidden)
				return
			}
			http.SetCookie(w, &http.Cookie{Name: "bdtoken", Value: s.token, Path: "/", HttpOnly: true,
				SameSite: http.SameSiteStrictMode, MaxAge: 86400 * 365})
			http.Redirect(w, r, "/", http.StatusFound)
			return
		}
		if !s.authorized(r) {
			w.Header().Set("Content-Type", "text/html; charset=utf-8")
			w.WriteHeader(http.StatusUnauthorized)
			fmt.Fprint(w, `<!doctype html><meta charset="utf-8"><body style="font-family:system-ui;padding:40px">
<h2>需要访问令牌</h2><p>请使用 depthtrace 启动时在终端里显示的完整链接（包含 <code>?token=…</code>）打开本页面。</p>`)
			return
		}
	}
	b, _ := fs.ReadFile(webFS, "web/index.html")
	w.Header().Set("Content-Type", "text/html; charset=utf-8")
	w.Header().Set("Cache-Control", "no-store")
	w.Write(b)
}

func decode(r *http.Request, v any) error {
	if r.Method != http.MethodPost {
		return errors.New("需要 POST")
	}
	return json.NewDecoder(io.LimitReader(r.Body, 8<<20)).Decode(v)
}

// ---------------------------------------------------------------- files

type fileInfo struct {
	ID        string `json:"id"`
	Path      string `json:"path"`
	Name      string `json:"name"`
	Sample    string `json:"sample"`
	Size      int64  `json:"size"`
	Refs      []Ref  `json:"refs"`
	Index     string `json:"index"`
	IndexPath string `json:"indexPath"`
	IndexNote string `json:"indexNote"`
	Misfit    bool   `json:"misfit"` // there is an index file, but it does not fit: the page asks for a new one in memory
	SortOrder string `json:"sortOrder"`
	ReadLen   int    `json:"readLen"`
	SpanP99   int    `json:"spanP99"`
	NoCoor    uint64 `json:"noCoor"`
}

func (s *server) info(id string, bf *BamFile) fileInfo {
	bf.mu.RLock()
	defer bf.mu.RUnlock()
	fi := fileInfo{ID: id, Path: bf.Path, Name: bf.Name, Sample: bf.Sample, Size: bf.Size, Refs: bf.Refs,
		Index: bf.IdxKind, IndexPath: bf.IdxPath, IndexNote: bf.IdxNote, SortOrder: bf.SortOrder,
		ReadLen: bf.ReadLen, SpanP99: bf.SpanP99}
	if bf.idx != nil {
		fi.NoCoor = bf.idx.NoCoor
	} else {
		fi.Misfit = len(bf.rejected) > 0 && bf.cutShort == nil
	}
	if bf.Warn != "" {
		fi.IndexNote = strings.TrimSuffix(bf.Warn+"；"+fi.IndexNote, "；")
	}
	return fi
}

func (s *server) open(path string) (fileInfo, error) {
	abs, err := filepath.Abs(path)
	if err != nil {
		return fileInfo{}, err
	}
	s.mu.Lock()
	for id, bf := range s.files {
		if bf.Path == abs {
			s.mu.Unlock()
			return s.info(id, bf), nil
		}
	}
	s.mu.Unlock()
	bf, err := OpenBam(abs)
	if err != nil {
		return fileInfo{}, err
	}
	id := "f" + strconv.FormatInt(s.nextID.Add(1), 10)
	s.mu.Lock()
	s.files[id] = bf
	s.order = append(s.order, id)
	s.mu.Unlock()
	return s.info(id, bf), nil
}

func (s *server) file(id string) (*BamFile, error) {
	s.mu.Lock()
	bf, ok := s.files[id]
	s.mu.Unlock()
	if !ok {
		return nil, fmt.Errorf("文件 %s 未打开", id)
	}
	// results and cached blocks are bound to the file's content: a file
	// rewritten on disk is opened again (new identity, nothing reused)
	if st, err := os.Stat(bf.Path); err == nil && (st.Size() != bf.Size || !st.ModTime().Equal(bf.ModTime)) {
		nb, err := OpenBam(bf.Path)
		if err != nil {
			return nil, fmt.Errorf("%s 已在磁盘上改变，重新打开失败: %w", bf.Name, err)
		}
		s.mu.Lock()
		if s.files[id] == bf {
			s.files[id] = nb
		} else {
			nb.Close()
			nb = s.files[id]
		}
		s.mu.Unlock()
		old := bf
		blkCache.dropFile(old.ID)
		tiles.dropFile(old.ID)
		go func() { time.Sleep(time.Minute); old.Close() }()
		return nb, nil
	}
	return bf, nil
}

func (s *server) apiInfo(w http.ResponseWriter, r *http.Request) (any, error) {
	s.mu.Lock()
	var files []fileInfo
	for _, id := range s.order {
		if bf, ok := s.files[id]; ok {
			s.mu.Unlock()
			files = append(files, s.info(id, bf))
			s.mu.Lock()
		}
	}
	ref := ""
	if s.fasta != nil {
		ref = s.fasta.Path
	}
	var an any
	if s.annot != nil {
		an = annotInfo(s.annot)
	}
	s.mu.Unlock()
	home, _ := os.UserHomeDir()
	return map[string]any{"version": version, "threads": s.nthreads(), "cpus": limits().threads, "threadsFixed": s.thrFixed,
		"files": files, "startDir": s.startDir,
		"home": home, "sep": string(os.PathSeparator), "roots": roots(), "ref": ref, "os": runtime.GOOS, "annot": an}, nil
}

func (s *server) nthreads() int { return int(s.thr.Load()) }

// apiThreads sets the number of worker threads (0 = all CPU cores); running
// jobs keep the number they started with.
func (s *server) apiThreads(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		Threads int `json:"threads"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	n, err := resolveThreads(req.Threads)
	if err != nil {
		return nil, err
	}
	s.thr.Store(int32(n))
	setProcs(n)
	return map[string]any{"threads": n, "cpus": limits().threads}, nil
}

func roots() []string {
	if runtime.GOOS != "windows" {
		return []string{"/"}
	}
	var out []string
	for c := 'A'; c <= 'Z'; c++ {
		d := string(c) + ":\\"
		if _, err := os.Stat(d); err == nil {
			out = append(out, d)
		}
	}
	return out
}

type lsEntry struct {
	Name  string `json:"name"`
	Dir   bool   `json:"dir"`
	Size  int64  `json:"size"`
	MTime int64  `json:"mtime"`
	Index bool   `json:"index"`
	Kind  string `json:"kind"`
}

func (s *server) apiLs(w http.ResponseWriter, r *http.Request) (any, error) {
	dir := r.URL.Query().Get("dir")
	if dir == "" {
		dir = s.startDir
	}
	dir = filepath.Clean(dir)
	ents, err := os.ReadDir(dir)
	if err != nil {
		return nil, err
	}
	all := r.URL.Query().Get("all") == "1"
	kind := r.URL.Query().Get("kind") // "bam" (default) or "fasta"
	var out []lsEntry
	names := map[string]bool{}
	for _, e := range ents {
		names[e.Name()] = true
	}
	for _, e := range ents {
		n := e.Name()
		if strings.HasPrefix(n, ".") {
			continue
		}
		info, err := e.Info()
		if err != nil {
			continue
		}
		isDir := info.IsDir()
		if !isDir && info.Mode()&os.ModeSymlink != 0 {
			if st, err := os.Stat(filepath.Join(dir, n)); err == nil {
				isDir = st.IsDir()
				info = st
			}
		}
		le := lsEntry{Name: n, Dir: isDir, Size: info.Size(), MTime: info.ModTime().Unix()}
		lower := strings.ToLower(n)
		if !isDir {
			switch {
			case strings.HasSuffix(lower, ".bam"):
				le.Kind = "bam"
				base := strings.TrimSuffix(n, filepath.Ext(n))
				le.Index = names[n+".bai"] || names[n+".csi"] || names[base+".bai"] || names[base+".csi"]
			case strings.HasSuffix(lower, ".cram"):
				le.Kind = "bam"
				le.Index = names[n+".crai"] || names[strings.TrimSuffix(n, filepath.Ext(n))+".crai"]
			case strings.HasSuffix(lower, ".sam"):
				le.Kind = "unsupported"
			case isFastaName(lower):
				le.Kind = "fasta"
			default:
				l2 := strings.TrimSuffix(strings.TrimSuffix(lower, ".gz"), ".bgz")
				for _, ext := range []string{".gff", ".gff3", ".gtf", ".bed"} {
					if strings.HasSuffix(l2, ext) {
						le.Kind = "annot"
					}
				}
			}
			want := "bam"
			if kind == "fasta" || kind == "annot" {
				want = kind
			}
			if !all && le.Kind != want && !(want == "bam" && le.Kind == "unsupported") {
				continue
			}
		}
		out = append(out, le)
	}
	sort.Slice(out, func(i, j int) bool {
		if out[i].Dir != out[j].Dir {
			return out[i].Dir
		}
		return strings.ToLower(out[i].Name) < strings.ToLower(out[j].Name)
	})
	parent := filepath.Dir(dir)
	if parent == dir {
		parent = ""
	}
	return map[string]any{"dir": dir, "parent": parent, "entries": out}, nil
}

func (s *server) apiOpen(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		Path string `json:"path"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	p := strings.Trim(strings.TrimSpace(req.Path), `"'`)
	if p == "" {
		return nil, errors.New("请输入 BAM 或 CRAM 文件路径")
	}
	fi, err := s.open(p)
	if err == nil {
		s.mu.Lock()
		s.startDir = filepath.Dir(fi.Path)
		s.mu.Unlock()
	}
	return fi, err
}

func (s *server) apiClose(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		ID string `json:"id"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	s.mu.Lock()
	bf, ok := s.files[req.ID]
	delete(s.files, req.ID)
	for i, id := range s.order {
		if id == req.ID {
			s.order = append(s.order[:i], s.order[i+1:]...)
			break
		}
	}
	s.mu.Unlock()
	if ok {
		blkCache.dropFile(bf.ID)
		tiles.dropFile(bf.ID)
		go func() { time.Sleep(time.Minute); bf.Close() }() // let running jobs finish
	}
	return map[string]bool{"ok": true}, nil
}

func (s *server) apiRef(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		Path string `json:"path"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	if strings.TrimSpace(req.Path) == "" {
		s.mu.Lock()
		s.fasta = nil
		inputRef.Store(nil)
		s.mu.Unlock()
		return map[string]any{"ref": ""}, nil
	}
	fa, err := OpenFasta(strings.Trim(strings.TrimSpace(req.Path), `"'`))
	if err != nil {
		return nil, err
	}
	s.mu.Lock()
	s.fasta = fa
	inputRef.Store(fa)
	s.mu.Unlock()
	return map[string]any{"ref": fa.Path, "seqs": len(fa.seqs)}, nil
}

// ---------------------------------------------------------------- jobs

func (s *server) newJob(kind, slot string, fn func(ctx context.Context, j *Job) (any, error)) *Job {
	ctx, cancel := context.WithCancel(context.Background())
	j := &Job{ID: "j" + randHex(6), Kind: kind, started: time.Now(), cancel: cancel, done: make(chan struct{})}
	s.mu.Lock()
	if old, ok := s.slots[slot]; ok && slot != "" {
		old.cancel()
	}
	if slot != "" {
		s.slots[slot] = j
	}
	s.jobs[j.ID] = j
	s.mu.Unlock()
	go func() {
		defer func() {
			if rec := recover(); rec != nil {
				j.err = fmt.Errorf("内部错误: %v", rec)
			}
			j.finished = time.Now()
			cancel()
			close(j.done)
		}()
		j.result, j.err = fn(ctx, j)
		for s.mended(ctx, j, &j.err) {
			j.result, j.err = fn(ctx, j)
		}
	}()
	return j
}

// mended makes a new index for a file if an error says that the one it has is
// wrong: then the calculation has to be repeated.
func (s *server) mended(ctx context.Context, j *Job, err *error) bool {
	var w *wrongIndex
	if !errors.As(*err, &w) {
		return false
	}
	var prog *Progress
	if j != nil {
		j.stage.Store(w.bf.Name + " 的索引与文件内容不符，正在按文件内容重建")
		prog = &j.prog
	}
	if e := w.renew(ctx, s.nthreads(), prog, *err); e != nil {
		*err = e
		return false
	}
	if j != nil && !slices.Contains(j.renewed, w.bf) {
		j.renewed = append(j.renewed, w.bf)
	}
	return true
}

// firstWrong returns the error of a file with a wrong index, if there is one.
func firstWrong(errs map[*BamFile]error) error {
	for _, e := range errs {
		var w *wrongIndex
		if errors.As(e, &w) {
			return e
		}
	}
	return nil
}

func (s *server) reaper() {
	for range time.Tick(time.Minute) {
		s.mu.Lock()
		for id, j := range s.jobs {
			select {
			case <-j.done:
				if time.Since(j.finished) > 10*time.Minute {
					delete(s.jobs, id)
				}
			default:
			}
		}
		s.mu.Unlock()
	}
}

func (s *server) apiJob(w http.ResponseWriter, r *http.Request) (any, error) {
	id := r.URL.Query().Get("id")
	s.mu.Lock()
	j, ok := s.jobs[id]
	s.mu.Unlock()
	if !ok {
		return nil, errors.New("任务不存在或已过期")
	}
	wait, _ := strconv.Atoi(r.URL.Query().Get("wait"))
	if wait > 0 {
		select {
		case <-j.done:
		case <-time.After(time.Duration(min(wait, 5000)) * time.Millisecond):
		case <-r.Context().Done():
		}
	}
	out := map[string]any{"id": j.ID, "kind": j.Kind, "progress": j.prog.Fraction(),
		"elapsed": time.Since(j.started).Seconds()}
	if st, ok := j.stage.Load().(string); ok {
		out["stage"] = st
	}
	select {
	case <-j.done:
		out["elapsed"] = j.finished.Sub(j.started).Seconds()
		if j.err != nil {
			if errors.Is(j.err, context.Canceled) {
				out["state"] = "cancelled"
			} else {
				out["state"] = "error"
				out["error"] = j.err.Error()
			}
		} else {
			out["state"] = "done"
			out["result"] = j.result
		}
		var files []any // whose index has been made anew
		s.mu.Lock()
		for id, bf := range s.files {
			if slices.Contains(j.renewed, bf) {
				files = append(files, s.info(id, bf))
			}
		}
		s.mu.Unlock()
		if files != nil {
			out["files"] = files
		}
	default:
		out["state"] = "running"
	}
	return out, nil
}

func (s *server) apiCancel(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		ID string `json:"id"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	s.mu.Lock()
	j, ok := s.jobs[req.ID]
	s.mu.Unlock()
	if ok {
		j.cancel()
	}
	return map[string]bool{"ok": ok}, nil
}

func (s *server) apiIndex(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		ID     string `json:"id"`
		Memory bool   `json:"memory"` // write no file
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	bf, err := s.file(req.ID)
	if err != nil {
		return nil, err
	}
	j := s.newJob("index", "index:"+req.ID, func(ctx context.Context, j *Job) (any, error) {
		j.stage.Store("扫描文件建立索引")
		ix, err := bf.BuildIndex(ctx, s.nthreads(), &j.prog)
		if err != nil {
			return nil, err
		}
		if req.Memory {
			bf.mu.RLock()
			note := strings.TrimPrefix(bf.IdxNote+"；已按文件内容重建，只在内存中", "；")
			bf.mu.RUnlock()
			bf.setIndex(ix, "", ix.Kind, note)
			return s.info(req.ID, bf), nil
		}
		p := bf.Path + "." + strings.ToLower(ix.Kind)
		note := ""
		if err := ix.WriteIndex(p); err != nil {
			p = ""
			note = "索引仅保存在内存中（无法写入文件所在目录: " + err.Error() + "）"
		}
		bf.setIndex(ix, p, ix.Kind, note)
		return s.info(req.ID, bf), nil
	})
	return map[string]string{"job": j.ID}, nil
}

// ---------------------------------------------------------------- depth

type viewReq struct {
	Files  []string `json:"files"`
	Mode   string   `json:"mode"` // region | genome
	Chrom  string   `json:"chrom"`
	Start  int64    `json:"start"` // 0-based
	End    int64    `json:"end"`
	Bin    int64    `json:"bin"`
	Px     int      `json:"px"`
	Filter Filter   `json:"filter"`
	GC     bool     `json:"gc"`
	Slot   string   `json:"slot"`
	Format string   `json:"format"` // export only
	Gzip   bool     `json:"gzip"`   // export only
	Header bool     `json:"header"` // export only: column header also for one sample
	Step   int64    `json:"step"`   // export only: window step (sliding windows when < bin)
	Name   string   `json:"name"`   // export only: file name without extension
}

type segOut struct {
	Chrom     string `json:"chrom"`
	Start     int64  `json:"start"`
	End       int64  `json:"end"`
	Bin       int64  `json:"bin"`
	K         int64  `json:"k"`
	Unit      int64  `json:"unit"`
	FirstUnit int64  `json:"firstUnit"`
	N         int    `json:"n"`
}

type trackSeg struct {
	Mean  []float64 `json:"mean"`
	Cov   []float64 `json:"cov"`
	MinD  []uint32  `json:"minD"`
	MaxD  []uint32  `json:"maxD"`
	MinM  []float64 `json:"minM,omitempty"`
	MaxM  []float64 `json:"maxM,omitempty"`
	AOnly []float64 `json:"aOnly,omitempty"` // compare, delta track: mean of the parts
	BOnly []float64 `json:"bOnly,omitempty"`
	Cnt   []float64 `json:"cnt,omitempty"`
	// compare, delta track: share of the bases of each unit that are newly
	// below, newly above and always below the first threshold
	Below []float64 `json:"below,omitempty"`
	Above []float64 `json:"above,omitempty"`
	Low   []float64 `json:"low,omitempty"`
}

type trackOut struct {
	ID    string      `json:"id"`
	Name  string      `json:"name"`
	Kind  string      `json:"kind,omitempty"` // compare: A | B | delta
	Segs  []trackSeg  `json:"segs"`
	Stats RegionStats `json:"stats"`
	Ms    float64     `json:"ms"`
	Error string      `json:"error,omitempty"`
	// NoChrom: the file lacks the viewed chromosome (shown in the track, not as an alert)
	NoChrom bool `json:"noChrom,omitempty"`
}

type depthResult struct {
	Mode   string      `json:"mode"`
	Bin    int64       `json:"bin"`
	Segs   []segOut    `json:"segs"`
	Tracks []trackOut  `json:"tracks"`
	GC     [][]float64 `json:"gc,omitempty"`
	Cached bool        `json:"cached,omitempty"`
}

func round2(v float64) float64 { return math.Round(v*100) / 100 }

func (s *server) resolveView(req *viewReq) (*BamFile, []Region, error) {
	req.Filter.normalize()
	if len(req.Files) == 0 {
		return nil, nil, errors.New("请先添加 BAM 或 CRAM 文件")
	}
	f0, err := s.file(req.Files[0])
	if err != nil {
		return nil, nil, err
	}
	var regs []Region
	if req.Mode == "genome" {
		for t, r := range f0.Refs {
			if r.Len > 0 {
				regs = append(regs, Region{Tid: t, Start: 0, End: r.Len})
			}
		}
	} else {
		tid, ok := f0.RefID(req.Chrom)
		if !ok {
			return nil, nil, fmt.Errorf("没有染色体 %q", req.Chrom)
		}
		L := f0.Refs[tid].Len
		st, en := max(req.Start, 0), min(req.End, L)
		if en <= st {
			st, en = 0, L
		}
		regs = []Region{{Tid: tid, Start: st, End: en}}
	}
	if len(regs) == 0 {
		return nil, nil, errors.New("没有可显示的区域")
	}
	if req.Bin < 1 {
		req.Bin = 1
	}
	return f0, regs, nil
}

func (s *server) apiDepth(w http.ResponseWriter, r *http.Request) (any, error) {
	var req viewReq
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	f0, regs, err := s.resolveView(&req)
	if err != nil {
		return nil, err
	}
	px := req.Px
	if px < 100 {
		px = 1000
	}
	maxPoints := min(px*2, 20000)
	var total int64
	for _, rg := range regs {
		total += rg.End - rg.Start
	}
	files := make([]*BamFile, len(req.Files))
	for i, id := range req.Files {
		if files[i], err = s.file(id); err != nil {
			return nil, err
		}
		if files[i].index() == nil {
			return nil, fmt.Errorf("%s 没有索引，请先点击“建立索引”", files[i].Name)
		}
	}
	s.mu.Lock()
	fa := s.fasta
	s.mu.Unlock()
	slot := req.Slot
	if slot == "" {
		slot = "main"
	}
	refPath := ""
	if fa != nil {
		refPath = fa.Path
	}
	key := cacheKey(req, files, maxPoints, refPath)
	if cached, ok := s.cache.get(key); ok {
		c := *cached
		c.Cached = true
		j := s.newJob("depth", slot, func(ctx context.Context, j *Job) (any, error) { return &c, nil })
		return map[string]string{"job": j.ID}, nil
	}
	j := s.newJob("depth", slot, func(ctx context.Context, j *Job) (any, error) {
		res := &depthResult{Mode: req.Mode, Bin: req.Bin}
		// geometry from the first file
		points := func(rg Region) int {
			if len(regs) == 1 {
				return maxPoints
			}
			return max(1, int(float64(maxPoints)*float64(rg.End-rg.Start)/float64(total)+0.5))
		}
		for _, rg := range regs {
			sg := NewSegment(rg.Tid, rg.Start, rg.End, req.Bin, points(rg), false)
			res.Segs = append(res.Segs, segOut{Chrom: f0.Refs[rg.Tid].Name, Start: rg.Start, End: rg.End,
				Bin: sg.Bin, K: sg.K, Unit: sg.Unit, FirstUnit: sg.FirstUnit, N: len(sg.Units)})
		}
		// all files share one pool of workers (small views of many samples
		// still use every thread)
		t0 := time.Now()
		j.stage.Store(fmt.Sprintf("计算 %d 个文件", len(files)))
		fsegs := make([][]*Segment, len(files))
		fidx := make([][]int, len(files))
		var jobs []FileSegs
		for fi, bf := range files {
			for k, rg := range regs {
				name := f0.Refs[rg.Tid].Name
				tid, ok := bf.refByName[name]
				if !ok {
					continue
				}
				end := min(rg.End, bf.Refs[tid].Len)
				if end <= rg.Start {
					continue
				}
				sg := NewSegment(tid, rg.Start, end, req.Bin, points(rg), true)
				// force the same unit grid as the first file
				if sg.K != res.Segs[k].K {
					sg = newSegmentK(tid, rg.Start, end, req.Bin, res.Segs[k].K)
				}
				fsegs[fi] = append(fsegs[fi], sg)
				fidx[fi] = append(fidx[fi], k)
			}
			jobs = append(jobs, FileSegs{bf, fsegs[fi]})
		}
		errs, err := ComputeMulti(ctx, jobs, req.Filter, s.nthreads(), &j.prog)
		if err == nil {
			err = firstWrong(errs)
		}
		if err != nil {
			return nil, err
		}
		ms := float64(time.Since(t0).Microseconds()) / 1000
		for fi, bf := range files {
			segs, idx := fsegs[fi], fidx[fi]
			tr := trackOut{ID: req.Files[fi], Name: displayName(bf), Ms: ms}
			if len(segs) == 0 {
				tr.Error, tr.NoChrom = "该文件中没有对应的染色体", true
			} else if e := errs[bf]; e != nil {
				tr.Error = e.Error()
			}
			tr.Segs = make([]trackSeg, len(regs))
			for k := range regs {
				n := res.Segs[k].N
				tr.Segs[k] = trackSeg{Mean: make([]float64, n), Cov: make([]float64, n),
					MinD: make([]uint32, n), MaxD: make([]uint32, n)}
				if res.Segs[k].K > 1 {
					tr.Segs[k].MinM, tr.Segs[k].MaxM = make([]float64, n), make([]float64, n)
				}
			}
			for si, sg := range segs {
				k := idx[si]
				ts := &tr.Segs[k]
				for i := range sg.Units {
					if i >= res.Segs[k].N {
						break
					}
					u := &sg.Units[i]
					if u.len == 0 {
						continue
					}
					ts.Mean[i] = round2(float64(u.sum) / float64(u.len))
					ts.Cov[i] = math.Round(1000*float64(u.cov)/float64(u.len)) / 10
					ts.MinD[i], ts.MaxD[i] = u.minD, u.maxD
					if ts.MinM != nil {
						ts.MinM[i], ts.MaxM[i] = round2(float64(u.minM)), round2(float64(u.maxM))
					}
				}
			}
			if len(segs) > 0 && tr.Error == "" {
				tr.Stats = StatsFromSegments(segs)
				for i := range tr.Stats.Dist {
					tr.Stats.Dist[i] = math.Round(tr.Stats.Dist[i]*1e6) / 1e6
				}
			}
			res.Tracks = append(res.Tracks, tr)
		}
		if req.GC && fa != nil {
			j.stage.Store("计算 GC 含量")
			res.GC = make([][]float64, len(res.Segs))
			for k, sg := range res.Segs {
				res.GC[k] = gcUnits(fa, sg)
				if ctx.Err() != nil {
					return nil, ctx.Err()
				}
			}
		}
		ok := true
		for _, t := range res.Tracks {
			ok = ok && t.Error == ""
		}
		if ok {
			s.cache.put(key, res)
		}
		return res, nil
	})
	return map[string]string{"job": j.ID}, nil
}

func newSegmentK(tid int, start, end, bin, k int64) *Segment {
	s := &Segment{Tid: tid, Start: start, End: end, Bin: bin, K: k, Unit: k * bin, hist: true}
	s.FirstUnit = start / s.Unit
	n := (end-1)/s.Unit - s.FirstUnit + 1
	s.Units = make([]unitAcc, n)
	for i := range s.Units {
		s.Units[i] = newUnit()
	}
	return s
}

// exportBase keeps a client-chosen download name to safe characters.
func exportBase(s string) string {
	var b strings.Builder
	n := 0
	for _, r := range s {
		if n >= 150 {
			break
		}
		if unicode.IsLetter(r) || unicode.IsDigit(r) || r == '.' || r == '-' || r == '_' {
			b.WriteRune(r)
		} else {
			b.WriteByte('_')
		}
		n++
	}
	return strings.TrimLeft(b.String(), ".")
}

func displayName(bf *BamFile) string {
	if bf.Sample != "" && !strings.Contains(bf.Name, bf.Sample) {
		return bf.Sample + " (" + bf.Name + ")"
	}
	return bf.Name
}

// gcUnits returns the GC% of each output unit (-1 where only N).
func gcUnits(fa *Fasta, sg segOut) []float64 {
	out := make([]float64, sg.N)
	var buf []byte
	const piece = 4 << 20
	gc := make([]uint64, sg.N)
	at := make([]uint64, sg.N)
	for x := sg.Start; x < sg.End; x += piece {
		e := min(x+piece, sg.End)
		buf = fa.Fetch(sg.Chrom, x, e, buf)
		for i, c := range buf {
			u := (x+int64(i))/sg.Unit - sg.FirstUnit
			gc[u] += uint64(gcTable[c])
			at[u] += uint64(acgtTable[c])
		}
	}
	for i := range out {
		if at[i] == 0 {
			out[i] = -1
		} else {
			out[i] = round2(100 * float64(gc[i]) / float64(at[i]))
		}
	}
	return out
}

// ---------------------------------------------------------------- export

func (s *server) apiExport(w http.ResponseWriter, r *http.Request) (any, error) {
	var req viewReq
	if err := json.Unmarshal([]byte(r.URL.Query().Get("q")), &req); err != nil {
		return nil, fmt.Errorf("参数错误: %v", err)
	}
	f0, regs, err := s.resolveView(&req)
	if err != nil {
		return nil, err
	}
	files := make([]*BamFile, len(req.Files))
	for i, id := range req.Files {
		if files[i], err = s.file(id); err != nil {
			return nil, err
		}
	}
	o := &ExportOpts{Files: files, Regions: regs, Bin: req.Bin, Filter: req.Filter, Threads: s.nthreads()}
	if req.Format != "site" && req.Format != "siteall" && req.Step > 0 && req.Step != req.Bin {
		if err := checkStep(req.Bin, req.Step, req.Format == "bedgraph" && len(files) == 1); err != nil {
			return nil, err
		}
		o.Step = req.Step
	}
	for _, f := range files {
		o.Labels = append(o.Labels, displayName(f))
	}
	ext := ".txt"
	switch req.Format {
	case "site", "siteall":
		o.Bin = 0
		o.Site = 1
		if req.Format == "siteall" {
			o.Site = 2
		}
		ext = ".depth.txt"
	case "bedgraph":
		o.WinFmt = "bedgraph"
		ext = ".bedgraph"
	case "detail":
		o.WinFmt = "detail"
		ext = ".win.detail.txt"
	default:
		o.WinFmt = "pandepth"
		ext = ".win.stat.txt"
	}
	if len(files) > 1 && o.Bin > 0 {
		o.WinFmt = "matrix"
		ext = ".matrix.txt"
	}
	s.mu.Lock()
	if req.GC && o.Bin > 0 && o.WinFmt != "bedgraph" {
		o.GC = s.fasta
	}
	s.mu.Unlock()
	where := "genome"
	if req.Mode != "genome" {
		where = fmt.Sprintf("%s_%d-%d", f0.Refs[regs[0].Tid].Name, regs[0].Start+1, regs[0].End)
	}
	base := strings.TrimSuffix(f0.Name, filepath.Ext(f0.Name))
	if len(files) > 1 {
		base = fmt.Sprintf("%d_samples", len(files))
	}
	name := fmt.Sprintf("%s_%s_bin%d%s", base, where, req.Bin, ext)
	if o.Step > 0 {
		name = fmt.Sprintf("%s_%s_win%d_step%d%s", base, where, req.Bin, o.Step, ext)
	}
	if o.Site > 0 {
		name = fmt.Sprintf("%s_%s%s", base, where, ext)
	}
	if n := exportBase(req.Name); n != "" {
		name = n + ext
	}
	var out io.Writer = w
	var bw *bgzfWriter
	if req.Gzip {
		name += ".gz"
		w.Header().Set("Content-Type", "application/gzip")
	} else {
		w.Header().Set("Content-Type", "text/plain; charset=utf-8")
	}
	w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(name))
	if req.Gzip {
		bw = newBGZFWriter(w, s.nthreads())
		out = bw
	}
	begin := int64(0) // of the text, without a header
	if o.Site > 0 {
		o.SiteOut = out
		if len(files) > 1 || req.Header {
			hdr := "#Chr\tPos"
			for _, l := range o.Labels {
				hdr += "\t" + l
			}
			fmt.Fprintln(out, hdr)
			begin = int64(len(hdr)) + 1
		}
		if bw == nil {
			o.SiteOut = &replayWriter{w: out}
		}
	} else {
		o.WinOut = &replayWriter{w: out}
	}
	err = Export(r.Context(), o)
	for s.mended(r.Context(), nil, &err) { // what has been sent already is right
		for _, x := range []*io.Writer{&o.SiteOut, &o.WinOut} {
			switch t := (*x).(type) {
			case *replayWriter:
				t.rewind()
			case *bgzfWriter:
				t.flushBlock()
				*x = &replayWriter{w: t, done: t.text - begin, skip: t.text - begin}
			}
		}
		err = Export(r.Context(), o)
	}
	if err != nil {
		fmt.Fprintf(out, "# ERROR: %v\n", err)
	}
	if bw != nil {
		bw.Close()
	}
	return nil, errStreamed
}

// ---------------------------------------------------------------- result cache

type resultCache struct {
	mu    sync.Mutex
	max   int
	order []string
	m     map[string]*depthResult
}

func newResultCache(n int) *resultCache { return &resultCache{max: n, m: map[string]*depthResult{}} }

func cacheKey(req viewReq, files []*BamFile, maxPoints int, ref string) string {
	var b strings.Builder
	for _, f := range files {
		fmt.Fprintf(&b, "%s|%d|%d|%s;", f.Path, f.Size, f.ModTime.UnixNano(), f.IdxPath)
	}
	fmt.Fprintf(&b, "%s|%s|%d|%d|%d|%d|%+v|%v|%s", req.Mode, req.Chrom, req.Start, req.End, req.Bin, maxPoints, req.Filter, req.GC, ref)
	return b.String()
}

func (c *resultCache) get(k string) (*depthResult, bool) {
	c.mu.Lock()
	defer c.mu.Unlock()
	r, ok := c.m[k]
	if ok {
		for i, x := range c.order {
			if x == k {
				c.order = append(append(c.order[:i:i], c.order[i+1:]...), k)
				break
			}
		}
	}
	return r, ok
}

func (c *resultCache) put(k string, r *depthResult) {
	c.mu.Lock()
	defer c.mu.Unlock()
	if _, ok := c.m[k]; !ok {
		c.order = append(c.order, k)
	}
	c.m[k] = r
	for len(c.order) > c.max {
		delete(c.m, c.order[0])
		c.order = c.order[1:]
	}
}

// ---------------------------------------------------------------- annotation

func annotInfo(a *Annotation) map[string]any {
	return map[string]any{"path": a.Path, "format": a.Format, "genes": len(a.Genes), "transcripts": len(a.Tx), "chroms": len(a.byChrom)}
}

func (s *server) getAnnot() *Annotation {
	s.mu.Lock()
	defer s.mu.Unlock()
	return s.annot
}

func (s *server) apiAnnot(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		Path string `json:"path"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	p := strings.Trim(strings.TrimSpace(req.Path), `"'`)
	if p == "" {
		s.mu.Lock()
		s.annot = nil
		s.mu.Unlock()
		return map[string]any{"annot": nil}, nil
	}
	j := s.newJob("annot", "annot", func(ctx context.Context, j *Job) (any, error) {
		j.stage.Store("读取注释")
		a, err := LoadAnnotation(p, &j.prog)
		if err != nil {
			return nil, err
		}
		s.mu.Lock()
		s.annot = a
		var f0 *BamFile
		for _, id := range s.order {
			f0 = s.files[id]
			break
		}
		s.mu.Unlock()
		info := annotInfo(a)
		if f0 != nil { // how many annotation sequences match the BAM
			matched := 0
			for c := range a.byChrom {
				if _, ok := f0.RefID(c); ok {
					matched++
				}
			}
			info["matched"] = matched
		}
		return info, nil
	})
	return map[string]string{"job": j.ID}, nil
}

type geneOut struct {
	I      int        `json:"i"`
	ID     string     `json:"id"`
	Name   string     `json:"name"`
	Type   string     `json:"type,omitempty"`
	Chrom  string     `json:"chrom"`
	S      int64      `json:"s"`
	E      int64      `json:"e"`
	Strand string     `json:"st"`
	NTx    int        `json:"ntx"`
	Ex     [][2]int64 `json:"ex,omitempty"`
	CDS    [][2]int64 `json:"cds,omitempty"`
}

func geneJSON(a *Annotation, i int, detail bool) geneOut {
	g := &a.Genes[i]
	o := geneOut{I: i, ID: g.ID, Name: g.Name, Type: g.Type, Chrom: g.Chrom, S: g.Start, E: g.End, Strand: string(g.Strand), NTx: len(g.Tx)}
	if detail {
		for _, x := range g.Exons {
			o.Ex = append(o.Ex, [2]int64{x.S, x.E})
		}
		for _, x := range g.CDS {
			o.CDS = append(o.CDS, [2]int64{x.S, x.E})
		}
	}
	return o
}

func (s *server) apiGenes(w http.ResponseWriter, r *http.Request) (any, error) {
	a := s.getAnnot()
	if a == nil {
		return map[string]any{"genes": []geneOut{}}, nil
	}
	q := r.URL.Query()
	st, _ := strconv.ParseInt(q.Get("start"), 10, 64)
	en, _ := strconv.ParseInt(q.Get("end"), 10, 64)
	idx := a.GenesIn(q.Get("chrom"), st, en)
	const maxGenes = 3000
	truncated := len(idx) > maxGenes
	if truncated { // keep the longest genes so the overview stays meaningful
		sort.Slice(idx, func(i, j int) bool {
			return a.Genes[idx[i]].End-a.Genes[idx[i]].Start > a.Genes[idx[j]].End-a.Genes[idx[j]].Start
		})
		idx = idx[:maxGenes]
		sort.Ints(idx)
	}
	detail := en-st <= 20_000_000
	out := make([]geneOut, 0, len(idx))
	for _, i := range idx {
		out = append(out, geneJSON(a, i, detail))
	}
	return map[string]any{"genes": out, "truncated": truncated, "total": len(a.GenesIn(q.Get("chrom"), st, en)), "chrom": q.Get("chrom"), "start": st, "end": en}, nil
}

func (s *server) apiGeneSearch(w http.ResponseWriter, r *http.Request) (any, error) {
	a := s.getAnnot()
	if a == nil {
		return map[string]any{"genes": []geneOut{}}, nil
	}
	lim, _ := strconv.Atoi(r.URL.Query().Get("limit"))
	if lim <= 0 || lim > 100 {
		lim = 20
	}
	var out []geneOut
	for _, i := range a.Search(r.URL.Query().Get("q"), lim) {
		out = append(out, geneJSON(a, i, false))
	}
	return map[string]any{"genes": out}, nil
}

type geneStatRow struct {
	G     int    `json:"g"`
	ID    string `json:"id"`
	Name  string `json:"name"`
	Chrom string `json:"chrom"`
	S     int64  `json:"s"`
	E     int64  `json:"e"`
	Len   int64  `json:"len"`
}

type geneStatTrack struct {
	ID   string    `json:"id"`
	Name string    `json:"name"`
	Mean []float64 `json:"mean"`
	Cov  []float64 `json:"cov"`
}

func (s *server) apiGeneStats(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		viewReq
		Scope   string `json:"scope"`   // view | all
		Feature string `json:"feature"` // CDS | exon | gene
		Level   string `json:"level"`   // gene | tx
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	req.Filter.normalize()
	a := s.getAnnot()
	if a == nil {
		return nil, errors.New("请先加载基因注释文件")
	}
	files := make([]*BamFile, len(req.Files))
	for i, id := range req.Files {
		var err error
		if files[i], err = s.file(id); err != nil {
			return nil, err
		}
		if files[i].index() == nil {
			return nil, fmt.Errorf("%s 没有索引", files[i].Name)
		}
	}
	if len(files) == 0 {
		return nil, errors.New("请先添加 BAM 或 CRAM 文件")
	}
	var genes []int
	if req.Scope == "view" && req.Mode != "genome" {
		genes = a.GenesIn(req.Chrom, req.Start, req.End)
	} else {
		genes = allGenes(a)
	}
	feature := req.Feature
	if feature != "exon" && feature != "gene" {
		feature = "CDS"
	}
	rows := a.StatRows(genes, feature, req.Level != "tx")
	kept := rows[:0]
	for _, r := range rows {
		if _, ok := files[0].RefID(r.Chrom); ok {
			kept = append(kept, r)
		}
	}
	rows = sortRowsByRef(files[0], kept)
	j := s.newJob("genestats", "genestats", func(ctx context.Context, j *Job) (any, error) {
		out := map[string]any{"feature": feature, "level": req.Level, "scope": req.Scope}
		rs := make([]geneStatRow, len(rows))
		for i, r := range rows {
			rs[i] = geneStatRow{G: r.Gene, ID: r.ID, Name: r.Name, Chrom: r.Chrom, S: r.Start, E: r.End, Len: ivLen(r.Ivs)}
		}
		var tracks []geneStatTrack
		for k, bf := range files {
			j.stage.Store(fmt.Sprintf("统计 %s (%d/%d)", bf.Name, k+1, len(files)))
			res, err := FeatureStats(ctx, bf, rows, req.Filter, s.nthreads(), &j.prog)
			if err != nil {
				return nil, err
			}
			t := geneStatTrack{ID: req.Files[k], Name: displayName(bf), Mean: make([]float64, len(rows)), Cov: make([]float64, len(rows))}
			for i := range rows {
				L := rs[i].Len
				t.Mean[i] = round2(ratio(res[i].sum, L))
				t.Cov[i] = round2(pct(res[i].cov, L))
			}
			tracks = append(tracks, t)
		}
		out["rows"], out["tracks"] = rs, tracks
		return out, nil
	})
	return map[string]string{"job": j.ID}, nil
}

// ---------------------------------------------------------------- app lifecycle

// reuseRunning asks a depthtrace already listening on port to open the files,
// opens the browser on it and returns true.
func reuseRunning(port int, token string, files []string, browser bool) bool {
	base := fmt.Sprintf("http://127.0.0.1:%d", port)
	cl := &http.Client{Timeout: 2 * time.Second}
	req, _ := http.NewRequest("GET", base+"/api/info", nil)
	req.Header.Set("X-Token", token)
	resp, err := cl.Do(req)
	if err != nil {
		return false
	}
	var info map[string]any
	ok := resp.StatusCode == 200 && json.NewDecoder(resp.Body).Decode(&info) == nil && info["version"] != nil
	resp.Body.Close()
	if !ok {
		return false
	}
	for _, f := range files {
		if abs, err := filepath.Abs(f); err == nil {
			b, _ := json.Marshal(map[string]string{"path": abs})
			r, _ := http.NewRequest("POST", base+"/api/open", strings.NewReader(string(b)))
			r.Header.Set("X-Token", token)
			r.Header.Set("Content-Type", "application/json")
			if resp, err := cl.Do(r); err == nil {
				resp.Body.Close()
			}
		}
	}
	u := base + "/?token=" + token
	fmt.Printf("depthtrace 已在运行，打开: %s\n", u)
	if browser {
		openBrowser(u)
	}
	return true
}

// idleExit ends an app-mode process some minutes after the last page closed.
func (s *server) idleExit() {
	limit, tick := 5*time.Minute, 30*time.Second
	if v, err := strconv.Atoi(os.Getenv("DEPTHTRACE_IDLE_SEC")); err == nil && v > 0 { // for tests
		limit, tick = time.Duration(v)*time.Second, time.Second
	}
	for range time.Tick(tick) {
		idle := time.Since(time.Unix(0, s.lastSeen.Load()))
		if idle < limit {
			continue
		}
		busy := false
		s.mu.Lock()
		for _, j := range s.jobs {
			select {
			case <-j.done:
			default:
				busy = true
			}
		}
		s.mu.Unlock()
		if !busy {
			os.Exit(0)
		}
	}
}

func (s *server) apiQuit(w http.ResponseWriter, r *http.Request) (any, error) {
	if r.Method != http.MethodPost {
		return nil, errors.New("需要 POST")
	}
	go func() {
		time.Sleep(300 * time.Millisecond)
		os.Exit(0)
	}()
	return map[string]bool{"ok": true}, nil
}

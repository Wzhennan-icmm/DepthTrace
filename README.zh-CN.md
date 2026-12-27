# DepthTrace

[English](README.md) · **简体中文** · [更新记录](CHANGELOG.md) · [开发计划](docs/roadmap.zh-CN.md) · [MIT 许可证](LICENSE)

**从 BAM 绘制测序深度图，追溯每个位置的深度差异。** 同一份 BAM 换一套过滤条件后，哪些位点的深度会降到 10× 以下？DepthTrace 可以叠加显示两套规则的结果，列出改变计数的比对记录，并导出证据表和复算清单。

浏览器界面支持逐碱基或按窗口查看多个样本。命令行支持批量生成 SVG、PDF 和 PanDepth 格式的统计表。两套规则的比较限于同一份 BAM。主程序是单个可执行文件，运行时无需 Python、samtools 或 htslib。

## 从源码快速开始

在含有 `go.mod` 的源码根目录运行以下命令。编译需要 Go 1.24 或更高版本。下面的示例适用于 macOS 和 Linux。

```sh
go build -o depthtrace .
./depthtrace version
./depthtrace gui
```

Windows PowerShell 下运行 `go build -o depthtrace.exe .`，然后运行 `.\depthtrace.exe gui`。后文用 `depthtrace` 表示已放入 `PATH` 的程序。直接在源码目录运行时请改用 `./depthtrace`。

如果有 Python 3 和 NumPy，还可以用随附的[模拟示例](examples/README.md)复算旧版清单，并查看模拟区域的深度图。

```sh
DEPTHTRACE="$PWD/depthtrace" sh examples/run_example.sh
./depthtrace plot -i examples/demo/scenario.bam -R chrS:1-120000 -o scenario.svg
```

## 从 deptrace 迁移到 DepthTrace

2.2.1 是改名兼容版，沿用 2.2.0 的算法和计数规则。2.0 及以前版本使用 `bamdepth`，2.1.0 和 2.2.0 使用 `deptrace`。

- 把脚本中调用本软件的命令从 `deptrace` 改为 `depthtrace`。子命令和选项保持不变。macOS 应用名为 `DepthTrace.app`。
- 环境变量前缀改为 `DEPTHTRACE_`，例如 `DEPTHTRACE_LANG=en` 和 `DEPTHTRACE_NOASM=1`。未设置新变量时，程序回退到对应的 `DEPTRACE_*` 旧变量。
- 规则、计数和清单仍使用 `deptrace-policy/1`、`deptrace-counting/3` 和 `deptrace-manifest/2`。比较结果的轨道和证据文件沿用原有头部，保留其中的旧名称，以便核对历史摘要。请保留旧清单和结果文件原样，用 `depthtrace replay -manifest review/manifest.json` 复算已有的比较结果。
- 本文截图和示例图来自旧版，可能显示旧名称。下列性能和验证数据来自 2.2.0 及更早版本。

## 历史性能对比（2.2.0 与 2.1.0）

在同一台 2 核云主机上轮流运行 2.2.0 和 2.1.0，逐项核对输出。下表列出四个模拟数据集分别使用 1 和 2 个线程时的提速倍数，每项取 3 次运行的中位数。完整表格见下文「2.2.0 性能测试细节」。

| 工作 | 比 2.1.0 快 |
|---|---|
| 窗口统计（`depth -w`） | 1.7–2.6 倍 |
| 窗口统计，只计碱基质量 ≥ 20（`-bq 20`） | 2.7–3.9 倍 |
| 逐位点深度（`depth -a`） | 2.6–3.5 倍，文件小约 40%，内存约减半 |
| 建索引（`index`） | 2.2–3.1 倍 |
| 规则对比（`compare`） | 1.7–2.6 倍；两套规则只差碱基质量时 2.1–6.6 倍 |
| 批量出图 100 张（`plot`） | 1.8–2.3 倍 |
| 图形界面：整条染色体第一次显示 | 2.1–2.4 倍 |
| 图形界面：看过之后换 MAPQ、flag、窗口大小 | 17–58 倍（整条 10–20 Mb 染色体约 30 毫秒）；打开规则对比 7–14 倍 |

计数规则仍为 `deptrace-counting/3`，命令和选项不变，旧清单可以直接复算。x86-64 以外的 CPU（包括 Apple 芯片）用通用代码，提速会小一些，见「限制」。

**2.1 版**按外部评审意见改进：界面与命令行同一复算标准（`replay`、`verify`、结果包），输入内容身份（`-identity`、`record_key`），配对重叠与过滤的交互有明确定义（`mate_transfer`，正负贡献分列），碱基质量阈值（`-bq`），不可判断属性的敏感性（`compare -sensitivity`），跨工具对照（`depthtrace recipe`），英文帮助和可复现示例（`examples/`）。

![旧版界面截图](screenshot.png)

![旧版的 8 种图形样式](styles.png)

## 为什么快

| 做法 | 说明 |
|---|---|
| 用索引只读需要的区域 | 读取 `.bai` / `.csi`，用 bin + 线性索引（CSI 用 loffset）裁剪，只解压与当前区域重叠的 BGZF 块 |
| 一个线程同时解压 4 个块 | DEFLATE 的每个符号都要等前一个解完才知道从哪里开始，单独解一个块时 CPU 大部分时间在等待。BGZF 的块互相独立，所以每个线程把 4 个块的解码步骤交错排在同一个循环里，循环里几乎没有取决于数据的分支。支持 AVX2 和 BMI2 的 x86-64 CPU（2013 年以后的多数机型）用汇编；Apple 芯片、ARM 和更老的 CPU 用同样算法的通用代码，会慢一些。每块的 CRC-32 都核对 |
| 差分数组算深度 | 每个比对块只做两次加减（起点 +1，终点 −1），再一次前缀和，复杂度 O(reads + 碱基数)，不是 pileup；前缀和、窗口统计、阈值计数一次处理 8 个位置（AVX2） |
| 按位集合处理碱基质量 | 设了 `-bq` 时，一条 read 计入的位置散成许多小段；改为每个位置一个二进制位，质量比较一次 32 个碱基，扣除配对重叠、两套规则求差、按窗口计数都是整字的位运算 |
| 区间级并行，内存与基因组大小无关 | 区域切成多个任务（短读长约 64 kb–2 Mb，长读长更大），单条染色体也能用满所有核心；每个任务只用自己窗口大小的数组。文本格式化和压缩也在各任务里完成，最后只按顺序写文件 |
| 按内容规律压缩输出 | 输出的 `.gz` 默认级别 1，用自写的编码器。逐位点深度和 `compare` 的逐碱基轨道每行都由上一行变化而来，直接写出压缩序列、不做匹配搜索，比通用压缩的级别 9 还小（逐位点约小 24%，轨道合计小 10–20%） |
| 比对摘要（图形界面） | 看过的区域，每条比对在内存里留约 8 字节的摘要（起点、MAPQ、flag、比对块；用到一致度、比对长度、唯一比对或配对重叠时再加几项，第一次用到时要再读一遍）。之后平移、缩放、换过滤条件、换窗口大小、开规则对比都由摘要计算，不再读 BAM。只有碱基质量过滤每次都要读 BAM |
| 解压块缓存 | 碱基质量过滤的重复查询，以及批量出图时重叠、很近的区域，共用已解压的块（`plot -cache`，默认 64 MB；区域互不相干时自动不用）。缓存和摘要都与文件内容绑定，磁盘上的文件被替换后自动失效 |
| 一次读取，多份输出 | `plot` 的图、逐碱基文本和窗口统计只读一遍 BAM，多个样本、多张图并行计算；`compare` 一次解压同时按两套规则计数 |
| 性能剖析 | `depth`、`plot`、`compare` 加 `-profile`，结束时报告解压的块数（含重复解压）和速度、读取字节、缓存命中、各阶段用时和峰值内存 |

图形界面的内存上限用 `gui -cache` 设置（默认 512 MB，其中 3/4 用于比对摘要、1/4 用于解压块；`-cache 0` 两者都关闭）。

## 2.2.0 性能测试细节

`bench/fair_matrix.py` 固定输出项目、核对结果一致，再比较时间和资源。以下在开发用的 2 核 x86-64 云主机（2.3 GHz，支持 AVX-512）上测得，3 次取中位数；这台虚拟机的重复误差约 ±15%。数据都是模拟的：

- 短读长：`testdata/bigbench_gen.py`，20 Mb、30×、150 bp，序列和质量完全随机（最难压缩，BAM 602 MB）；`testdata/realbench_gen.py`，同样规模，reads 取自同一条参考序列、质量按 NovaSeq 分档（更接近真实数据，233 MB）。
- 长读长：`testdata/longread_gen.py`，10 Mb、30×、读长中位数约 12 kb、1% 为 100–300 kb 的超长 reads（397 MB）；另一个同规模的文件碱基质量呈钟形分布（312 MB）。

**2.2.0 对 2.1.0**（秒；依次为短读长 602 MB、短读长 233 MB、长读长 397 MB、长读长 312 MB；完整结果：`bench/results/fair_matrix_2.2.0.md`）：

| 工作 | 1 线程：2.1.0 → 2.2.0 | 2 线程：2.1.0 → 2.2.0 |
|---|---|---|
| `depth -w 1000` | 2.78→1.43、1.88→0.92、1.93→0.78、1.98→0.80 | 1.49→0.82、1.25→0.56、1.13→0.45、1.28→0.57 |
| `depth -w 1000 -bq 20` | 6.01→1.84、3.30→1.15、3.80→0.98、3.23→1.18 | 2.67→0.97、1.78→0.60、2.21→0.71、2.35→0.72 |
| `depth -a` | 5.67→1.94、4.23→1.54、3.77→1.08、3.55→1.08 | 3.29→1.29、2.43→0.80、2.03→0.67、2.20→0.71 |
| `index` | 4.12→1.58、2.65→0.85、2.34→0.82、2.32→1.01 | 2.24→1.04、1.42→0.57、1.36→0.46、1.42→0.55 |
| `compare` 默认 vs `q=30,P`，逐碱基轨道 | 4.10→2.25、2.95→1.38、5.67→2.25、5.89→2.25 | 2.48→1.29、1.84→0.89、3.49→1.38、3.35→1.27 |
| `compare` 默认 vs `bq=20`，1 kb 窗口 | 10.39→2.81、4.68→2.21、10.55→1.59、9.81→1.51 | 5.12→1.72、2.82→1.13、6.18→0.97、6.63→1.08 |
| `plot` 100 个区域 | 1.02→0.51、0.82→0.36、2.00→1.08、1.95→0.92 | 0.65→0.37、0.53→0.26、1.30→0.73、1.43→0.72 |
| 界面，整条染色体第一次显示 | | 2.05→0.98、1.38→0.59、1.13→0.48、1.26→0.61 |
| 界面，再改为 MAPQ ≥ 30 | | 1.91→0.033、1.09→0.032、0.64→0.027、0.59→0.029 |
| 界面，与 MAPQ ≥ 30 对比 | | 2.09→0.15、1.48→0.18、0.76→0.11、0.74→0.10 |

提速主要来自把一个核心里原本空闲的执行单元用满，所以同一物理核的另一个超线程也在忙时，提速会比上表小。

**2.2.0 的其他工作**（短读长 602 MB，2 线程）：

| 工作 | 结果 |
|---|---|
| 两套规则（默认 vs MAPQ≥30 + 主比对，1 kb 窗口）：跑两次 `depth`，对一次 `compare` | 1.75 s / CPU 3.28 s / 43 MB / 解压 40,684 块，对 1.22 s / CPU 2.28 s / 87 MB / 21,415 块；2 万个窗口的 A、B 深度和完全相同。`compare` 少解压一半、快约 30%，代价是内存加倍、输出更大 |
| 冷 / 热页缓存（`depth -w 1000`；`compare`） | 1.14 / 0.93 s；1.53 / 1.22 s。`posix_fadvise` 只能清掉虚拟机自己的页缓存，宿主机的缓存仍在，真正从磁盘读会更慢：现在 2 个线程每秒处理约 0.7 GB 的 BAM，已超过 SATA 固态硬盘和多数网络盘的读取速度，这时瓶颈是磁盘 |
| 界面固定查询序列：12 个依次平移 125 kb 的 500 kb 视图 | `-cache 0`：p50 31 ms、p95 42 ms；512 MB：p50 17 ms、p95 50 ms。同样视图换过滤条件：33 ms 对 8 ms。同样视图再看一次由结果缓存直接返回（3 ms） |
| 取消整条染色体的任务 | `-cache 0`：内存 12 → 41 → 13 MB；512 MB：16 → 52 → 40 MB，其中 27 MB 是保留的比对摘要。任务和 goroutine 都回到原来数量 |
| 批量出图 100 张（SVG + 逐碱基文本） | 缓存关 0.37 s / 31 MB；64 MB 0.29 s / 146 MB；256 MB 0.39 s / 308 MB；图和数据逐字节相同。时间差别接近测量误差，内存差别是实在的 |
| 逐位点输出 2000 万行 | 任何 `-zlevel` 都是 1.0–1.3 s、37.5 MB、内存约 45 MB；2.1.0 为 3.1 s / 66 MB（级别 1）和 5.7 s / 49 MB（级别 5）；解压后内容相同 |
| 线程 1 → 2 | 加速 1.5–1.8 倍（短读长、长读长、2 万个分散 BED 区间、5000 个重叠 BED 区间、长读长 `compare`）；8–32 线程需要在多核服务器上用同一脚本测 |
| “每块只解压一次” | 短读长成立：重复解压 67 / 20,275 块（0.3%）。长读长不完全成立：跨任务边界的 reads 让边界块被相邻任务各解压一次，2 线程时重复 654 / 8,288 块（7.9%），`compare` 13% |

所有命令和图形界面默认用全部 CPU 核，可以用 `-t`（或 `-threads`）限制，见下文「线程数」。整条染色体视图需要解压该染色体的全部数据，耗时主要取决于 BAM 大小；放大后只读取所需区域，基本是即时的。没有在同一台机器上与 samtools、mosdepth、PanDepth 对比速度。

## 运行打包后的程序

以下是 2.2.1 的打包文件名和使用方法。源码编译和打包命令见文末。

| 系统 | 文件 | 打开方式 |
|---|---|---|
| macOS 11+（Apple 芯片和 Intel 通用） | `depthtrace-v2.2.1-macOS.zip` | 解压后将 `DepthTrace.app` 拖进「应用程序」，双击打开 |
| Linux x86_64 / ARM64 | `depthtrace-v2.2.1-linux.tar.gz` | 解压后运行 `sh install.sh`，应用菜单里会出现「DepthTrace」 |
| Windows 10/11 x86_64 | `depthtrace-windows-amd64.exe` | 双击打开 |

三个平台的界面、画图和命令行功能完全相同。打开后会自动在浏览器里显示界面，程序本身在后台运行。

- **macOS**：第一次打开时，在「应用程序」里右键这个应用，选「打开」，再点「打开」。macOS 15 及以上如果还是打不开，到「系统设置 → 隐私与安全性」页面底部点「仍要打开」。本应用没有苹果开发者证书签名，所以只需这样允许一次。没有窗口和 Dock 图标；再次双击会直接打开已在运行的页面。命令行用法见压缩包里的「安装说明.txt」。
- **Linux**：`tar xzf depthtrace-v2.2.1-linux.tar.gz && cd depthtrace-v2.2.1-linux && sh install.sh`，不需要 root，会安装 `~/.local/bin/depthtrace` 和菜单图标；`sh install.sh --uninstall` 卸载。服务器上不安装也能直接用：`./depthtrace-linux-amd64 gui ...` 或 `./depthtrace-linux-amd64 plot ...`。
- **Windows**：双击 exe，会出现一个显示网址的黑色窗口并自动打开浏览器，关闭这个窗口即退出。
- **退出**：点页面右上角的「退出」。从 macOS 应用或 Linux 菜单启动时，关闭浏览器页面 5 分钟后也会自动退出。
- 也可以直接带上文件：`depthtrace gui -r ref.fa -g genes.gff3 a.bam b.bam`（`-r` 参考基因组，`-g` 基因注释，都可省略）。

### 在远程服务器上用图形界面

BAM 通常在服务器上，不需要下载到本地：

```bash
# 服务器上
./depthtrace-linux-amd64 gui -t 16 /data/sample.bam
# 本地电脑（终端里会显示具体端口和链接）
ssh -L 8765:127.0.0.1:8765 用户名@服务器
```

然后在本地浏览器打开终端里显示的链接（带 `?token=…`）。令牌防止同一台服务器上的其他人访问你的文件；默认只监听 127.0.0.1。如需局域网直接访问，可用 `-host 0.0.0.0`，链接里仍然带令牌。

不想开图形界面时，直接在服务器上用 `depthtrace plot` 出图（见下文），将 SVG / PDF 保存到服务器上的输出目录。

### 线程数

`depth`、`plot`、`index`、`gui`、`compare`、`evidence`、`replay` 都有 `-t`（也可以写 `-threads`）：

- 默认用全部 CPU 核；`-t 0` 也表示全部。
- 设了以后程序最多占用这么多个 CPU 核（包括输出压缩），适合在多人共用的服务器上限制占用，例如 `-t 8`。
- 最多为 CPU 核数的 4 倍，超过时自动减到 4 倍并给出提示。
- 结果与线程数无关：同样的输入，`-t 1` 和 `-t 64` 的输出逐字节相同。
- 图形界面里点状态栏的「N 线程」可以随时修改（例如从 macOS 应用或 Linux 菜单启动、没有命令行可用时），设置保存在浏览器里，下次打开自动使用；如果启动时用 `-t` 指定了线程数，则以命令行为准。

## 图形界面

- **添加 BAM**：用内置文件浏览器选择（Ctrl/⌘ 多选），或把路径粘贴到输入框后回车。没有索引的 BAM 点「建立索引」即可，会生成 `.bai`；有长度超过 512 Mb 的染色体时生成 `.csi`，例如小麦。目录不可写时索引只保存在内存里。
- **导航**：在区域框输入 `chr1`、`chr1:1,000,000-2,000,000`、`chr1:1.5M-2M`；拖动选择区域放大，滚轮缩放，Shift+拖动平移，双击缩小，顶部染色体条可单击或拖动；「全基因组」把所有染色体拼接显示，单击某条染色体进入。
- **Bin**：勾选「自动」时每个像素约对应一个 bin，放大到足够近就自动变成逐位点，显示为柱状。手动设置 bin（如 1 kb）后缩小视图，一个像素会包含多个 bin，这时浅色范围带显示这些 bin 均值的最小到最大值，不会丢失尖峰。
- **过滤**：工具栏有 MAPQ 下限和「比对类型」下拉框：全部比对 / **唯一比对** / **最优比对**（每条 read 只用主比对，三代测序常用）/ 唯一+最优。「过滤 ▾」里还可以设**一致度**、**比对长度**和**碱基质量**下限、排除 flag（默认 1796）、必须包含的 flag、缺失位点是否计入（`-J`）、配对 reads 重叠部分只计一次（`-s`），以及 MAPQ = 255、无法判断一致度、没有碱基质量的 reads 是保留还是去除。各项的含义见下文「计数规则」和「比对质量过滤」。
- **规则对比**（工具栏「对比 ▾」）：勾选「启用对比」后，规则 A 是工具栏当前的过滤条件，规则 B 在弹出框里设（可一键设为 A、A + MAPQ≥30、A + 最优比对，或「A，不可判断→去除」做敏感性检查），再设覆盖阈值 T。每个样本画出 A（彩色）和 B（灰色）两条深度，下方的 Δ 轨道向上是只按 A 计数的深度、向下是只按 B 计数的深度，黑线是净差 A − B。底部「规则对比」页列出每个样本的 A/B 平均深度、中位数、覆盖度、跨过阈值 T 的碱基数和原因组合表（含逐位点的“只在 A / 只在 B 计入”）。
  - **单击图上某个位置**，列出该位置所在 bin 的精确结果：A、B 深度（单碱基时就是深度本身）、差值 = 只在 A − 只在 B + 计数方式、逐位点正负贡献、可复制的 IGV 位置，以及两套规则计数不同的全部 reads（证据，预览前 300 条，标出总数；「列出当前视图的证据」则是整个视图）。证据表显示比对类型（主 / 补充 / 次要）、只在 A / B 计入的碱基、计入片段、内容记录键和扣除重叠的另一端，悬停看完整内容。
  - 「导出证据 TSV」下载全量证据；「导出复算清单」按与命令行 `compare` 完全相同的方式计算所选范围的无损结果，清单里记录它们的内容摘要和能重现它们的命令，交给 `depthtrace replay` 逐项核对；「导出结果包」再附上这些无损结果本身（zip），可用 `depthtrace verify` 核对。视图、bin、像素宽度只作为呈现信息记录，不参与核对。
- **图形样式**（工具栏「样式」下拉框，或「显示」菜单）：
  | 样式 | 适合 |
  |---|---|
  | 自动 | 点少时显示柱状，点多时显示面积 |
  | 面积 / 阶梯线 | 经典覆盖度轨道，每个 bin 画成水平一段 |
  | 折线 | 连接各 bin 中心，适合看趋势 |
  | 点 | 每个 bin 一个点，适合看 CNV、离群值 |
  | 点+线 | 点数不多时既看数值又看走势 |
  | 柱状 | 逐位点或 bin 较大时 |
  | 热图 | 多个样本并排比较，所有样本共用一套色阶 |

  另外可调：线宽、点大小、不透明度、**平滑曲线**（3–61 点移动平均，叠加在原始数据上，适合看 CNV），以及每个样本的颜色（单击文件标签上的色块修改，下次打开仍会保留）。
- **显示**：分轨或叠加、线性或对数 Y 轴、稳健上限（按 99.5% 分位数，避免少数高峰把曲线压扁，超出部分悬停可看）、统一或固定 Y 轴、轨道高度、深色模式。
- **基因注释**：右上角「基因注释」加载 GFF3 / GTF / BED（含 BED12，可为 .gz）。深度图下方显示基因结构（粗框为 CDS，细框为 UTR/外显子，箭头表示链方向）；悬停看基因信息，单击放大到该基因；在区域框里直接输入基因名或 ID（如 `TP53`）会出现候选并跳转。染色体名 `chr1`↔`1`、`chrM`↔`MT` 会自动对应。
- **基因统计**（底部「基因统计」页）：当前视图或全部基因，按 CDS / 外显子 / 整个基因，按基因合并或按转录本（与 PanDepth 相同），列出每个样本的平均深度和覆盖度；可排序、筛选，单击一行跳到该基因，可导出 CSV。适合找缺失、低覆盖的基因。
- **统计表**：按当前区域逐碱基精确计算平均深度、中位数、P10–P90、覆盖度（≥1/5/10/20/30/50/100×）、均一性（≥0.2× 平均深度的比例）、最小、最大、SD、reads 数。
- **深度分布**：各深度的碱基比例，或累积曲线（≥X）。
- **GC 含量**：加载参考基因组 FASTA 后可显示 GC 轨道和 GC-深度散点图（对应 PanDepth 的 `-c`），用于检查 GC 偏好或污染。
- **导出**：PNG（2 倍分辨率）、SVG（矢量，可在 AI/Inkscape 中编辑），默认同时下载当前区域所有碱基的深度 `.depth.txt`（格式见下文「逐碱基深度文本」，「导出 ▾」里可以关掉；浏览器第一次可能询问是否允许下载多个文件）；当前视图的完整分辨率数据可导出为 PanDepth `win.stat`（窗口大小和步长可在「导出 ▾」里设，留空为当前 bin、不重叠）、bedGraph（IGV 可直接加载）、带最小/最大深度的明细表、逐位点深度（含或不含 0）、多样本矩阵，可选 BGZF 压缩（可用 tabix 建索引）；统计表可导出为 CSV。

## 命令行出图（depthtrace plot）

不需要浏览器，在没有图形界面的 Linux 服务器上也能画出和界面完全一样的图，适合批量出图和写报告。输出 SVG（矢量，可在 Illustrator / Inkscape 里编辑，中文正常）或 PDF（矢量，图中文字为英文）。每张图旁边还会写一个同名的 `.depth.txt`，包含图中区域所有碱基的深度；用 `-w` 设了窗口大小时再写一个 `.win.txt` 窗口统计。

![旧版命令行出图示例](plot_example.png)

```bash
# 一个区域、两个样本，带 GC 和基因轨道
depthtrace plot -i normal.bam -i tumor.bam -R chr17:7,560,000-7,600,000 -g genes.gff3 -r ref.fa -c -o fig.svg
# 按基因批量出图（每个基因一张，自动留边、高亮该基因），生成 figs/index.html 总览
depthtrace plot -i a.bam -i b.bam -g genes.gff3 -G TP53,BRCA1,EGFR -o figs/
depthtrace plot -i a.bam -g genes.gff3 -G @gene_list.txt -style point -smooth 15 -o figs/
# BED 中每个区域一张图，PDF 格式
depthtrace plot -i a.bam -b targets.bed -format pdf -o figs/
# 整条染色体看拷贝数：点 + 平滑曲线（超过 1 Mb，逐碱基深度自动压缩为 chr8.depth.txt.gz）
depthtrace plot -i a.bam -R chr8 -style point -smooth 15 -o chr8.svg
# 10 kb 窗口、2 kb 步长的滑动窗口：图上每个点是一个 10 kb 窗口，另写 cnv.win.txt
depthtrace plot -i normal.bam -i tumor.bam -R chr8 -w 10000 -step 2000 -o cnv.svg
```

**逐碱基深度文本**：`fig.svg` 旁边的 `fig.depth.txt`，每个碱基一行（深度为 0 的也写），每个样本一列，列名与图例相同：

```
#Chr	Pos	normal	tumor
chr17	7560001	35	41
chr17	7560002	36	41
```

- 坐标从 1 开始，深度按图上相同的过滤条件计算；某个 BAM 里没有这条染色体时该列写 `NA`（不写 0，以免误当成没有覆盖）。
- 区域不超过 1 Mb 时写纯文本（Excel 也能打开）；更长时写 `.depth.txt.gz`（BGZF，可用 `zcat` 查看、`tabix -s1 -b2 -e2` 建索引）。用 `-text txt` / `gz` 指定格式，`-text no` 不写。
- 批量出图时 `index.html` 里每张图旁边有对应文本的链接。

**窗口统计**：用 `-w` 设窗口大小（可加 `-step` 步长）时，图上每个点就是一个窗口的平均深度，旁边写 `fig.win.txt`，每个窗口一行。窗口的排法与 `depth -w -step` 相同（见下文「窗口和步长」）。一个样本时列与 PanDepth `win.stat` 相同；多个样本时每个样本 4 列，列名前加样本名（`normal_CoveredSite`、`normal_TotalDepth`、`normal_Coverage(%)`、`normal_MeanDepth`…），没有这条染色体的样本写 `NA`，加 `-r -c` 时最后一列为 GC(%)。窗口超过 100 万个时写 `.win.txt.gz`。滑动窗口（步长小于窗口）在图上画在每个窗口中间、步长那么宽的一段，正好铺满整个区域。

| 选项 | 含义 | 默认 |
|---|---|---|
| `-i` | 输入 BAM，可重复，每个样本一条轨道 | |
| `-R` / `-b` / `-G` | 区域（可多个）/ BED 文件（每行一张图）/ 基因名或 `@文件`（需要 `-g`） | |
| `-o` | 单张图写 `x.svg` 或 `x.pdf`；多张图写入目录，并生成 `index.html` 总览 | 当前目录 / `depthtrace_plots` |
| `-text` | 逐碱基深度文本：`auto`（≤1 Mb 纯文本，更长 .gz）/ `txt` / `gz` / `no` | auto |
| `-style` | `auto` `area` `step` `line` `point` `pointline` `bar` `heat` | auto |
| `-w` | 窗口大小 (bp)：图上每个点统计的范围，并写 `.win.txt`；0 为自动（约每像素一个 bin，不写 `.win.txt`） | 0 |
| `-step` | 窗口步长 (bp)，小于 `-w` 时为重叠的滑动窗口（同 bedtools makewindows `-s`） | 等于 `-w` |
| `-smooth` | 叠加移动平均平滑曲线（点数） | 不叠加 |
| `-width` / `-height` | 图宽 / 每条轨道高度（像素） | 1200 / 自动 |
| `-layout` | `stack` 分轨，`overlay` 叠加 | stack |
| `-y` / `-ymax` / `-log` | Y 轴上限 `robust` / `max` / `shared`，固定上限，对数轴 | robust |
| `-colors` / `-names` | 各样本颜色、显示名（逗号分隔） | 默认配色 / @RG SM |
| `-g` / `-pad` | 基因注释（画基因轨道）/ `-G` 时两侧留边比例 | / 0.1 |
| `-r` + `-c` | 参考 FASTA，画 GC 含量轨道 | |
| `-theme` / `-lang` | `light` / `dark`，图中文字 `zh` / `en` | light / zh |
| `-q -x -incl -J -s` | 过滤，与 `depth` 相同 | |
| `-t`（`-threads`） | 线程数，同 `depth` | 全部 CPU 核 |
| `-u` `-P` `-minid` `-minlen` | 唯一比对、最优比对、一致度、比对长度，与 `depth` 相同 | |
| `-mapq255` / `-noid` | MAPQ = 255、无法判断一致度的 reads：`keep` / `drop`，与 `depth` 相同 | keep / keep |
| `-bq` / `-noqual` | 最小碱基质量；没有碱基质量的 reads `keep` / `drop`，与 `depth` 相同 | 0 / keep |
| `-cache` | 解压块缓存 (MB)：多张图的区域重叠或很近时，不再重复解压同一 BGZF 块（区域互不相干时不使用）；0 = 关闭 | 64 |
| `-zlevel` | `.gz` 输出的压缩级别 1–9，同 `depth` | 1 |
| `-profile` | 结束时输出性能剖析 | |

## 命令行统计（与 PanDepth 相同的选项字母和输出格式）

```bash
# 每条染色体统计（等同 pandepth -i in.bam -o out）
depthtrace depth -i in.bam -o out                # → out.chr.stat.gz
# 1 kb 窗口 + 染色体统计
depthtrace depth -i in.bam -o out -w 1000        # → out.win.stat.gz, out.chr.stat.gz
# 滑动窗口：10 kb 窗口、每 2 kb 一个（同 bedtools makewindows -w 10000 -s 2000）
depthtrace depth -i in.bam -o out -w 10000 -step 2000
# BED 区域统计（如外显子）
depthtrace depth -i in.bam -o out -b exome.bed   # → out.bed.stat.gz
# 按基因统计（等同 pandepth -g；默认 CDS，每个转录本一行）
depthtrace depth -i in.bam -o out -g genes.gff3            # → out.gene.stat.gz
depthtrace depth -i in.bam -o out -g genes.gtf -f exon -gene   # 外显子，按基因合并转录本
# 带 GC 含量的窗口统计
depthtrace depth -i in.bam -o out -w 1000 -r ref.fa -c
# 逐位点深度（含 0，相当于 samtools depth -a）；-S 只输出深度>0 的位点
depthtrace depth -i in.bam -o out -a -R chr1:1-5000000
# 只给 -R：每个区域一行统计（格式同 bed.stat）
depthtrace depth -i in.bam -o out -R chr1:1-5,000,000 -R chr2   # → out.region.stat.gz
# 直接输出到屏幕或管道
depthtrace depth -i in.bam -R chr2 -w 100000 --stdout | less
# 只用唯一比对的 reads（短读长；要更严格再加 -q 30）
depthtrace depth -i in.bam -o out -w 1000 -u
# 三代测序：每条 read 只用最优比对，MAPQ≥20，一致度≥90%，比对长度≥1 kb
depthtrace depth -i ont.bam -o out -w 10000 -P -q 20 -minid 90 -minlen 1000
# 只计碱基质量 ≥ 20 的碱基（同 samtools depth -q 20）
depthtrace depth -i in.bam -o out -w 1000 -bq 20
# 同时写复核清单：输入文件指纹、完整计数规则（含默认值）、各输出文件的内容摘要
depthtrace depth -i in.bam -o out -w 1000 -q 20 -manifest out.manifest.json
# 只建索引
depthtrace index -t 8 in.bam
```

| 选项 | 含义 | 默认 |
|---|---|---|
| `-i` / `-o` | 输入 BAM / 输出前缀 | |
| `-w` | 窗口大小（bp），同 bedtools makewindows `-w` | 不输出窗口 |
| `-step` | 窗口步长（bp），同 bedtools makewindows `-s`；小于 `-w` 时窗口重叠 | 等于 `-w` |
| `-b` | BED 区域文件 | |
| `-a` / `-S` | 逐位点（含 0）/ 逐位点（仅 >0） | |
| `-R` | 只算指定区域，可多次或逗号分隔 | 全基因组 |
| `-q` | 最小 MAPQ | 0 |
| `-x` | 排除含有任一这些 flag 位的 reads | 1796 |
| `-g` | 基因注释 GFF3 / GTF / BED12（可 .gz），输出 gene.stat | |
| `-f` | `-g` 统计的特征：`CDS` 或 `exon`（同 PanDepth） | CDS |
| `-gene` | `-g` 按基因合并所有转录本 | 每个转录本一行 |
| `-incl` | 只保留含有全部这些 flag 位的 reads（v1.2 起由 `-f` 改名，`-f` 留给 PanDepth 的特征类型） | 0 |
| `-u`（`-unique`） | 只用唯一比对的 reads | 否 |
| `-P`（`-primary`） | 每条 read 只用最优比对（主比对），排除次要和补充比对 | 否 |
| `-minid` | 最小比对一致度，`0.9` 或 `90`（%） | 0（不限） |
| `-minlen` | 最小比对长度（read 上参与比对的碱基数，bp） | 0（不限） |
| `-J` | 缺失 (D) 位点计入深度 | 否 |
| `-s` | 配对 reads 重叠部分只计一次 | 否 |
| `-mapq255` | 设了 MAPQ 门槛（`-q` > 0 或 `-u`）时，MAPQ = 255（“不可用”）的 reads：`keep` 保留 / `drop` 去除（见「计数规则」） | keep |
| `-noid` | 设了 `-minid` 时，无法计算一致度的 reads：`keep` / `drop` | keep |
| `-bq` | 最小碱基质量：M/=/X 中质量低于此值的碱基不计入（同 samtools depth `-q`）；缺失 D 没有碱基，不受影响 | 0 |
| `-noqual` | 设了 `-bq` 时，没有碱基质量（QUAL 为 `*`）的 reads：`keep`（全部碱基计入）/ `drop` | keep |
| `-manifest` | 写出 JSON 复核清单（输入指纹、完整规则、参数、输出摘要） | |
| `-t`（`-threads`） | 线程数，0 为全部 CPU 核；CPU 占用不超过这么多个核（见「线程数」） | 全部 CPU 核 |
| `-r` + `-c` | 参考 FASTA，在窗口输出中加 GC(%) 列 | |
| `-fmt` | 窗口格式：`pandepth` / `bedgraph` / `detail`（多最小、最大列） | pandepth |
| `--stdout` | 结果写到标准输出 | |
| `-plain` | 输出不压缩的文本 | 输出 BGZF `.gz` |
| `-zlevel` | `.gz` 的压缩级别 1–9：1 最快；5 使窗口统计等表格小约 1/8，但压缩慢约 4 倍。逐位点深度和 `compare` 的逐碱基轨道用专门的编码，不受级别影响 | 1 |
| `-cache` | 相邻任务共用的解压块缓存 (MB)，长读长、线程很多时可少解压一些边界块；整文件计算时收益很小 | 0（关闭） |
| `-profile` | 结束时输出性能剖析 | |

输出格式（Start 为 1-based，与 PanDepth 相同，MeanDepth = TotalDepth / Length）：

```
#Chr  Length    CoveredSite  TotalDepth  Coverage(%)  MeanDepth            ← chr.stat
#Chr  Start  End  Length  CoveredSite  TotalDepth  Coverage(%)  MeanDepth  ← win.stat
#Chr  Start  End  RegionID  Length  CoveredSite  TotalDepth  Coverage(%)  MeanDepth  ← bed.stat
#Chr  Start  End  GeneID  Length  CoveredSite  TotalDepth  Coverage(%)  MeanDepth    ← gene.stat
```

只给 `-R` 时写 `region.stat`，列与 bed.stat 相同，RegionID 为 `染色体_起点_终点`。

gene.stat 与 PanDepth 相同：每个转录本（CDS/外显子的上级）一行，Start/End 为这些特征的范围，Length 为特征总长度（不含内含子）。`-w`、`-b`、`-g` 可以同时使用，只读一遍数据。

### 窗口和步长

窗口从每条染色体的起点开始，每隔 `-step` 一个，长 `-w`：`[0, w)`、`[s, s+w)`、`[2s, 2s+w)`…，与 `bedtools makewindows -g 基因组 -w w -s s` 完全相同，染色体末尾的窗口按 bedtools 的做法截短。不加 `-step` 时步长等于窗口，结果与以前相同（PanDepth 格式）。

- 步长小于窗口：窗口重叠（滑动窗口），例如 `-w 10000 -step 2000` 每个碱基属于 5 个窗口。
- 步长大于窗口：窗口之间留空，只统计窗口内的碱基。
- 用 `-R` 只算一段区域时，输出与这段区域重叠的窗口，并截到区域内（所以区域起点不是步长的整数倍时，开头几个窗口比 `-w` 短）。
- 每个碱基最多属于 10 万个窗口（`-w` ÷ `-step` ≤ 100000）。bedGraph 的区间不能重叠，所以滑动窗口不能用 `-fmt bedgraph`。

## 规则对比（depthtrace compare）

同一个区域换一套过滤条件，深度会变多少？变化来自哪些条件、哪些 reads？会不会让某些碱基跌破覆盖阈值？`compare` 一次解压，同时按规则 A 和 B 计数，逐碱基精确比较（不抽样），结果可以回读到具体的 reads，也可以按清单复算。

```bash
# 规则可以用简写；默认规则 vs “MAPQ≥30 + 只用主比对”，阈值 10× 和 20×
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P -T 10,20 -o review/
# 规则也可以先写成 JSON 文件（所有字段及默认值都写出，便于存档和审阅）
depthtrace policy -q 20 -P -minid 90 -bq 10 -name strict -o strict.json
depthtrace compare -i ont.bam -R chr1:1-5,000,000 -w 10000 -A default -B strict.json -o review/
# 归档用：另记比较区域内全部记录内容的摘要和整个 BAM 的 SHA-256
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P -evidence -identity file -o review/
# 结论在多大程度上依赖不可判断的 reads（MAPQ=255、一致度未知、没有碱基质量）
depthtrace compare -i in.bam -b targets.bed -A "q=20,minid=0.95" -sensitivity -o sens/
# 之后只回读感兴趣的区间，列出两套规则计数不同的全部记录
depthtrace evidence -manifest review/manifest.json -R chr1:1,200,001-1,210,000 -o ev.tsv
# 按清单复算并核对；verify 只核对结果文件，不复算
depthtrace replay -manifest review/manifest.json
depthtrace verify -manifest review/manifest.json
# 这条规则在 samtools depth / mosdepth / PanDepth 里怎么写，哪些条件写不出来
depthtrace recipe -A q=30,P,s -i in.bam -R chr1:1-1000000
```

规则简写用逗号分隔：`q=30`（最小 MAPQ）、`x=3844`（排除 flag）、`incl=1`、`u`（唯一比对）、`P`（最优比对）、`J`（缺失计入）、`s`（配对重叠只计一次）、`minid=0.95`、`minlen=1000`、`bq=20`（最小碱基质量）、`mapq255=drop`、`noid=drop`、`noqual=drop`、`name=…`；`default` 为默认规则。没写的条件取默认值，而不是沿用另一套规则。

**差值怎么分解**：逐碱基 Δ(x) = D_A(x) − D_B(x)。记录在规则 P 下的**贡献** c_P 是它在 D_P 里加上的那些参考位置：不满足 P 时为空；满足时为计入的比对块（M/=/X 中碱基质量不低于门槛的碱基，规则计入缺失时加上 CIGAR D），再减去 P 按配对重叠计一次时被扣除的部分。贡献在比较区域内不同的记录只归入下面三类中的一类（按固定顺序判断，互不重叠），三类之和在每个碱基、每个区间都严格等于总差：

1. **A_only**：A 计数、B 排除的记录。原因记为 B 不满足的**全部**条件的组合，例如 `mapq`、`supplementary+mapq`，所以不会出现“同一条 read 既算在 MAPQ 下、又算在补充比对下”的重复计数。
2. **B_only**：反过来，原因为 A 不满足的条件组合。
3. **counting**：两套规则都计数，但计入的位置不同。每个差异位置只有一个原因：记录自身的计入块在这里不同时，是 `count_deletions`（CIGAR D 只在一方计入）或 `base_quality`（M/=/X 碱基只在一方达到质量门槛）；否则是扣除的配对重叠不同：只有一套规则按重叠计一次时为 `mate_overlap`，两套都按重叠计一次、但重叠在两端之间转移时为 `mate_transfer`（另一端只在一套规则下合格，或只在一套规则下计入这个位置）。一条记录可以同时有几个原因，键为组合，如 `count_deletions+mate_transfer`。

例如一对完全重叠的 reads，read 1 在文件中先出现：规则 A 下 read 1 计数、read 2 的重叠被扣除；规则 B 排除了 read 1（比如 MAPQ 不够），于是 read 2 的这段不再被扣除。报告为 read 1 `A_only`（+100）、read 2 `counting` `mate_transfer`（−100），净差为 0，两条记录的变化都看得到。

每一行都同时给出净值和正负两部分：`plus` 是只在 A 下计入的位置数 |c_A ∖ c_B|，`minus` 是只在 B 下计入的位置数 |c_B ∖ c_A|，净值 = plus − minus。区间差 `delta_sum = A_only_bases − B_only_bases + counting_bases`，单位是 read-bases（深度之和），`counting_bases` 又等于四个原因各自的净值之和。原因名称：`unmapped` `secondary` `supplementary` `duplicate` `qcfail` `flag_other`（`-x` 的其他位）`flag_missing`（不满足 `-incl`）`mapq` `mapq255` `multimap`（`-u`）`identity` `identity_unknown` `short`（`-minlen`）`base_quality_unknown`；计数原因 `count_deletions` `base_quality` `mate_overlap` `mate_transfer`。中位数、P10、P90 由 A、B 的逐碱基深度各自独立计算（最近秩），不能由各部分相加得到。

输出目录里的文件：

| 文件 | 内容 |
|---|---|
| `intervals.tsv` | 每个区间一行（`-w` 时为区域内的每个窗口）：A/B 深度和与均值、Δ 之和与均值、`A_only_bases`、`B_only_bases`、`counting_bases` 及 `counting_deletion_bases`、`counting_quality_bases`、`counting_overlap_bases`、`counting_transfer_bases`、A/B 覆盖度（≥1×）、中位数、P10、P90、最大值，以及每个阈值 T 的 `lost_T`（A≥T 而 B<T 的碱基数）和 `gained_T`（B≥T 而 A<T） |
| `reasons.tsv` | 每个区间的键：类别（A_only / B_only / counting）、原因组合、记录数、碱基数、plus、minus；`A_only_any`、`B_only_any` 行按单个条件汇总（一条记录可出现在几行，不能相加），`counting_any` 行按单个计数原因汇总（碱基数可以相加） |
| `depth_*.bedGraph` | 逐碱基轨道 A、B、delta、A_only、B_only（计数方式可能不同时还有 counting），只覆盖比较区域，可直接用 IGV 打开。区域合计超过 10 Mb 时默认只写差值相关的轨道并压缩（`-tracks`、`-gz`） |
| `evidence.tsv` | 加 `-evidence` 时写出，或之后用 `depthtrace evidence` 只回读候选区间：贡献在比较区域内不同的每一条记录，含样本、读组、read 名、read 端、`record_id`（BGZF 虚拟偏移，同一文件内唯一）、`record_key`（11 个 SAM 必需字段的 SHA-256 前 16 位，文件重新压缩后不变）、位置、flag、MAPQ、CIGAR、比对长度、一致度及来源、`HP`/`PS`/`SA` 标签、A/B 的判定、类别、原因、不可判断的属性、A、B 计入的碱基数、差、plus、minus、`mate_record`（扣除重叠的另一端），以及 A、B 各计了哪些区段（裁到比较区域内） |
| `manifest.json` | 复算清单（格式 `deptrace-manifest/2`）：程序版本和计数规则版本、命令行、输入身份（路径、大小、修改时间、BAM 头的 SHA-256、样本、读组、排序方式、索引及其 SHA-256；`-identity records/file` 时另有记录内容摘要和整个文件的 SHA-256）、参考序列列表（名称、长度、M5）的摘要、两套完整规则、区域、参数、各项定义、不可判断的记录数、每个输出文件的行数和内容摘要（未压缩文本的 SHA-256；证据另有去掉 `record_id`、`mate_record` 的稳定摘要）、汇总数字，以及不参与核对的呈现信息（压缩方式、线程数、查看器视图） |

**复算报告**（`depthtrace replay`）分三项：

- **输入身份**：清单记录了文件 SHA-256 或记录内容摘要时核对内容（BAM 重新压缩后报告“记录内容相同，文件字节不同”）；只有轻量指纹时核对大小、修改时间、头部、索引，修改时间变了而无法确认内容时报告“未能核验”。
- **数值结果**：逐个比较输出文件的内容摘要；证据的 `record_id` 随文件偏移改变而其余各列相同时，报告为一致并注明。
- **呈现配置**：压缩方式、压缩级别、线程数、查看器的视图和 bin，只报告，不影响结论。

退出码 0 表示输入身份已核验且全部数值结果相同，1 表示数值结果不同，3 表示数值相同但输入身份未能核验（或旧版界面清单只记录了总差）。图形界面的规则对比与命令行用的是同一套代码，界面导出的清单与命令行清单按同一标准核对。

**敏感性**（`-sensitivity`）：规则 B 自动取规则 A，但把不可判断的 reads（设了 MAPQ 门槛时的 MAPQ = 255、设了一致度时一致度无法计算、设了碱基质量门槛时没有碱基质量）全部去除。去除 reads 不会让任何位置的深度增加（配对重叠只会转移），程序会核对 B ≤ A 处处成立；`lost_T` 就是覆盖结论依赖这些 reads 的碱基数。

**跨工具对照**（`depthtrace recipe`）：把规则对应到 samtools depth 1.25、mosdepth 0.3.11、PanDepth 2.26 的选项（依据各自的文档），逐项标出一致（✓）、近似（≈，例如 samtools `-s` 与本程序配对规则的细节、`-l` 对 SEQ 为 `*` 的处理）和没有对应选项（✗，例如 mosdepth 没有碱基质量、必需 flag 只能“任一位”），并写出可直接运行的命令。同一规则下是否逐位点一致，用 `bench/crosscheck.py` 在你的数据和工具版本上核对：它运行这些命令，报告比较的位点数、完全一致的比例、最大绝对差和最先不同的位点（再用 `compare` 的证据逐条解释），并记录各工具的版本和完整命令。

| `compare` 选项 | 含义 | 默认 |
|---|---|---|
| `-i` | 输入 BAM（坐标排序、有索引） | |
| `-R` / `-b` | 比较的区域（可多个）/ BED 文件（保留名称和顺序） | |
| `-A` / `-B` | 两套规则：JSON 文件或简写 | `default` / 必填 |
| `-sensitivity` | 规则 B = A 去除不可判断的 reads（不能与 `-B` 同用） | |
| `-w` | 把每个区域再按此窗口 (bp) 切成区间 | 0（每个区域一行） |
| `-T` | 覆盖阈值，可逗号分隔多个 | 10 |
| `-tracks` | `all` / `delta` / `none` / `auto`（区域合计 ≤ 10 Mb 时 all） | auto |
| `-gz` | bedGraph 和证据是否 BGZF 压缩：`auto`（区域合计 > 10 Mb 时压缩）/ `yes` / `no` | auto |
| `-evidence` | 同时写出全部证据 `evidence.tsv` | |
| `-identity` | 输入身份：`light` / `records`（加记录内容摘要）/ `file`（再加整个文件的 SHA-256） | light |
| `-o` | 输出目录 | |
| `-t` `-cache` `-zlevel` `-profile` | 同 `depth` | |

## 计数规则（deptrace-counting/3）

“深度怎么算”写成有版本号的计数规则。`compare` 和 `depth -manifest` 的清单里记录规则版本（`counting_contract`）和完整的过滤条件（含默认值，格式 `deptrace-policy/1`）；计数规则有改动时升级版本号，旧的清单仍能看出当时按哪套规则计数。图形界面、`depth`、`plot`、`compare` 用的是同一套规则。2.1 版为 `deptrace-counting/3`：在 2.0 的基础上加入碱基质量、定义配对重叠的承担方和转移、统一阈值等号与不可判断的计数口径。

**哪些碱基计数**

- 默认与 `samtools depth`（1.13+）和 PanDepth 一致：排除 flag 1796（未比对、次要比对、QC 失败、重复），MAPQ ≥ 0；只统计 CIGAR 的 M / = / X，D 默认不计（`-J` 计入），N（RNA-seq 剪接）、I、S、H、P 不计。
- **碱基质量**（`-bq`）：M/=/X 中质量低于门槛的碱基不计入，同 samtools depth `-q`；D 没有对应的碱基，不受影响（`-J` 时仍计入）。
- 支持 CIGAR 操作数超过 65535 的超长 reads（ONT/PacBio，CIGAR 存放在 CG:B:I 标签中）。
- BAI 和 CSI 索引都支持；长度超过 512 Mb 的染色体需要 CSI（`depthtrace index` 会自动选择）。

**门槛都含等号**：MAPQ ≥ q、一致度 ≥ minid、碱基质量 ≥ bq、比对长度 ≥ minlen；排除 flag 为“任一位”，必需 flag（`-incl`）为“全部位”。一致度由 `NM` 或 `=`/`X` 计算时是精确的比值，直接比较；由 minimap2 的 `de` 标签（32 位浮点，0.05 存为 0.0500000007）得到时允许 1e-6 的舍入容差，所以 `de:f:0.05` 通过 `-minid 0.95`、`de:f:0.0501` 不通过。

**每条记录只有三种结果**：计数、排除（记下不满足的全部条件）、无法判断。无法判断只有下面三种情况，怎么处理由规则明确指定；在其余条件都满足时，无论保留还是去除，都会统计条数、在结束时提示，并写进清单：

- **MAPQ = 255**：SAM 规范中表示“比对质量不可用”。只在设了 MAPQ 门槛（`-q` > 0 或 `-u`）时才有影响。默认 `-mapq255 keep` 保留（STAR 等软件用 255 表示唯一比对），`-mapq255 drop` 去除。
- **一致度无法计算**：设了 `-minid`，但 read 既没有 `NM`，也没有 `=`/`X` 形式的 CIGAR 和 `de` 标签。默认 `-noid keep` 保留，`-noid drop` 去除。
- **没有碱基质量**：设了 `-bq`，但 QUAL 为 `*`。默认 `-noqual keep` 保留（全部碱基计入），`-noqual drop` 去除。

**配对重叠（`-s`）**：配对的两端按 read 名配对（文件有多个 @RG 时加上读组），并要求两端分别是 read 1 和 read 2、在同一条参考序列上、位置互相指向（各自记录的 mate 位置等于对方的位置），且先出现的一端没有标记 mate 未比对；只用主比对，次要和补充比对不参与配对。重叠部分只计一次，**由文件中先出现的一端保留**（起点较小；起点相同时为文件中靠前的记录），从后出现的一端扣除；只有先出现的一端满足规则、并在该位置计入碱基（考虑碱基质量和 `-J`）时才扣除，否则后出现的一端照常计入（这就是 `compare` 里的 `mate_transfer`）。两端分属不同的并行任务时结果相同（有专门的测试）。

**缺少参考序列（`NA` 与 0）**：多个样本一起输出时，某个 BAM 的头里没有这条参考序列就写 `NA`（无法比较），有这条序列但没有 reads 覆盖就写 0。

**超高深度**：深度超过 65,535× 的位点（扩增子、线粒体、重复序列）的中位数、P10–P90 和标准差也精确计算。

**坐标**：BED、bedGraph 和 `compare` 输出的 TSV 为 0-based 左闭右开；区域参数（`-R`）和 PanDepth 格式输出的 Start 为 1-based。DepthTrace 计算深度不读取参考碱基（参考 FASTA 只用于 GC 含量）；清单记录 BAM 头里 @SQ 的名称、长度和 M5。

### 比对质量过滤

默认不做这些过滤（与 PanDepth 相同）。四项可以任意组合，也可以和 `-q`、`-x` 一起用；图形界面、`depth`、`plot` 的含义完全一样。

![旧版比对质量过滤界面](filters.png)

- **唯一比对**（`-u`）：只用在基因组上只有这一个最佳位置的 reads。去掉 MAPQ = 0 的 reads 和次要比对 (0x100)，再去掉比对软件标为多重比对的 reads：

  | 比对软件 | 多重比对的标记 |
  |---|---|
  | BWA-MEM | MAPQ = 0；`XS` ≥ `AS`（次优得分不低于最优） |
  | Bowtie2 | `XS` ≥ `AS`（Bowtie2 的 MAPQ 0 和 1 都可能是多重比对，所以看得分） |
  | STAR、HISAT2、TopHat | `NH` > 1 |
  | bwa aln (BWA-backtrack) | `X0` > 1 或 `XT:A:R` |
  | minimap2、pbmm2 等三代比对软件 | MAPQ = 0 |

  HISAT2 和 TopHat 的 `XS:A:+/-` 表示链方向，不是得分，不参与判断；`XA`（BWA 列出的较差的其他位置）也不参与判断。只要求「最佳位置唯一」；想更严格（例如 ChIP-seq 常用 MAPQ ≥ 30）同时设 `-q`。
- **最优比对**（`-P`）：每条 read 只用它的主比对，排除次要比对 (0x100) 和补充比对 (0x800)，三代测序（PacBio / ONT）常用。代价是嵌合 reads、跨结构变异的 reads 只计主比对那一段，断点附近的深度会比默认略低。
- **一致度**（`-minid`）：匹配碱基 ÷（匹配 + 错配 + 插入/缺失的次数），连续的插入或缺失只算一次，等于 1 − minimap2 的 `de` 标签，不会因为一个大的缺失就把整条长 read 过滤掉。错配数取自 `NM` 标签（减去插入和缺失的碱基数）；没有 `NM` 时用 `=`/`X` 形式的 CIGAR 或 `de` 标签。三者都没有的 reads（例如 STAR 默认输出）无法判断，会保留并给出提示。
- **比对长度**（`-minlen`）：read 上参与比对的碱基数（CIGAR 的 M、I、=、X 之和，不含剪切），可用来去掉长 reads 的短片段比对。

## 限制

- 只支持 BAM。CRAM 请先 `samtools view -b -o x.bam x.cram`，SAM 请先排序并转换为 BAM。
- BAM 需要按坐标排序（`samtools sort`）。没有索引时程序可以自己建立。
- 逐位点导出整个基因组会生成数十 GB 的文本，建议只导出感兴趣的区域，或用窗口统计。
- macOS 应用没有苹果开发者证书签名和公证，第一次打开需要手动允许（见上文）。macOS 和 Windows 版本在开发环境中只做了编译和格式检查，没有在真机上运行过。
- `plot` 的 PDF 使用 PDF 标准字体，只能显示英文，非拉丁字符的样本名会显示为 `?`，这种情况请用 SVG。
- `compare` 比较的是同一个 BAM 在两套计数规则下的深度；不同 BAM 之间、不同参考基因组版本之间的复核、多套规则的稳健区间（D_min / D_max），以及持久化轨道还没有实现。HP/PS 标签只原样列在证据里，不做单倍型层面的结论。
- **所有验证数据都是模拟的**。评审建议的真实数据矩阵（HG002 Illumina + 一种长读长、GIAB 可信区）和与 samtools / mosdepth / PanDepth 的逐位点对照没有在开发机上运行（开发环境不能下载这些数据和工具）；`depthtrace recipe` 和 `bench/crosscheck.py` 提供了命令和核对脚本，结论以你在真实数据上的运行为准。
- 运行时的提示信息只有中文；帮助有英文（`depthtrace help en`、`DEPTHTRACE_LANG=en`）。
- 性能数字都在一台 2 核 x86-64 云主机上用模拟数据测得；8–32 线程的加速需要在多核服务器上用 `bench/fair_matrix.py` 测。**Apple 芯片和 ARM 服务器上的速度没有测过**：那里用的是通用代码，在 x86-64 上关掉汇编时它比 2.1.0 快 1.3–2.2 倍，可作参考。
- 怀疑汇编代码有问题时，设环境变量 `DEPTHTRACE_NOASM=1` 改用通用代码，结果应当完全相同。

## 2.2.0 正确性验证记录

**2.2.0 对 2.1.0**：869 条命令（`depth`、`plot`、`compare` 的各种过滤、规则、窗口、格式、线程数，7 个小文件和 2 个大文件）的输出在解压后与 2.1.0 逐字节相同，汇编和通用代码各跑一遍；自建的 `.bai` / `.csi` 相同；图形界面的查询结果相同；2.1.0 写的清单可直接用 2.2 复算。以下全部测试也重新跑过。

`testdata/` 里有独立的测试工具：`simbam.py` 按 SAM/BAM 规范用 Python 另写了一套 BAM/BAI/CSI 写入器和模拟器（与 Go 代码不共享任何实现），模拟了重复、次要和补充比对、QC 失败、mate 未比对、剪接 reads、60 kb 长 reads、带 CG 标签的 6.8 万个 CIGAR 操作 reads、600× 堆积、700 Mb 染色体（跨越 2^29）、不同 BGZF 块大小和压缩级别（含 level 0）、分档的碱基质量和没有 QUAL 的 reads。用 NumPy 编写的对照程序直接从模拟比对计算深度。**所有测试数据都是模拟的。**

- `run_tests.py`：命令行输出（逐位点、各种 bin 的窗口、滑动窗口、chr.stat、bed.stat）在 13 种过滤组合、BAI/CSI/无索引/自建索引下与对照逐碱基比较，**4067 项全部一致**；`-t 1/2/5/8/0` 的输出完全相同。
- `test_api.py`：图形界面数据、随图片导出的逐碱基深度、窗口导出和修改线程数，**2062 项全部一致**。
- `test_annot.py`：GFF3、GTF、BED12 的基因统计，**37 项全部一致**；`test_plot.py`：SVG/PDF、图注数字、逐碱基文本和窗口统计，**26 项全部一致**。
- `test_compare.py`：15 对规则（嵌套、A/B 互换、互不嵌套、只差计数方式、碱基质量、配对重叠转移、D 与碱基质量和重叠同时不同、QUAL 缺失的去除、完全相同）× 多种区域（单个、多个、重叠的 BED、窗口、7 bp 窗口、被同一条 107 kb 长 read 跨过的两个区域），与对照逐碱基比较全部轨道（并检查轨道不超出比较区域），逐区间比较统计量、阈值翻转和四种计数原因的净值，逐行比较原因表（记录数、碱基数、plus、minus，含 `*_any`），逐条比较证据的类别、原因、A/B 碱基、plus、minus、计入片段和 `mate_record`，并用 Python 从 BAM 字节独立重算 `record_key`；另检查 A/B 互换、线程数无关、`replay` 和 `evidence -R`：**1576 项全部一致**。对照程序用逐位点的布尔数组独立实现贡献与原因归属，与 Go 的区段运算不共享代码。
- `test_semantics.py`：期望值都是手写的固定例子（不来自 DepthTrace 或对照程序）：最小归因例子、65,535× 上下的深度、MAPQ 255、一致度无法计算、多个读组里的配对、CIGAR D/N、区域边界、相互抵消的两套规则、`NA` 与 0；2.1 新增评审的完全重叠配对转移、D 落在重叠内（A=s,J 对 B=s 时 +10 与 −10 相抵；对 B=default 时 +10 与 −90）、碱基质量（含等号、D 不受影响、QUAL `*` 保留与去除、碱基质量引起的重叠转移）、同一条 read 有多种不可判断属性时的计数、阈值等号、`de` 舍入、必需 flag 全部位、跨 64 kb 任务边界的配对（1 和 4 线程）、异常配对信息（同为 read 1、mate 未比对、mate 在另一条染色体、次要比对）、敏感性：**84 项全部一致**。
- `test_replay.py`：三项复算结论、`-identity file/records`、记录摘要与线程数和任务划分无关且条数正确、BAM 重新压缩后记录摘要和证据稳定摘要不变而文件摘要改变、只改一条记录时身份和数值都报告改变、Δ 为 [+1, −1] 与 [0, 0] 的两个输入能区分、旧版界面清单只做弱核对并返回 3、界面导出的清单与结果包（改动一个碱基、互换两处差异、改动一个原因标签都被 `verify` 发现）：**23 项全部一致**。
- `test_gui_compare.py`（需要 Playwright 和 Chrome）：界面规则对比、单击取证据（所选范围的 A/B 深度、差值分解、正负贡献与 IGV 位置、新增的证据列）、导出证据、复算清单与结果包，`replay` 和 `verify` 全部通过：**17 项全部一致**。
- Go 单元测试：标签与一致度、区段运算、碱基质量切分、原因拆分、`record_key`、稳定摘要；2.2 新增：解压器对标准库（各种块大小、级别、存储块和固定码表，随机损坏的数据，以及把输入输出紧贴在不可访问的内存页旁检查越界）、CRC-32、向量循环对普通循环、数字格式化对标准库、两种输出编码器（解压后与原文相同）、最长 48 MB 的记录、比对摘要对直接读 BAM、按位集合对区段列表（随机 BAM 和随机规则，逐碱基、逐区间、逐原因比较）。汇编和通用代码都测。
- **变异测试**：故意改错 2.1 新增逻辑中的 9 处（碱基质量门槛的等号、`mate_overlap`/`mate_transfer` 的区分、自身计入块与重叠的归属、`de` 容差、稳定摘要的列、记录摘要只取任务所属的记录、重叠只在先出现的一端合格时扣除、多种不可判断属性的计数、证据限于比较区域内的差异），每一处都会被上述测试发现。2.0 版的 11 处对比代码变异测试仍然适用。2.2 新增的快速路径另做了 13 处（按位集合的掩码、差异的正负号、门槛等号、重叠扣除、任务边界上的记录归属、两种编码器的匹配长度和距离、超长记录的偏移、舍入等），都会被单元测试发现。

```bash
python3 testdata/simbam.py /tmp/sim                      # 生成测试数据
python3 testdata/run_tests.py ./depthtrace /tmp/sim        # 命令行对照测试
python3 testdata/test_api.py ./depthtrace /tmp/sim         # 图形界面 API 对照测试
python3 testdata/test_annot.py ./depthtrace /tmp/sim       # 基因统计对照测试
python3 testdata/test_plot.py ./depthtrace /tmp/sim        # 命令行出图测试（需要 qpdf）
python3 testdata/test_compare.py ./depthtrace /tmp/sim     # 规则对比、证据、复算（--quick 为精简版）
python3 testdata/test_semantics.py ./depthtrace            # 计数规则的手写例子
python3 testdata/test_replay.py ./depthtrace /tmp/sim      # 复算、输入身份、结果包
python3 testdata/test_gui_compare.py ./depthtrace /tmp/sim # 界面规则对比（需要 Playwright）
DEPTHTRACE="$PWD/depthtrace" sh examples/run_example.sh   # 复算随附的清单（需要 Python 3 和 NumPy）
```

性能测试：`bench/fair_matrix.py`（评审第 6 节的公平对照，并与旧版本逐项比较，见上文「性能」）；`bench/workloads.py` 交替运行两个版本；`bench/crosscheck.py` 与 samtools / mosdepth / PanDepth 逐位点核对。测试数据用 `testdata/bigbench_gen.py`、`testdata/realbench_gen.py`（短读长）和 `testdata/longread_gen.py`（长读长）生成；`testdata/scenario_gen.py` 生成原因已知的规则对比示例（片段重复、缺失断点、配对重叠）。

## 从源码编译与打包

主程序只需要 Go 1.24 或更高版本，不依赖第三方 Go 模块。以下命令从源码根目录运行。生成图标需要 Python 3 和 Pillow，构建 macOS 应用需要 Python 3。

```sh
go build -o depthtrace .                                     # 当前平台
sh build.sh                                                  # 交叉编译到 dist/
python3 packaging/make_icons.py packaging/icons               # 生成图标
python3 packaging/build_macos_app.py dist 2.2.1 packaging/icons  # 打包 DepthTrace.app
sh packaging/build_linux_pkg.sh 2.2.1                         # 打包 Linux 程序
```

源码结构：

- 读取：`inflate.go`（四路交错的 DEFLATE 解压）、`inflate_amd64.s`（由 `tools/gen_inflate_amd64.py` 生成）、`inflate_generic.go`（通用代码）、`crc_*.go/.s`（CRC-32）、`bgzf.go`（BGZF 读写）、`bam.go`（BAM 解析）、`index.go`（BAI/CSI 读取、查询、建立）、`cache.go`（分片 LRU 解压块缓存）、`tiles.go`（图形界面的比对摘要）。
- 计数：`depth.go`（并行深度引擎与统计）、`simd*.go/.s`（逐碱基循环）、`posbits.go`（位置的按位集合）、`qual.go`（唯一比对、最优比对、一致度、比对长度、碱基质量）、`policy.go`（带版本号的计数规则，JSON 与简写）。
- 规则对比：`compare.go`（一次解压按两套规则计数、差值归因、正负贡献、证据）、`cmpsets.go`（按位集合的快速路径）、`tracks.go`（逐碱基轨道）、`compare_cli.go`（`compare` / `evidence` / `replay` / `verify` / `policy` 命令）、`manifest.go`（复算清单、输入身份、输出内容摘要与稳定摘要）、`identity.go`（记录内容键）、`recipe.go`（其他工具的对应命令）。
- 输出：`output.go`（PanDepth 格式）、`sites.go`（逐位点文本与编码）、`deflate.go`（级别 1 的压缩编码器）、`decimal.go`（数字格式化）、`plot.go`（命令行出图，SVG / PDF）。
- 其他：`fasta.go`（参考序列与 GC）、`annot.go`（GFF3/GTF/BED 注释、基因搜索与统计）、`server.go`、`server_compare.go`（图形界面后端）、`web/index.html`（界面，单文件，无外部依赖）、`help_en.go`（英文帮助）、`profile.go` 和 `rss_*.go`（性能剖析、内存）。

## 许可证

MIT，见 [LICENSE](LICENSE)。

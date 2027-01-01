# DepthTrace：可审计的 BAM / CRAM 测序深度计算、对比与可视化

DepthTrace 从 BAM 或 CRAM 计算逐碱基深度，并回答随之而来的问题：换一套计数规则，哪些碱基的结论会变，是哪些 reads 造成的，
结论是否依赖某个参数，哪些靶区在很多样本里都覆盖不足。每个结果都附一份清单，别人可以按清单复算并核对。

- **一个文件，没有依赖**：Go 编写，解压即用，Linux、macOS、Windows；读 CRAM 也不需要别的库。图形界面在本机浏览器里打开，文件不离开你的电脑。
- **命令行与界面是同一套计算**：`depth` 的选项和输出格式与 PanDepth 相同。
- **命令名 `depthtrace`**。2.2 及以前叫 `deptrace`（更早叫 `bamdepth`），旧清单和旧规则文件可直接使用，见[从旧版升级](#从旧版升级)。

[English](README.md) · **简体中文** · [示例](examples/README.md) · [更新记录](CHANGELOG.md) · [历史开发计划](docs/roadmap.zh-CN.md) · [MIT 许可证](LICENSE)

> [!IMPORTANT]
> **2.6.0 区域查询提醒**　BAI 或 CSI 损坏或错配时，跨入区域的短读也可能被漏计。分析前请运行 `depthtrace index -check in.bam`。[查看处理方法](#索引与数据文件的核对)

![界面：两套规则的深度、差值和阈值区间](docs/viewer.png)

| 我想…… | 用 |
|---|---|
| 统计深度、覆盖度（全基因组、窗口、BED、基因、逐碱基） | `depthtrace depth` |
| 在浏览器里看深度、放大、换过滤条件 | `depthtrace`（图形界面） |
| 命令行出图（SVG / PDF） | `depthtrace plot` |
| 比较两套计数规则，看差在哪里、为什么、是哪些 reads | `depthtrace compare`，之后 `intervals`、`figure`、`evidence` |
| 知道低覆盖的结论是否依赖某个参数 | `depthtrace scan` |
| 在一批样本里找重复低覆盖的靶区和异常样本 | `depthtrace cohort` |
| 比较同一批 reads 的两份比对结果 | `depthtrace bamdiff` |
| 复算、核对别人的结果 | `depthtrace replay`、`verify` |
| 核对索引文件是否与数据文件相符 | `depthtrace index -check` |
| 确认程序在我的电脑上算得对 | `depthtrace selftest` |

每个命令都有 `-h`；英文帮助设 `DEPTHTRACE_LANG=en`。

## 安装

从本仓库获取代码后，可按[源码编译说明](#从源码编译)构建程序。已有安装包时，按下方平台说明安装。装好后运行一次 `depthtrace selftest`：程序在本机生成一份模拟 BAM，把全部功能跑一遍并与应有的结果逐项对照。

- **Linux**（x86-64、ARM64；不需要 root）：`tar xzf depthtrace-v2.6.0-linux.tar.gz && sh depthtrace-v2.6.0-linux/install.sh`。
  装到 `~/.local/bin/depthtrace`，并在应用菜单加图标。不安装也能直接运行包里的可执行文件。
- **macOS**（11 及以上，Intel 与 Apple 芯片通用）：解压后打开「终端」，输入 `sh ` 再把 `install.sh` 拖进窗口，回车。
  程序没有苹果开发者证书签名和公证，浏览器下载的文件带“隔离”标记，直接运行会被系统拦截或终止（`killed`）；脚本只对这个应用去掉该标记。
  不用脚本的做法见包里的「安装说明.txt」。
- **Windows**（10 及以上，x86-64）：双击 `depthtrace-v2.6.0-windows-amd64.exe` 打开界面；命令行里直接当命令用。没有代码签名，
  SmartScreen 提示时点「更多信息 → 仍要运行」。

远程服务器上用界面：服务器运行 `depthtrace gui a.bam`，本地 `ssh -L 8765:127.0.0.1:8765 用户名@服务器`，再打开终端里显示的带令牌的链接。

## 计算深度

```bash
depthtrace depth -i in.bam -o out                        # 每条染色体
depthtrace depth -i in.bam -w 1000 -o out                # 1 kb 窗口
depthtrace depth -i in.bam -w 10000 -step 2000 -o out    # 滑动窗口：10 kb 窗口，每 2 kb 一个
depthtrace depth -i in.bam -b targets.bed -o out         # BED 区域
depthtrace depth -i in.bam -g genes.gff3 -o out          # 基因（默认 CDS）
depthtrace depth -i in.bam -a -o out                     # 每个碱基（含 0；-S 只写深度 > 0 的）
depthtrace depth -i in.bam -R chr17:7.56M-7.6M -a -stdout | head   # 区域，输出到屏幕
depthtrace depth -i in.bam -w 1000 -r ref.fa -c -o out   # 加 GC 含量
```

输出为 PanDepth 格式的 `out.chr.stat.gz`、`out.win.stat.gz`、`out.bed.stat.gz`、`out.gene.stat.gz`、`out.site.gz`，都可以用 `zcat`、`tabix` 读。

没有索引时会先建一个，也可以单独建：`depthtrace index in.bam`（写 `.bai`，染色体超过 512 Mb 时写 `.csi`，CRAM 写 `.crai`）。

### 索引与数据文件的核对

索引缺了几行、属于另一个文件，或者有一个数字写错时，看上去仍然正常，但查询会落到别处，那里的 reads 就从结果里消失。所以索引只用来找位置，对不对由数据文件说了算：

1. **打开文件时**：索引列出的各部分能否接成整个文件；编号、坐标和偏移是否彼此一致；CRAM 还核对切片头。
2. **计算时**：文件是排好序的，读到的记录本身就能说明有没有漏。每段都从区间之前的一条读到区间之后的一条，中间不断开；下一段从上一段停下的那条记录接着读；
   伸进下一段的 read 必须也在下一段的索引范围内。这样，**从开头算起的整条序列和整个文件不会漏掉 read**，也不必多读一遍。
   只算某个区域时，区域内开始的 reads 同样全部核对，区域前面紧邻的那一批记录也核对。
3. **要求时**：`-check-index full` 先用文件中的每一条记录核对索引，再计算（多读一遍文件）。`depthtrace index -check in.bam` 只核对，不符时退出码为 1。

发现不符时，说明在哪里，按数据文件重新建立索引并从头计算，结果与使用正确索引时相同；图形界面里也会自动这样做，并显示提示。新索引只放在内存里：原来的索引文件不改动，旁边也不写新的。
运行 `depthtrace index in.bam` 才更新，这时旁边另一种格式的索引（`.csi` 或 `.bai`）如果也不符，会一并更新。清单的 `index_use` 记录实际用了哪个索引、核对到什么程度、是否重建、哪些索引文件没有采用及原因。

**2.6.0 已知限制**　BAI 或 CSI 损坏或错配时，区域查询可能漏计从区间左侧伸入的比对。普通短读、长读和剪接比对都可能受影响。模拟测试中，50 个位置的深度从 20× 误算为 19×。

先运行 `depthtrace index -check in.bam` 只读核查。发现异常后确认输入文件，在工作副本上重建索引，再次检查并重算受影响的区间。若保留可疑索引，每个读取比对数据的命令均需显式指定 `-check-index full`。`compare` 的全检设置不会自动传递给 `figure`、`intervals`、`evidence` 或 `replay`。内存中重建索引不会修正磁盘上的旧索引。

只缺未比对 reads 的索引照常使用，因为结果不受影响。

常用过滤（全部见 `depth -h`，定义见[计数规则](#计数规则)）：

| 选项 | 含义 |
|---|---|
| `-q 20` | MAPQ ≥ 20 |
| `-bq 20` | 只计碱基质量 ≥ 20 的碱基 |
| `-x 1796` | 排除含任一 flag 的 reads（默认：未比对、次要、QC 失败、重复） |
| `-u` | 只用唯一比对的 reads：去掉 MAPQ 0、次要比对和标为多重比对的（NH>1、XS≥AS……） |
| `-P` | 每条 read 只用主比对（PacBio / ONT 常用） |
| `-minid 90 -minlen 1000` | 一致度 ≥ 90%，比对长度 ≥ 1 kb |
| `-s` | 配对 reads 的重叠处只计一次（`-s=first`：与 `samtools depth -s` 相同的定义） |
| `-J` | CIGAR 缺失 D 也计入 |
| `-t 8` | 最多用 8 个线程；结果与线程数无关。不写时用全部可用的核，见[在 Linux 服务器上](#在-linux-服务器上) |
| `-check-index full` | 先用每一条记录核对索引，见[上面](#索引与数据文件的核对) |

### CRAM

所有命令的 `-i` 都可以直接给 CRAM（2.1、3.0、3.1，包括 3.1 的全部压缩方法），图形界面里也直接打开。同一批记录存成 BAM 或 CRAM，各命令的结果相同。

**大多数规则不需要参考序列。** 深度只取决于位置、CIGAR、flag、MAPQ、碱基质量和标签，这些都能直接读出，不必恢复序列，所以也更快。
需要参考的只有用到序列的步骤：`-minid`（CRAM 通常不存 NM，要由参考算出）、证据（`-evidence`、`evidence`）和记录摘要（`-identity records`）。
这时用 `-r` 给出比对时使用的参考，界面里点「参考基因组」：

```bash
depthtrace depth   -i in.cram -w 1000 -q 20 -o out                      # 不需要参考
depthtrace depth   -i in.cram -minid 98 -r GRCh38.fa -o out           # 一致度要用到参考
depthtrace compare -i in.cram -b targets.bed -A default -B q=30,P,s -T 20 -evidence -r GRCh38.fa -o cmp
```

- 参考会被核对：每个切片用到的片段与 CRAM 里记录的 MD5 比较，切片没有 MD5 时核对整条序列与头部的 M5。名称、长度或 MD5 不符时说明是哪条序列并停止。
- 没有给 `-r` 时，依次找头部 `UR` 指向的本地文件和 samtools 的本地缓存（`REF_CACHE`、`REF_PATH` 里的目录）。程序从不联网下载。
- 参考可以是普通 FASTA，或用 `bgzip` 压缩的 `.fa.gz`。
- BAM 里没有 NM 标签的 reads，存成 CRAM 再读出时会带上由参考算出的 NM（samtools 也是这样），`-minid` 对它们就从“无法判断”变成可以判断。

## 比较两套规则

```bash
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P,s -T 20 -g genes.gff3 -evidence -fig svg -o cmp
```

规则写成 `q=30,P,s,bq=20` 这样的简写或 JSON 文件（`depthtrace policy` 生成）。`-T` 可以给几个阈值。输出目录：

| 文件 | 内容 |
|---|---|
| `intervals.tsv` | 每个区间：A、B 的深度和、差值、只被 A 或 B 计入的碱基、两边都计入但计数方式不同的部分、达到阈值的碱基数、跌破和越过阈值的碱基数 |
| `totals.tsv` | 合计，**两种分母**：`by_row` 各行相加（重叠处按行重复计），`by_union` 重叠处只计一次。两个区间 [0,100)、[50,150) 的总长分别是 200 和 150 |
| `threshold_20.bed` | **阈值状态区间**：每段相连的 `newly_below`（A 达标而 B 不达标）和 `newly_above`，附长度、A/B 均值和最低值、基因、主要原因；区域合计不超过 1 Mb 时还有两种状态不变的 `always_low`、`always_sufficient`（更大的区域加 `-flips all`） |
| `reasons.tsv` | 差值按原因组合分解（MAPQ、次要比对、重叠……），各项之和等于差值 |
| `evidence.tsv` | 计数不同的**全部**记录：read 名、位置、CIGAR、标签、在两套规则下的结果和贡献 |
| `depth_A/B/delta.bedGraph` | 逐碱基轨道（`-tracks all`） |
| `figures/` | 静态对比图和图中的数值 |
| `manifest.json` | 输入、规则、参数、版本和每个输出的摘要，供复算 |

```bash
depthtrace intervals -manifest cmp/manifest.json -state below -G BRCA1,TP53 -g genes.gff3 -o low.bed -evidence low.tsv
depthtrace figure    -manifest cmp/manifest.json -R chr17:43.04M-43.13M -g genes.gff3 -o fig.pdf
depthtrace evidence  -manifest cmp/manifest.json -R chr17:43094000-43094100 -o reads.tsv
```

`intervals` 从“有多少碱基跌破阈值”跳到“具体在哪里”，`-evidence` 同时读回这些位置上计数不同的 reads。

![静态对比图：A/B 深度、正负贡献、阈值状态、基因](docs/compare_figure.png)

图中是随包示例的 chrS:22,001–70,000（48,000 bp，960 个 50 bp 分箱）；`examples/run_example.sh` 从生成数据开始重做一遍，得到同一张图。

**敏感性分析**：有些 reads 无法判断是否符合规则（MAPQ 为 255、没有 NM 标签、没有碱基质量），默认保留。
`-A 规则 -sensitivity` 自动把规则 B 设为“全部去除”，看结论有多少依赖它们。B 只会更严，程序逐位点检查 B ≤ A，
若有例外会报告第一个位置和两边的深度，并以退出码 1 结束。

**这套规则在别的工具里怎么写**：`depthtrace recipe -A q=20,s -i in.bam -R chr1:1-1000000` 给出最接近的 samtools depth、
mosdepth、PanDepth 命令，逐条列出没有对应选项的条件，并给出结果与 samtools 相同的 DepthTrace 选项。

## 多规则扫描

```bash
depthtrace scan -i in.bam -b targets.bed -T 20 -P default -P 严格:q=30,P,s -vary q=10,20,30 -vary bq=13,20 -vary s -o scan
```

一次读取，同时按多套规则计数，每个碱基只归入三类之一：所有规则都达标、所有规则都不达标、**结论取决于规则**
（`depends_20.bed`）。`changes.tsv` 列出每条规则相对基准让多少碱基改变，以及只有它才改变的碱基；`interval_rules.tsv` 是区间 × 规则的表；
`pairs.tsv` 列出任意两条规则之间的差别和对应的 `compare` 命令。

![多规则扫描](docs/scan.png)

## 批量样本 × 靶区

```bash
depthtrace cohort -l samples.tsv -b targets.bed -T 20 -F 0.95 -g genes.gff3 -o cohort
```

`samples.tsv` 每行一个 BAM：路径、样本名、批次（后两列可省略）。达到 20× 的碱基少于 95% 的靶区记为低覆盖。输出：重复低覆盖的靶区按频率排序
（`recurrent.tsv`）、按批次统计（`batches.tsv`）、偏离群体的样本（`samples.tsv`）、样本 × 靶区矩阵（平均深度、达标比例），以及可筛选、排序的单文件网页
`cohort.html`。样本缺少某条参考序列时记为 `NA`，不参与分子和分母，例如“2 个样本中 1 个低覆盖”写作 1/2。

![批量靶区矩阵](docs/cohort.png)

## 同一批 reads 的两个 BAM

```bash
depthtrace bamdiff -1 bwa.bam -2 dragen.bam -R chr6:31M-33M -T 20 -o diff
```

用于比较两种比对软件、两个版本或两套参数。先逐碱基比较深度，再按读段组、名称、R1/R2 和比对位置匹配记录，把计数不同的每条记录归入一类：
位置移动、CIGAR 不同、过滤结果不同（MAPQ 或 flag 变了）、配对重叠状态不同、多出的比对、只在一个文件中、无法唯一匹配。各类之和等于深度差。
参考序列的长度或 M5 不同时拒绝比较。`-search file` 会到整个文件里找移走的 reads。

## 复算与核对

`compare`、`scan`、`cohort`、`bamdiff` 和 `depth -manifest` 都写清单。

```bash
depthtrace replay -manifest cmp/manifest.json      # 重新计算；-i 指定搬动过的 BAM
depthtrace verify -manifest cmp/manifest.json      # 不重算，只核对结果文件
```

`replay` 把三件事分开报告：**记录内容**（读到的比对是否相同，与压缩方式无关）、**文件字节**（BAM 是否同一个文件）、**输出结果**
（每个输出文件的 SHA-256）。退出码 0 表示内容已确认且结果相同，1 表示结果不同，3 表示结果相同但清单里没有内容摘要可核对
（归档时用 `compare -identity records` 或 `-identity full`）。

## 图形界面

运行 `depthtrace`（或带上文件 `depthtrace gui -g genes.gff3 a.bam b.bam`），浏览器自动打开。

- 拖动选区放大，滚轮缩放，Shift+拖动平移；输入 `chr1:1.5M-2M` 或基因名（载入注释后）跳转；「全基因组」总览。
- 窗口大小、步长、全部过滤条件随时可改；8 种图形样式；统计表、深度分布、GC-深度、按基因统计。
- **对比 ▾**：设置规则 B，显示 A、B 和差值，差值图底部的色带标出跌破阈值、越过阈值和一直低覆盖的位置。
  下方「规则对比」里点「列出区间」，单击一段就读回造成差别的 reads；可导出 BED、静态图（SVG / PDF）和可复算的结果包。
- **分析 ▾**：对当前区域做多规则扫描、比较两个 BAM，对打开的样本生成靶区矩阵；都给出对应的命令行。
- 图可以存为 PNG / SVG，数据可以存为文本；界面设置保存在浏览器里。

只监听本机 127.0.0.1，链接带随机令牌。退出点右上角「退出」。

## 命令行出图

```bash
depthtrace plot -i normal.bam -i tumor.bam -R chr17:7.56M-7.6M -g genes.gff3 -r ref.fa -c -o fig.svg
depthtrace plot -i a.bam -G TP53,BRCA1 -g genes.gff3 -o figs/          # 每个基因一张，附 index.html 总览
depthtrace plot -i a.bam -R chr8 -style point -smooth 15 -o chr8.pdf
```

旁边的 `fig.depth.txt` 是图中每个碱基的深度（每个样本一列，`NA` 表示该样本没有这条参考序列；`-text no` 不写）。

- **投稿**：`-letters` 给各个分图标上 a、b、c；`-width 720` 的图放进 180 mm 宽的版面时，图中文字约 7–8 pt；`-lang en` 用英文；`-title` 换掉图下方的说明文字。
  PDF 用标准字体，不含中文，图中文字固定为英文；要中文请用 SVG。
- **从图里读回数值**：SVG 的每个分图是一个带名字的组（`<g id="depth-1">`、`thresholds`、`genes`……），`data-x`、`data-y` 写着坐标轴两端的像素位置和数值，
  程序可以把曲线换算回深度。测试就是这样把图和逐碱基深度逐点对照的。

![命令行出图示例](docs/plot_example.png)

8 种样式（`-style`）：

![图形样式](docs/styles.png)

## 计数规则

规则合同的编号是 `deptrace-counting/3`，2.1 以来没有变，写在每份清单里。

1. **计入的碱基**：CIGAR 的 `M`、`=`、`X`。`D` 默认不计（`-J` 计入），`N`（剪接）、`I`、`S`、`H`、`P` 不计。
2. **排除的 reads**：未比对的，以及含 `-x`（默认 1796 = 0x4+0x100+0x200+0x400）中任一位的；补充比对（0x800）默认计入。`-incl` 要求全部位都有。
3. **MAPQ**：小于 `-q` 的排除。255 表示“不可用”，设了门槛时默认保留并报告条数，`-mapq255 drop` 去除。`-u` 本身就包含 MAPQ ≥ 1。
4. **碱基质量**：`-bq` 只作用于 `M/=/X` 的碱基，不影响 `D`。没有质量值的 reads 见下表。
5. **一致度** = 匹配 ÷（匹配 + 错配 + 插入缺失的次数），由 CIGAR 和 NM 算出（即 1 − minimap2 的 `de`）。算不出时默认保留，`-noid drop` 去除。
6. **配对重叠计一次（`-s`）**：两端都是主比对、互相指向对方的一对 reads，**文件中先出现的一端保留它实际计入的碱基，后出现的一端只去掉与之重复的碱基**。
   去重在碱基质量和缺失的判断之后进行，所以先出现的一端在某处是缺失、剪接或低质量碱基时，后一端在那里仍然计入。
   `-s=first` 是 samtools 的定义：后出现的一端在先出现的一端结束之前一律不计。
7. 深度不设上限；超出参考序列末端的比对在末端截断。

各工具处理不同的几种情况（同样的说明写在每份清单的 `definitions` 里）：

| 情况 | DepthTrace 默认 | 可选 | `samtools depth` |
|---|---|---|---|
| 没有序列（SEQ 为 `*`，多为次要比对） | 按 CIGAR 计数，与有序列的相同 | 它也没有质量值，设了 `-bq` 时按下一行 | 不用 `-q` 时相同；用 `-q` 时开发版 327f095 一个碱基都不计，1.24 和 1.25 的结果不定，见下 |
| 没有碱基质量（QUAL 为 `*`） | 只在设了 `-bq` 时有区别：全部碱基计入，并报告条数 | `-noqual drop` 整条去除；`-noqual noseq` 只去除连序列也没有的 | 等于 `-noqual noseq` |
| 缺失 `D` | 不计 | `-J` 计入，不看 `-bq`（那里没有碱基） | `-J` 相同；同时用 `-q` 时看缺失后面一个碱基的质量 |
| 配对两端重叠 | 各计各的 | `-s`、`-s=first`，见第 6 条 | `-s` 等于 `-s=first` |
| 补充比对（0x800） | 计入，不参与配对去重 | `-P` 去除（连同次要比对） | 计入；用 `-s` 时只按名字配对，补充比对也参与 |

### 与 samtools、mosdepth、PanDepth 的异同

“相同”指在下列版本和选项上实测的结果（`testdata/test_tools.py`：samtools 1.25 之后的开发版 327f095、mosdepth 0.3.15、PanDepth 2.26；数据见[验证](#验证)），其他版本没有测过。

| 条件 | 结果 |
|---|---|
| 默认、`-q`、`-x`、`-incl`、`-J`、`-P`、`-minlen` | 与对应的 `samtools depth` 选项逐位点相同 |
| `-bq 20 -noqual noseq` | 与开发版 327f095 的 `samtools depth -q 20` 逐位点相同（不写 `-noqual noseq` 时，只在没有序列的记录处不同）。与 1.24、1.25 比较时，没有序列的记录处仍会不同，见下 |
| `-s=first -P` | 与 `samtools depth -s -G 0x900` 逐位点相同，可以再加 `-q`、`-bq`、`-J` 等 |
| 染色体、窗口、BED、基因统计表 | 与 PanDepth 每一列都相同。两处例外：PanDepth 把 BED 的起点当作从 1 开始，区域会多算前面一个碱基；染色体末尾只剩 1 bp 时它不输出那个窗口 |
| `-s` | 定义不同，见下 |
| `-J` 与 `-bq` 同时用 | samtools 用缺失后面一个碱基的质量决定 `D` 计不计；DepthTrace 一律计入 |

配对重叠的三种定义。例子（`testdata/test_features.py` 的 mate_definition）：R1 为 `60M9D40M`，R2 为 `100M` 并盖住 R1 的 9 bp 缺失。在这 9 个位置上只有 R2 有碱基：

| 工具 | 在缺失处的深度 | 定义 |
|---|---|---|
| DepthTrace `-s` | 1 | 只去掉两端都计入的碱基 |
| DepthTrace `-s=first`、samtools `depth -s` | 0 | 后一端在前一端结束之前一律不计 |
| mosdepth（默认） | 1 | 去掉两端都计入的碱基，但只对标记为 proper pair 的 reads |

**没有序列的记录与 samtools 1.24、1.25**：这两个版本的 `depth -q` 不检查质量值有多长，遇到没有序列的记录，就把它后面的标签字节当成质量值来比较。
结果取决于标签的内容，所以同一批记录存成 BAM 和 CRAM，samtools 自己的两个结果也不同。之后的开发版已改为这种记录一个碱基都不计，`-noqual noseq` 与它相同。
依据是两个版本的源码；去掉这一检查后重新编译，差异全部重现，而且只在这些记录处。

`-s` 与 samtools `depth -s` 的差别来自两处：先出现的一端在那里是缺失、剪接或低质量碱基；samtools 只按名字配对，补充比对也参与。
`-s=first -P` 与 `samtools depth -s -G 0x900` 逐位点相同。
`depthtrace recipe -A 规则` 写出最接近的 samtools 命令，以及**与这条命令逐位点相同的 DepthTrace 选项**；没有这样的选项时说明原因。

**在你自己的数据上核对**：`bench/crosscheck.py`（在 Linux 包和源码包内）按 `recipe` 的命令运行你装有的 samtools、mosdepth、PanDepth，逐位点比较，并记录每个程序的用时、内存峰值和输出大小。
`--strata` 把普通区、重复区、低可比对区分开统计，区域文件可以用 [GIAB 的基因组分层](https://doi.org/10.1038/s41467-024-53260-y)（GRCh37、GRCh38、CHM13）：

```bash
python3 bench/crosscheck.py --bam a.bam --region chr20:1-64444167 --policy 'q=20' \
        --strata easy=GRCh38_notinalldifficultregions.bed.gz --strata segdup=GRCh38_segdups.bed.gz --strata lowmap=GRCh38_lowmappabilityall.bed.gz
```

## 在 Linux 服务器上

- **线程数**：不写 `-t` 时取进程能用的核数（`taskset`、cpuset），不超过容器的 CPU 配额（Docker、Kubernetes 等，cgroup v1 和 v2），也不超过批处理系统分给作业的核数
  （`SLURM_CPUS_PER_TASK`、`NCPUS`、`PBS_NUM_PPN`、`NSLOTS`、`LSB_DJOB_NUMPROC`）。线程多于配额时，系统会反复暂停整个进程，反而更慢。`depth -h` 里 `-t` 一行写着取了多少、依据是什么。
- **内存**：`depth` 每个线程大约需要 5–25 MB。容器有内存上限时，线程数和垃圾回收都按它来。
- **数据还不在内存里时**（第一次读、网络盘、云盘）：后面要用的数据会提前向磁盘请求，线程不必等一次读一次；分散的小靶区差别最大。已在内存中的数据不受影响，结果也与此无关。
  `-profile` 显示提前请求了多少；`DEPTHTRACE_NOAHEAD=1` 关闭。
- **处理器**：x86-64（有 AVX2、BMI2 和 LZCNT，即 Intel 2013 年、AMD 2017 年以后的）和 ARM64（Graviton、鲲鹏等）各有专门的汇编代码，其他处理器用通用代码。
  解压有几种做法，哪种最快因处理器而异，程序在运行开始的几毫秒里用实际数据比较，然后选定。`depthtrace selftest` 的「解压速度」一行显示本机的速度。

```bash
#!/bin/bash
#SBATCH -c 8 --mem=2G
depthtrace cohort -l samples.tsv -b targets.bed -T 20 -o cohort      # 用分到的 8 个核
```

## 性能

2 核 x86-64 云主机上的墙钟时间（秒，斜线前后是 1 和 2 个线程；5 次的中位数，各程序轮流运行，文件已在内存缓存里）。数据都是模拟的 30×：短读（20 Mb 参考，602 MB BAM）；
质量值分档的短读（20 Mb），存成 BAM（233 MB）、CRAM 3.0（100 MB）和 CRAM 3.1（89 MB）；长读（10 Mb，312 MB BAM）。其他工具都用 libdeflate 编译。

| 工作 | 程序 | 短读 | 质量分档，BAM | CRAM 3.0 | CRAM 3.1 | 长读 | 内存（MB） |
|---|---|---|---|---|---|---|---|
| 1 kb 窗口统计 | **DepthTrace** | 1.48 / 0.73 | 0.78 / 0.40 | 0.40 / 0.21 | 0.37 / 0.21 | 0.75 / 0.43 | 19–43 |
|  | PanDepth | 2.26 / 1.59 | 1.27 / 1.00 | 0.79 / 0.60 | 0.73 / 0.56 | 1.52 / 1.08 | 123–156 |
| 1 kb 窗口，配对重叠计一次 | **DepthTrace** | 1.48 / 0.79 | 0.84 / 0.44 | 0.68 / 0.37 | 0.83 / 0.45 | 0.87 / 0.49 | 18–56 |
|  | mosdepth | 2.35 / 2.37 | 1.34 / 1.40 | 1.28 / 1.04 | 1.46 / 1.27 | 1.31 / 1.18 | 43–97 |
| 每个碱基，文本 | **DepthTrace** | 1.96 / 1.19 | 1.30 / 0.77 | 0.91 / 0.55 | 0.90 / 0.54 | 1.16 / 0.65 | 38–102 |
|  | samtools | 3.20 / 2.47 | 2.02 / 1.69 | 1.49 / 1.29 | 1.44 / 1.31 | 1.90 / 1.35 | 3–18 |
| 500 个 300 bp 的 BED 区域 | **DepthTrace** | 0.35 / 0.19 | 0.20 / 0.11 | 0.28 / 0.18 | 0.28 / 0.19 | 0.75 / 0.43 | 15–37 |
|  | PanDepth | 0.47 / 0.41 | 0.28 / 0.28 | 0.42 / 0.40 | 0.41 / 0.44 | 1.26 / 0.99 | 120–145 |
|  | mosdepth | 2.25 / 2.19 | 1.27 / 1.32 | 1.19 / 0.97 | 1.54 / 1.40 | 1.23 / 1.12 | 43–97 |

PanDepth 和 samtools 的数值与 DepthTrace 相同（测速时一并核对）；mosdepth 对重叠的定义不同，读 CRAM 时必须给参考序列，其他程序在这四项工作中不需要。
云主机的速度每次不同，所以只能在同一张表内比较。没有测过完整的 30× 人类全基因组和 AMD 处理器。
全部数据在 `bench/results/fair_matrix_2.6.0.md`，可以用 `bench/fair_matrix.py` 在你的机器上重做。

**Apple M5 Pro（15 核，macOS 27.3.1）**：使用者对 2.5.0 的复测，1 kb 窗口统计，模拟短读 20 Mb、30×，毫秒。

| 线程 | 1 | 2 | 4 | 8 | 15 |
|---|---|---|---|---|---|
| BAM | 461 | 215 | 115 | 91 | 60 |
| CRAM 3.1 | 222 | 130 | 69 | 46 | 37 |

**与 2.5.0 相比**（质量分档的短读，2 个线程，7 次的中位数）：

| 工作 | BAM，毫秒 | BAM，内存 MB | CRAM 3.1，毫秒 | CRAM 3.1，内存 MB |
|---|---|---|---|---|
| 1 kb 窗口统计 | 431 → 400（−7%） | 46 → 23（−50%） | 227 → 207（−9%） | 56 → 42（−25%） |
| 配对重叠计一次 | 450 → 441 | 47 → 23（−50%） | 486 → 473 | 69 → 53（−24%） |
| 500 个 BED 区域 | 122 → 111（−9%） | 19 → 17（−7%） | 187 → 173（−8%） | 37 → 36（−5%） |
| 一个 100 kb 区域 | 11.1 → 8.6（−22%） | 14 → 16（+14%） | 10.3 → 9.7（−6%） | 15 → 17（+13%） |
| 整条染色体的 SVG 图 | 440 → 417（−5%） | 45 → 21（−54%） | 238 → 215（−9%） | 53 → 40（−25%） |
| 比较两套规则 | 576 → 577 | 69 → 63（−9%） | 349 → 351 | 93 → 90 |
| 扫描 5 条规则 | 658 → 629（−4%） | 96 → 65（−32%） | 690 → 672 | 119 → 100（−16%） |
| 每个碱基 | 759 → 704（−7%） | 49 → 32（−33%） | 568 → 579 | 70 → 46（−34%） |
| 碱基质量 ≥ 20 | 562 → 533（−5%） | 64 → 25（−60%） | 741 → 680（−8%） | 96 → 64（−33%） |

- 线程越多，内存差得越多。1 kb 窗口用 4 个线程：BAM 62 → 31 MB，CRAM 3.1 80 → 56 MB；8 个线程：BAM 87 → 45 MB，CRAM 3.1 112 → 70 MB。
- 小区域的内存多几 MB：程序到 16 MB 才开始第一次垃圾回收，换来更短的用时。

输出大小（233 MB 的那份数据）：每个碱基 DepthTrace 37.5 MB、mosdepth 36.0 MB（合并等深区段）、PanDepth 51.8 MB、samtools 329 MB（未压缩文本）；1 kb 窗口分别为 0.26、0.15、0.22 MB
（samtools 没有窗口统计；mosdepth 的列较少）。

## 验证

- **与真实的 samtools、mosdepth、PanDepth 逐位点对照**（`testdata/test_tools.py`，93 项）：模拟数据 1,495,000 个位置和一个 120 kb 的场景。默认、`-q`、`-x`、`-incl`、`-J`、`-bq`、`-P`、`-minlen`、
  `-s=first` 与 samtools 每个位置都相同；`recipe` 给出的选项与它写的 samtools 命令结果相同（30 组规则）；PanDepth 的各张统计表每一列都相同；定义不同的条件逐一验证了上表所写的差别。
- **不完整的索引**（`testdata/test_index.py`，708 项）：`.bai`、`.csi`、`.crai` 缺开头、中间、末尾的内容，为空，属于另一个文件，单条和多条参考序列，只有未比对 reads 的文件，合法的空文件。
  结果都与正确索引相同并有提示。
- **数字写错的索引**（`testdata/test_proof.py`，648 项）：索引条目齐全，但有一个数字不对（分箱号、块的起止、线性索引、CSI 偏移，或 CRAI 的序列、起点、跨度），或者属于数据块大小相同的另一个文件。
  各命令、清单、`index` 命令和图形界面都检查，网页上的提示另由 `test_gui_index.py`（13 项）检查。另做一次大规模的：3,004 个这样的索引，每个都查整个文件、一条序列和 6 个随机区域。2.5.0 有 445 个得出错误的深度而没有提示；2.6.0 有 2 个，
  都是[上面](#索引与数据文件的核对)所说仍可能漏掉的情况，`-check-index full` 能查出。
- **正确的索引不会被误判**：200 个公开的索引文件（真实数据，以及 samtools、htsjdk 等软件自带的测试数据）没有提示，结果与 2.5.0 相同，唯一的例外是 htsjdk 故意写坏的一个 BAI，2.6.0 能指出它。
  24 个文件用 samtools 建的 BAI 和 9 种分箱大小的 CSI（共 240 个）也没有提示，结果彼此相同。
- **公开的真实数据**（`testdata/test_real.py`，652 项）：28 个比对文件，来自 Illumina、Oxford Nanopore、PacBio 的全基因组、靶向、RNA、核糖体印迹和 10x 单细胞数据，
  由 BWA、BWA-MEM2、Isaac、STAR、minimap2、pbmm2、dorado 比对；共 1,327,248 条比对、5,719,490 个有覆盖的位置，最高深度 153,160。唯一的差别在 4 个位置：
  两条配对 reads 起点相同且先出现的较长时，mosdepth 0.3.15 少计一次，DepthTrace 与实际的模板数和 samtools 一致。`testdata/fetch_real.sh` 可以下载同样的文件重做。
- **CRAM**（`testdata/test_cram.py`）：读出的每条记录、每个标签都与 `samtools view` 逐字相同，包括 hts-specs 的 66 个官方 CRAM 3.0/3.1 文件（其余 3 个没有参考序列，按设计拒绝）、samtools 用 20 种设置
  写出的 80 个文件，以及 12 个公开的真实文件；5 种压缩方法另用 197 个官方测试向量核对。各命令和图形界面在 BAM 与 CRAM 上逐表对照，并逐位点对照 `samtools depth`：
  模拟数据 1,989 项，12 个真实文件（2,710,955 条比对）2,438 项，全部相同。参考缺失或不符、文件截断或损坏、没有排序时都拒绝并说明原因。
- **独立参照**：测试脚本用各自独立的简单算法重算每个结果（命令行、界面、图形、复算、扫描、批量、双 BAM），共 10,824 项，包括边界、损坏文件、不同线程数和不同 CPU 指令集。图形的检查把 SVG 里的曲线换算回深度，与逐碱基深度对照。
- **ARM64**：单元测试、自检和上面的几套测试在模拟器里运行，结果与 x86-64 相同。
- **Apple 芯片真机**：2.5.0 由使用者在 Apple M5 Pro（macOS 27.3.1）上复测，自检 904,996 项和 6 组测试脚本 3,117 项全部通过，与 2.4.0 的 59 组对照结果一致；用时见[性能](#性能)。2.6.0 另在 Apple 芯片真机上通过了内置自检。
- **测试报告中的问题**：敏感性分析与 MAPQ 255、无名称 BED 的复算、目标之间的 reads、9 bp 缺失处的配对重叠、不完整的索引、坐标与文件不符的索引，都固定成自动测试。
- **没有验证的**：Windows 和 Intel Mac 的真实机器（请运行 `depthtrace selftest`）；完整的 30× 人类全基因组，以及在它上面按普通区、重复区、低可比对区分开的对照
  （可用上面的 `bench/crosscheck.py --strata`）。真实数据的对照说明计算与定义一致，不说明哪套过滤规则更适合某种用途。

## 限制

- 输入必须是按坐标排序的 BAM 或 CRAM。SAM 需要先用 samtools 转换。CRAM 1.0 和还在起草的 4.0 不支持。
- 是否“唯一比对”取决于比对软件写的标签；不同软件的 MAPQ 不能直接比较。
- `bamdiff` 要求两个文件来自同一批 reads 且参考相同；去重、合并 reads 或改名之后匹配不上的记录会如实列为“只在一个文件中”。
- macOS 和 Windows 的包没有开发者证书签名。维护者有 Apple Developer ID 时用 `packaging/sign_and_notarize.sh` 签名和公证。

## 从旧版升级

- 软件改名为 DepthTrace，命令为 `depthtrace`。Linux 上 `sh install.sh --replace-old` 让原来的 `deptrace` 命令指向新程序。
- **清单**：`deptrace-manifest/2`（2.1–2.2）、`bamdepth-manifest/1`（2.0）仍可 `replay` 和 `verify`，输出按原来的文件和表头逐字节复现；
  新清单为 `depthtrace-manifest/3`，保留计数合同编号 `deptrace-counting/3`，因为规则没有变。
- **规则文件**：`deptrace-policy/1`、`bamdepth-policy/1` 照常使用。
- **结果会变的地方**（2.2 及以前是错的，见 [CHANGELOG](CHANGELOG.md)）：
  1. `-u -sensitivity` 漏掉 MAPQ 255 的 reads；用旧版做过这种分析的需要重算，`replay` 遇到这样的清单会给出警告。
  2. BED 区域之间的 reads 被算进清单的读段计数（深度本身没有受影响）。
  3. 没有名称列的 BED 写出的清单不能复算，现在可以。
- **2.6 修正的漏算**（2.5 及以前的结果可能偏低，甚至为 0，没有提示）：索引内容完整、但坐标与文件不符。例如另一个文件的索引，而两个文件的数据块大小恰好相同；或索引文件里有数字损坏。
  用文件自己的索引、且索引没有损坏时不受影响。不确定时运行 `depthtrace index -check in.bam`：报告“相符”就不受影响；报告“不符”的，用这个索引算过的结果需要重算。
- **2.5 修正的两种漏算**（2.4 及以前的结果可能偏低）：
  1. 索引不完整，或属于另一个文件（BAM 和 CRAM 都有可能，2.4 不提示）。2.5 只检查索引是否完整，坐标写错时也不提示，见上一条。
  2. 按区域、BED 或基因统计**内嵌参考序列（或没有参考序列）的 CRAM**，而且 reads 含剪接（`N`，即 RNA 数据）。
- 2.4 增加了 CRAM 输入，BAM 的结果和输出文件与 2.3 相同。用 BAM 写的清单可以在同一批记录的 CRAM 上复算（`replay -i x.cram`），反过来也可以；
  记录摘要按文件格式计算，两种格式之间不能直接比较，所以这时报告“输出结果相同，输入未能核验”（退出码 3）。
- 环境变量 `DEPTRACE_LANG`、`DEPTRACE_NOASM` 仍然有效，新名字是 `DEPTHTRACE_…`。

## 从源码编译

需要 Go 1.24 或更新版本，不需要其他库：

```bash
go build -o depthtrace .          # 当前平台；自动按 default.pgo（运行剖析）优化，约 20 秒
packaging/release.sh              # 全部平台的安装包和源码包，写到 dist/
go test ./... && ./depthtrace selftest
sh testdata/run_all.sh ./depthtrace   # 全部测试脚本，约 10 分钟，需要 Python 3.9、numpy 和 6 GB 内存；装有 samtools 等时一并对照
```

发行版用 Go 1.24 编译：更新的 Go 编出的程序要求更新的 macOS（Go 1.27 需要 macOS 13）。`.github/workflows/test.yml` 在 GitHub 的
Linux、macOS（Intel、Apple 芯片）和 Windows 机器上安装并运行这些包。

## 许可证

MIT，见 [LICENSE](LICENSE)。

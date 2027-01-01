# DepthTrace 示例 / Worked example

```sh
examples/run_example.sh          # 或 DEPTHTRACE=/path/to/depthtrace examples/run_example.sh
```

需要 Python 3（只用标准库）和 depthtrace；数据全部是模拟的。
Needs Python 3 (standard library only) and depthtrace; all data are simulated.

**中文**　脚本依次：

1. 用固定随机种子生成模拟场景 `demo/scenario.bam`：120 kb 参考 chrS，30× 双端 2×150 bp，含一段 6 kb 片段重复（两份拷贝）、一处 2 kb 缺失，约三分之一的配对重叠。
2. 按 `expected/manifest.json` 复算默认规则与“MAPQ≥30 + 主比对 + 配对重叠计一次”的对比，应报告记录内容相同、输出结果相同。
3. 列出 20× 处新跌破阈值的区间（全区 12,988 bp），筛出基因 DUPA 内不短于 100 bp 的，并读回造成差别的 reads。
4. 画静态对比图（应与 `expected/figure.svg` 相同）。
5. 复算 2.1.0 版（当时名为 deptrace）写的清单，结果仍逐字节相同。
6. 打印这条规则在 samtools depth、mosdepth、PanDepth 中的对应命令和没有对应选项的条件。

片段重复里的 reads 是 MAPQ 0，规则 B 去掉它们后那里低于 20×（`newly_below`）；2 kb 缺失在两套规则下都没有 reads（`always_low`），与规则无关。

**English**　The script

1. generates the simulated scenario `demo/scenario.bam` from a fixed seed: a 120-kb reference, 30× paired-end 2×150 bp, a 6-kb segmental duplication (two copies),
   a 2-kb deletion, about a third of the pairs overlapping;
2. replays `expected/manifest.json`, the default rule against “MAPQ ≥ 30, primary alignments, overlap of mates once”: record content and results must be reported equal;
3. lists the intervals that fall below 20× (12,988 bp in total), those of at least 100 bp in the gene DUPA, and reads back the reads that cause them;
4. draws the static figure (equal to `expected/figure.svg`);
5. replays a manifest written by version 2.1.0, when the program was called deptrace; the results are still equal byte for byte;
6. prints the samtools depth, mosdepth and PanDepth commands for the rule and the conditions they cannot express.

The reads in the duplication have MAPQ 0, so rule B leaves it below 20× (`newly_below`); the deletion has no reads under either rule (`always_low`).

![expected/figure.svg](expected/figure.svg)

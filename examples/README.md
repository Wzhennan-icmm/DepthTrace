# DepthTrace 示例 / Worked example

```sh
./run_example.sh                 # 或 DEPTHTRACE=/path/to/depthtrace ./run_example.sh
```

**中文**　示例需要 Python 3 和 NumPy。脚本先用固定随机种子重新生成模拟场景 `demo/scenario.bam`（120 kb 参考 chrS，30× 双端 2×150 bp；
一段 6 kb 片段重复、一处 2 kb 缺失、约三分之一的配对重叠，见 `demo/scenario_truth.json`），然后用随附的
`expected/manifest.json` 复算：比较默认规则与“MAPQ≥30 + 主比对 + 配对重叠计一次”，阈值 10× 和 20×。
复算报告应为“输入身份 已核验、数值结果 相同”，退出码 0——也就是在你的机器上得到与清单按清单核对一致的
逐碱基轨道、区间表、原因表和全部证据。最后打印这条规则在 samtools depth、mosdepth、PanDepth 中的对应命令
和无法对应的条件。`expected/intervals.tsv`、`expected/reasons.tsv` 是参考结果，可直接阅读。

**English**　The script regenerates the simulated scenario `demo/scenario.bam` from a fixed seed (120-kb
reference chrS, 30× paired-end 2×150 bp; a 6-kb segmental duplication, a 2-kb deletion and about a third of the
pairs overlapping, see `demo/scenario_truth.json`) and replays the shipped `expected/manifest.json`: the
default policy against "MAPQ ≥ 30, primary alignments, overlapping mates counted once", thresholds 10× and
20×. The report should read input identity verified, numeric results identical, exit status 0: the per-base
tracks, interval and reason tables and the complete evidence are verified against the manifest (physical record offsets may differ after recompression). It ends with the
samtools depth / mosdepth / PanDepth recipe of the policy and the rules those tools cannot express.
`expected/intervals.tsv` and `expected/reasons.tsv` are the reference results, for reading.

All data are simulated; the example needs Python 3 with NumPy and the depthtrace binary.

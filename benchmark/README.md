# 带真值的 MSA 横向比较

这里评价一件事：已知哪些位置按更高概率发生替换时，各种打分方法能找回多少可变列，能否把替换率由低到高排对。测试集有 **48 个独立家族**，每个家族做四个配对版本。同一家族的四个版本共享祖先、后代及标签。

## 主要结果

在连续可变区段且无 gap 的条件下，SCAW-RVNE 对可变列的灵敏度为 0.808，特异度为 0.668。原始 RVNE 分别为 0.779 和 0.674。两种方法都使用小组冻结的 RVNE 参数，各自的分类阈值只在开发家族中选择。

| 同一家族的输入 | 原始 RVNE 的 Spearman | SCAW-RVNE 的 Spearman | 家族内平均差及 95% 区间 |
|---|---:|---:|---:|
| 连续区段，无 gap | 0.735 | 0.779 | +0.044 [0.036, 0.052] |
| 连续区段，加入缺失 | 0.702 | 0.731 | +0.029 [0.020, 0.039] |
| 打乱列序，无 gap | 0.735 | 0.686 | −0.049 [−0.056, −0.042] |
| 打乱列序，加入缺失 | 0.702 | 0.614 | −0.089 [−0.101, −0.076] |

每列里的氨基酸和该列标签随列一起移动。打乱以后，逐列方法仍看到完全相同的残基，但 SCAW-RVNE 接收到不同的邻居。这个配对实验表明，邻域信息在模拟的连续区段里改善了排序，在可变位点分散时反而产生了损失。区间来自八个设计条件内按家族配对重抽样 2,000 次。[逐家族配对差的统计结果](results/paired_methods.tsv)

![同一家族内 SCAW-RVNE 相对 RVNE 的 Spearman 差值及 95% bootstrap 区间](paired_effect.png)

**读 gap 结果要看两个分母。** 连续区段加入缺失后，SCAW-RVNE 平均能给 80.6% 的列打分。在各方法共同可打分的列中，可变列灵敏度为 83.3%；把全部已知可变列放回分母，实际找回率为 66.9%。在缺失前后使用完全相同的可比列重新计算，SCAW-RVNE 的 Spearman 平均下降 0.038。[分类、覆盖率与全阳性找回率](results/summary.tsv) · [相同列上的 gap 配对比较](results/paired_gap_summary.tsv)

## 实验设计

1. **先定标签再生成残基。** 每个家族先均匀抽取祖先残基。长度的三分之一设为快变区，列速率从均匀分布 [0.85, 1.65] 抽取；其余列从 [0.18, 0.65] 抽取。后代各列以 `1 − exp(−divergence × rate)` 的概率替换为其他 19 种氨基酸之一。快变列是阳性。每列真值来自生成参数，某一快变列偶然没有观察到替换仍保留阳性标签。
2. **改变题目要求的三个维度。** 序列数 12 或 36，比对长度 72 或 144，分歧强度 0.20 或 0.65，共八种组合。分歧强度是生成参数。每个组合有 3 个开发家族和 6 个独立测试家族，二者使用不同的随机种子流。每个家族都有自己的祖先，全部输入由主种子 418723 确定。
3. **配对检验 gap 和邻域。** 每个家族原始列形成连续快慢区段，在此基础上加入两种改变。缺失条件下，对单元格施加 3% 的随机遮蔽，并令约 55% 的序列在占全长五分之一的连续列带内缺失，列带可绕过末端。邻域对照将完整列随机重排，包括标签及已生成的 gap。由此得到连续/打乱 × 无缺失/遮蔽四个版本。这个设计保留列坐标，可精确核对同一位置。
4. **先校准再测试。** 仅用 24 个开发家族的连续、无 gap 版本。从共同有效列中合并所有开发位点，每种方法各选一个使灵敏度加特异度最大的阈值，并列时选较高阈值。分类按“分数大于等于阈值即预测可变”。同一阈值用于四个测试条件。所有评分模型参数事先取自冻结的小组设置。
5. **按家族汇总。** 灵敏度、特异度及 Spearman 在当前输入的六种方法共同有效列上计算。Spearman 比较连续模拟速率与变异性分数，并列取平均秩；常数或有效列不足记为 NA。各方法自身的覆盖率和全部真阳性找回率另外统计。各家族等权，表中有指标对应的家族数和样本标准差。专门的 gap 配对表在同一家族遮蔽前后再次取共同列交集。开发阶段只有阈值拟合按位点加权。

## 六种方法及来源

| 方法 | 用来检验什么 |
|---|---|
| Shannon | 小组实现的 Henikoff 加权列熵。只使用各残基的频率。 |
| BLOSUM62-SOP | 小组实现的加权 BLOSUM62 残基对平均分，取负后表示变异性。 |
| JSD | 小组实现的单列 Jensen–Shannon 散度与背景比较，取负后表示变异性。 |
| ClustalW 2.1 | 调用独立的 ClustalW 程序。使用 CONVERT 保持输入比对，核对每条序列与输入逐字符相同。读取软件的共识符号，将星号、冒号、点号、空白按变异性从低到高映射成 0–3。四档分数存在大量并列。 |
| RVNE | 小组原始参考实现，使用 Henikoff 加权。采用小组 CLI 的最终分数，乘非 gap 覆盖率后取负。缺失比例大于 30% 的列记为缺测。 |
| SCAW-RVNE | 小组的批量 RVNE 与邻域方法，采用 CLI 的最终输出，同样取负。计算时对每份 MSA 逐列核对批量和原始 RVNE 底层分数及缺测位置。 |

三个基线使用相同的 Henikoff 权重和零额外 gap 罚项。ClustalW 共识是可独立运行的工具对照，其四档标度会影响可选分类阈值的数量。原始和批量 RVNE 在本次 216 份输入上的最大绝对差为 2.67 × 10⁻¹⁵。运行器核对上游代码、矩阵与参数表的文件指纹；上游参数取自历史开发过程。这个 fork 的实验设计、模拟器、评估代码及文档由 Codex 辅助生成，评分器实现归上游项目。见[冻结的小组源码](https://github.com/Dianyu-Lai/BMI_GROUP_PROJECT/tree/8091e19394419b258ec585509b2ad9231ec6eab4/code)、[Clustal 官方资源](https://www.clustal.org/clustal2/)及[固定版本指纹](scorers.lock.json)。

## 复现

从本仓库根目录开始。已测试 Python 3.10.13、NumPy 2.2.6、SciPy 1.15.3 和 ClustalW 2.1。先确保 ClustalW 2.1 可执行文件可用。示例用名为 clustalw2 的程序，若本机命名不同，可把参数替换成可执行文件的绝对路径。

```sh
python -m pip install -r benchmark/requirements.txt
git clone https://github.com/Dianyu-Lai/BMI_GROUP_PROJECT.git ../bmi3-group-scorers
git -C ../bmi3-group-scorers checkout --detach 8091e19394419b258ec585509b2ad9231ec6eab4
python -m benchmark.run --upstream ../bmi3-group-scorers --clustalw clustalw2 --out rerun --save-sites
```

默认产生完整实验。初次检查环境可加 `--dev-reps 1 --test-reps 1` 并换一个新的输出目录。省略 `--save-sites` 时仍会生成八份 TSV 表和一份 JSON 运行记录。用以下命令运行含小组官方命令行对照在内的九项测试：

```sh
BMI3_UPSTREAM=../bmi3-group-scorers BMI3_CLUSTALW="$(command -v clustalw2)" python -m unittest -v benchmark.test_benchmark
```

图可用 Matplotlib 3.9.4 重画，命令为 `python -m benchmark.plot_effect rerun/paired_methods.tsv paired_effect.png`。

## 文件导航

| 文件 | 用途 |
|---|---|
| [simulate.py](simulate.py) | 创建家族、列标签、连续速率和可追溯的配对副本。 |
| [scorers.py](scorers.py)、[scorers.lock.json](scorers.lock.json) | 调用六种方法，固定上游文件，检查 ClustalW 坐标和 RVNE 数值。 |
| [metrics.py](metrics.py)、[run.py](run.py) | 冻结阈值，计算指标，配对比较，保存所有汇总与复现记录。 |
| [test_benchmark.py](test_benchmark.py)、[requirements.txt](requirements.txt) | 检查随机复现、坐标映射、阈值并列、有效列分母和官方 CLI 一致性；列出 Python 依赖。 |
| [data/sites.zip](data/sites.zip) | 含 216 套输入，每套有 alignment.fa 和 sites.tsv。position 是当前列号，source_position 是随机排列前的原始列号，均从 1 开始。每行有真值、连续速率、各方法分数和共同有效标志。 |
| [results/inputs.tsv](results/inputs.tsv)、[results/manifest.json](results/manifest.json) | 每份输入的 FASTA 与真值指纹、底层复现误差、种子、软件版本。真值指纹逐行连接原始列号、0/1 标签、17 位有效数字的速率，字段用制表符、行用 LF。 |
| [results/thresholds.tsv](results/thresholds.tsv) | 六种方法各自冻结的开发阈值和校准列数。 |
| [results/families.tsv](results/families.tsv)、[results/summary.tsv](results/summary.tsv)、[results/by_condition.tsv](results/by_condition.tsv) | 每家族每种方法的指标、四种输入条件下的总体汇总，以及按序列数、长度和分歧细分的结果。 |
| [results/paired_methods.tsv](results/paired_methods.tsv)、[results/paired_gap_families.tsv](results/paired_gap_families.tsv)、[results/paired_gap_summary.tsv](results/paired_gap_summary.tsv) | SCAW 与原始 RVNE 的配对差及区间，以及固定同一批可比列的遮蔽前后差值与汇总。 |
| [plot_effect.py](plot_effect.py)、[paired_effect.png](paired_effect.png) | 读配对结果表绘图及本次运行的图。 |

**适用范围。** 这些输入是从共同祖先直接生成的已对齐模拟家族。它们可检验快慢替换区的恢复，并区分邻域与缺失的影响。功能残基注释、真实球状结构域的准确率、真实进化树、插入缺失及比对错误需要各自的验证数据。这里的遮蔽只代表缺失观察。

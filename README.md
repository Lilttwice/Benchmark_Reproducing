# BMI3 Group 1 · 蛋白质 MSA 保守性 benchmark

给一份已经对齐的蛋白质序列，评分器能找回哪些预先设为容易变异的列？这里提供独立生成的标签、六种方法在同一批输入上的结果，以及可以复跑的代码。小组评分器固定在提交 `8091e19`，个人 fork 维护实验与评估。[小组评分器源码](https://github.com/Dianyu-Lai/BMI_GROUP_PROJECT/tree/8091e19394419b258ec585509b2ad9231ec6eab4/code)

- **第一次阅读**可以从[实验说明与复现步骤](benchmark/README.md)开始。
- **直接查结果**可以打开[六种方法汇总](benchmark/results/summary.tsv)和[同一家族内 SCAW-RVNE 与 RVNE 的差值](benchmark/results/paired_methods.tsv)。
- **核对一列**可以下载[全部 FASTA、逐列标签及六种分数](benchmark/data/sites.zip)。压缩包内按家族和实验条件排列，每个位置可追溯到原始列。

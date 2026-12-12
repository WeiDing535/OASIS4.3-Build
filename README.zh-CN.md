# OASIS Insulin v0.5 中文说明

[English](README.md) · [最终模型](results/primary_model.cif) · [精修数据](results/primary_refined.mtz) · [计算指标](results/summary.json) · [复现记录](results/verification.json)

本版修复 Insulin 模型中密度支持较弱的链末端。仓库提供了上一阶段的输出，可以直接复现修复过程。若从原始 SAD 衍射数据和序列开始，请先运行 [v0.4 定相与初始建模](https://github.com/WeiDing535/OASIS4.3-Build/tree/experiment/insulin-v04)，再把输出目录传给本版。

## 实验结果

| 评价指标 | v0.4 | v0.5 |
|---|---:|---:|
| R-work | 28.88% | **25.59%** |
| R-free | 28.70% | **27.91%** |
| Cα 坐标匹配 | 46/51 | 51/51 |
| N、Cα、C 三个主链原子均匹配 | 42/51 | 51/51 |
| Cα 匹配且残基类型正确 | 43/51 | 51/51 |

以 1 Å 为匹配阈值，匹配的 Cα 均方根偏差约为 0.150 Å。A 链第 15 位的 OE1 和 B 链第 4 位的 NE2 仍缺少充分的密度支持。该案例在开发中反复使用，不能据此推断其他晶体的建模精度。

## 安装与运行

需要 Linux、Bash、Python 3.12 和单独部署的 OASIS-Refine。精修程序及其约束数据需提前安装。以下命令在仓库根目录执行。将示例路径改成本机精修程序的根目录。

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OASIS_REFINE=/absolute/path/to/OASIS-Refine
bash run.sh
```

脚本首行打印新建的计算目录，默认位于系统临时目录。若要长期保存，运行前可设置 `export TMPDIR="$HOME"`。每次运行会创建新目录。程序并行运行四组候选搜索与精修。

使用自己的 Insulin v0.4 计算结果时，执行 `bash run.sh /path/to/v04-run`。输入目录应与 [baseline](baseline) 的文件布局一致。

| 文件 | 用途 |
|---|---|
| inputs/native.mtz | 观测振幅、标准差和自由集标记 |
| inputs/map_phases.mtz | 初始密度图系数和相位信息 |
| insulin-chains.fasta | 两条链的氨基酸序列 |
| joined/primary_model.cif | 待修复的初始模型 |
| joined/primary_refined.mtz | 计算首轮工作集反馈图的精修反射 |

## 计算方法

1. 在工作集密度图中定位弱支持区，向前多移除两个残基。本例保留 B 链前 19 个残基，重新精修剩余模型。
2. 从断点逐个生长主链。每个随机种子在每一步最多保留 360 条候选路径，综合考虑序列、密度、几何构象及原子冲突。
3. 对四个候选分别精修。要求序列完整、严重非键接触为零、弱支持原子不超过六个，再按最低 R-work 选择。
4. 利用工作集反馈图重建侧链，并按相同规则重新选择。程序不使用参考坐标或 R-free 选择候选。

## 查看和验证结果

计算目录中的 primary_model.cif 是最终坐标，primary_refined.mtz 是精修反射，summary.json 记录每次候选的得分和最终选择。仓库 [results](results) 目录保存本次实验结果。

参考结构只用于计算完成后的独立检查。在仓库根目录设置 RUN 为首行打印的计算目录，然后执行以下命令。本次选中 repack，若其他运行的 summary.json 中 selected 不同，请使用对应名称。

```bash
repo=$PWD
(cd "$RUN" && PYTHONPATH="$repo/src" python "$repo/scripts/audit.py" repack)
```

如需核对两次独立运行，执行 `python scripts/verify.py "$RUN1" "$RUN2"`。脚本比较关键文件的 SHA-256，检查三张反馈图是否排除自由集，并核查六轮精修的自由集标记。两次运行应使用相同的输入和软件环境。

本分支整理自 OASIS4.3-Build 的 ffde3a4 版本，通用统计模型来自 1TQW。参考坐标来自该版本的 Insulin 验证数据集。许可见 [LICENSE](LICENSE)。

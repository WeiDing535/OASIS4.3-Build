# OASIS-Build V3.1

Experimental single-chain protein backbone tracing and sequence assignment. Use Linux, Python 3.11+, CUDA-enabled PyTorch 2.6+, NumPy, SciPy and Gemmi. Keep the repository src directory. From this directory, run

    sha256sum -c SHA256SUMS
    ./run.sh map.mtz seq.fa new_run

Supply work-set map coefficients H K L FWT PHWT in this order and one standard protein sequence. Use a fresh output directory. Read new_run/model.cif. The builder uses learned denoising, fragment assembly, density feedback and a multi-map consensus for low assignment. The five checkpoints are for inference. No reference coordinates are needed.

The historical development benchmark in results.csv passed 116/120 with simulated 30° acentric mean absolute phase error (seed 919). Historical groups were used for development across versions. The ideal-phase columns come from a separate baseline. These are backbone results, with no claim of independent validation, experimental SAD performance or all-atom refinement.

## 中文说明

在本目录执行上面的校验和运行命令。输入按顺序包含 H K L FWT PHWT 的工作集地图系数和单条标准蛋白 FASTA。请使用新的输出目录，最终主链和序列指派保存在 model.cif。低指派率时自动启动多图共识。

模拟非中心反射平均绝对相位误差 30°，开发集达标 116/120。按分辨率分组，界点为 1.6、2.0、2.5 Å。各组覆盖率、精度和正确序列覆盖率最低百分比分别为 98/98/95、95/97/90、90/95/85、80/90/75。历史分组仅供追溯。理想相位数据来自独立的旧流程。此版本仅发布推理程序和已有评测表。

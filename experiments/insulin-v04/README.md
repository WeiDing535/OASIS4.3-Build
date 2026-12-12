# OASIS Insulin v0.4

从本仓库运行时，先激活已配置的 Python 虚拟环境，设置 OASIS_REFINE 为包含 minirefmac 的 OASIS-Refine 绝对路径，执行 `bash experiments/insulin-v04/run.sh`。包装脚本在临时目录创建下述布局，使用本仓库的源码和统计库。本机复跑记录对应原始布局。

在本机 OASIS 工作区执行 `bash insulin-v04-release/launch.sh`。脚本会创建同级新目录并打印路径。样品输入为 sad.mtz 和 insulin-chains.fasta。数据集参数为波长 2.0 Å、一个拷贝、溶剂比例 0.40、FreeR_flag 等于 0 表示测试集。MTZ 未记录波长，参数沿用实验设置。

## 适用范围

仅验证 Insulin 的 I 21 3 晶体，假设六个半胱氨酸构成三个二硫键。代码对空间群、六个位点、两条链及短缺口有专用假设。没有读取起始蛋白模型、已知 sg.pdb 或已有相位。工作区必须有 .oasis-env、review-2026-11-30/dev 下的 OASIS4.3-Build 和 OASIS-Refine，以及 github-insulin-v02 下的通用 src 与 models。使用 Linux 多进程。建模不调用 Buccaneer 或 SHELX。开发时曾另跑 SHELXD 作为对照，没有将其解输入建模流程。

## 算法

1. search.py 从工作集选取可用的反常差值并分壳归一化。centers.py 在实空间峰与倒空间振幅间迭代，搜索三个中心。solve.py 将中心分裂成六个位点并逐步提高拟合分辨率。
2. phase.sh 分别对两个手性运行内部 SAD 与密度修饰。hand.py 按密度偏度选择手性。依次保留无距离约束、二硫键距离约束、相位辅助反常差值再拟合三套图。此处的拟合假定 Insulin 这三轮手性一致。
3. 追踪九组主链，同时在硫峰附近收集候选。assembly.py 用整数规划联合分配硫位点和序列窗口。starter.py 在相邻片段连接后精修，若局部肽键修复未通过，保留原坐标交给精修。此次有一处这样的连接。
4. tail_candidates.py 使用工作集反馈图定位末端。close.py 对短缺口尝试五组不同修剪长度并拟合扭转角。pick.py 按密度、构象和修剪长度评分。publish.py 在不减少指派、不增加严重碰撞的条件下最小化 R-work。R-free 不参与程序选轮。
5. 结果保存在新目录 joined/ 下。check.py 单独读取参考结构供事后评价，未在 launch.sh 中调用。verify.py 比较两次运行产物、核对精修标记和反馈图 HKL。脚本检测不到其他间接信息影响。

## 结果与局限

本机实验选择 complete 轮次。R-work 为 28.88%，R-free 为 28.70%。51 个位置均有模型，参考评价得到 46 个 Cα 匹配、42 个 N–Cα–C 匹配，43 个位置的 Cα 和残基类型同时匹配。B 链 22、23、25 位附近有六个密度支持较弱的原子。严重非键接触为零，仍需检查局部主链构象和序列位置。不能将 51 个指派当成 51 个正确残基。

独立的末端重新定位试验未纳入版本。一种位移方案精修后 R-work 为 28.17%，R-free 为 31.70%，弱支持原子增至九个。开发期间反复观察过同一数据集的评价结果，本记录不能用作独立泛化测试。复跑验证计算可重复性。

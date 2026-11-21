# TODO

标"待决定"的条目还没有定要不要做。

## 实验

- [ ] 把Marin（`-method Marin`）作为baseline加进实验配置，在小数据集和pb0、jicf0上测一遍。它不保证误差界，解压时会打印Warning，属于正常现象。
- [ ] （待决定）用修好的MFEM读取重跑Datasets 4、5上MGARD-X的非GLL布局，并重画small-rate-distortion图。旧代码在`-grid-assumption uniform`下把MFEM数据读乱了，现有结果是在错乱的数据上测的。去掉MGARD坐标的float舍入也会让double精度下的MGARD结果有极小变化，可以一起重跑。
- [ ] MRCZ压缩去掉了缓冲区清零，单核压缩快了约32%，论文里MRCZ的吞吐率需要重测。
- [ ] 跑实验前重新安装程序：`install/bin`还是11月13日的旧版本。t1会自动构建并安装，但直接调用`install/bin`的sbatch（例如`run_pb0_fdwz_tree_prediction_error_distribution.sbatch`）不会。
- [ ] 测FDWZ改用fast Huffman后的速度，快的话删掉慢的分支（之前决定往后放）。

## 代码

- [ ] 审`third_party/phase_timer`，然后审测试代码（t1、configs、sbatch、t2/t3、数据生成、py_funcs分析脚本），最后审论文代码。
- [ ] 补上坐标的联合压缩：X、Y、Z现在是三个独立的field，计划把坐标作为一个矢量一起压缩。
- [ ] （待决定）六个baseline封装都重复写了"并行遍历partition、逐element压缩、加长度前缀、打印吞吐率"，可以抽成一个公共函数，每个后端只写压缩和解压一块数据。
- [ ] （待决定）把逐字节比较新旧程序输出的回归测试脚本放进仓库，以后重构时直接用。现在它只在会话的临时目录里。

## 论文（在`overleaf_v2/`里改，`overleaf/`是投稿版本，不再修改）

- [ ] 说明Marin et al.既不保证逐点误差，实际上也不保证L2误差：它的L2误差估计只在element的Jacobian为常数（直的element）时精确。pb0的element是弯曲的，有11.4%的element超过阈值，最多超出2倍。
- [ ] `7.evaluation.tex`中"Supplying GLL coordinates changes the BR of MGARD-X's 4D layout by less than 10% on 13 of 15 fields"和"1.93--3.61×"依赖Datasets 4、5上错误的MGARD结果，重跑后更新。
- [ ] MRCZ吞吐率重测后，更新相关的图和数字。

## 清理（待决定）

- [ ] 删除数据目录`element-data/hyuan/`里pb0的6个`.bin`残留（每个7.8 MB，只有header和element map），它们是以前只解压部分field时留下的。
- [ ] 删除`build/mrcz_compress_fdwz_distribution`，它的功能已经并入正式程序的`-analyze-fdwz-tree-distributions`。
- [ ] 删除没有任何脚本使用的旧版`results/RD/pb0_fdwz_tree_prediction_error_distribution.csv`。

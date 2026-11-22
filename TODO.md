# TODO

标"待决定"的条目还没有定要不要做。

## 代码

- [ ] 审论文代码（`py_funcs/plot_*`和`overleaf_v2/`）。`third_party/phase_timer`和测试代码已经审完。
- [ ] 给压缩程序加输出目录选项，压缩文件和解压文件写到指定目录，而不是原始数据旁边。现在同一份数据上同时运行的两个作业会写同一个压缩文件（例如两个config都在pb0上测MRCZ）。asz的`output_directory`和unsz的`output_dir`做的就是这件事。
- [ ] 补上坐标的联合压缩：X、Y、Z现在是三个独立的field，计划把坐标作为一个矢量一起压缩。
- [ ] 测FDWZ改用fast Huffman后的速度，快的话删掉慢的分支（之前决定往后放）。

## 论文（在`overleaf_v2/`里改，`overleaf/`是投稿版本，不再修改）

- [ ] 说明Marin et al.既不保证逐点误差，实际上也不保证L2误差：它的L2误差估计只在element的Jacobian为常数（直的element）时精确。pb0的element是弯曲的，有11.4%的element超过阈值，最多超出2倍。

## 最后再做：和evaluation章节有关的实验

代码还可能再改，这些放到最后统一重测，避免白测。

- [ ] 把Marin（`-method Marin`）作为baseline加进实验配置，在小数据集和pb0、jicf0上测一遍。它不保证误差界，解压时会打印Warning，属于正常现象。
- [ ] 用修好的MFEM读取重跑Datasets 4、5上MGARD-X的非GLL布局，并重画small-rate-distortion图。旧代码在`-grid-assumption uniform`下把MFEM数据读乱了，现有结果是在错乱的数据上测的。去掉MGARD坐标的float舍入也会让double精度下的MGARD结果有极小变化，一起重跑。重跑后更新`7.evaluation.tex`中"Supplying GLL coordinates changes the BR of MGARD-X's 4D layout by less than 10% on 13 of 15 fields"和"1.93--3.61×"。
- [ ] 重测吞吐率并更新论文里的图和数字。MRCZ压缩去掉缓冲区清零后，单核压缩快了约32%。
- [ ] 重跑以后，按实际耗时更新各config中`slurm`的`time`。现在的时长是按以前的作业记录估计的，代码改动后可能偏长或偏短。

## 清理（待决定）

- [ ] 删除2026-09-29运行MGARD后留在数据旁边的压缩文件，是当时的清理bug留下的：`third_party/pySEMTools/examples/data`（57个，60 MB）、`third_party/flow-stability-cylinder/tutorial/base`（15个，5 MB）、`build/mfem_build/examples/ex0examples`和`ex1examples`（20个，49 MB）。
- [ ] 删除`element-data/viral-flamespeed/jicf0.f00000.MRCZ.bin`（12.96 MB，只有header和element map），和已删掉的pb0残留一样，是旧代码只解压部分field时留下的。

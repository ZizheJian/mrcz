# MRCZ：面向高阶单元数据的误差有界有损压缩

[English](README.md) | **中文**

本仓库提供两个面向高阶有限元与谱元模拟数据的误差有界有损压缩器，数据来源包括NekRS/Nek5000、MFEM和Nektar++。仓库同时包含论文所用的实验驱动程序、baseline接入代码、实验配置和绘图脚本。

此类数据由大量高阶element组成。element之间按非规则网格及拓扑关系组织，每个element内部的采样点位于Gauss--Lobatto--Legendre（GLL）节点上，形成尺寸较小但结构固定、且所有element共享的张量积网格。项目包含两个针对这种数据组织设计的压缩器：

- **FDWZ**（Fast Distance-Weighted Interpolation-Based Lossy Compressor）在每个element内按照GLL节点距离执行分层插值预测，并用多棵Huffman tree分别编码不同预测层，侧重吞吐率。
- **MRCZ**（Model-Representation-Based Compressor）将每个element变换为局部模型系数，通过逐点residual correction提供误差界限，并把不同element中对应的系数排在一起以提高无损编码效率，侧重压缩比。

## 功能特点

- 支持绝对（`ABS`）和基于值域的相对（`REL`）两种逐点误差界。
- 直接读取NekRS、MFEM和Nektar++的输出数据。
- 以partition为独立压缩单元，通过OpenMP并行，每个partition生成独立的bitstream。
- 提供命令行工具，以及可通过CMake导入的header-only C++核心。
- 以未经修改的官方API接入SZ3、SZ2、QoZ 2.0（HPEZ）、ZFP、SPERR和MGARD-X作为baseline，并支持六种候选数据布局。

## 目录结构

| 路径 | 内容 |
|---|---|
| `c_codes/` | FDWZ、MRCZ、baseline封装和命令行工具的C++源码 |
| `configs/` | JSON实验配置 |
| `py_funcs/` | 分析、汇总和绘图脚本 |
| `results/` | 实验CSV和绘图中间结果 |
| `third_party/` | baseline、模拟框架和数据读取工具的git submodule |
| `t1_start_c_code.py` | 主实验入口 |
| `generate_mfem_and_nektar_data.py` | 生成MFEM与Nektar++验证数据 |
| `run_*.sbatch` | 运行`t1_start_c_code.py`以外脚本的Slurm作业 |

## 环境要求

- Python 3、CMake、支持C++20和OpenMP的C++编译器。
- 分析与绘图脚本需要NumPy、SciPy、Matplotlib、Pillow和Plotly。
- 构建MGARD-X需要Protobuf。

## 安装

克隆项目并初始化submodule：

```bash
git clone --recurse-submodules git@github.com:ZizheJian/mrcz.git
cd mrcz
```

如果项目已经克隆：

```bash
git submodule update --init --recursive
```

创建Python环境：

```bash
python3 -m venv mrcz_env
source mrcz_env/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy scipy matplotlib pillow plotly
```

MGARD-X还需要Protobuf。在Anvil上构建前加载对应模块：

```bash
module load protobuf/3.11.4
```

实验入口会自动构建全部依赖。如果只需要手动构建：

```bash
cmake -S third_party/sperr -B build/sperr_build -DCMAKE_INSTALL_PREFIX="$PWD/install/sperr_install" -DBUILD_SHARED_LIBS=OFF
cmake --build build/sperr_build --parallel 8
cmake --install build/sperr_build

# 只有处理MFEM格式时才需要MFEM
cmake -S third_party/mfem -B build/mfem_build -DCMAKE_INSTALL_PREFIX="$PWD/install/mfem_install"
cmake --build build/mfem_build --parallel 8
cmake --install build/mfem_build

cmake -S third_party/MGARD -B build/mgard_build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/install/mgard_install" -DMGARD_ENABLE_SERIAL=ON -DMGARD_ENABLE_OPENMP=ON -DMGARD_ENABLE_CUDA=OFF -DMGARD_ENABLE_HIP=OFF -DMGARD_ENABLE_SYCL=OFF -DMGARD_ENABLE_MDR=OFF -DMGARD_ENABLE_UNSTRUCTURED=OFF -DMGARD_ENABLE_BENCHMARKS=OFF -DMGARD_ENABLE_DOCS=OFF -DBUILD_TESTING=OFF
cmake --build build/mgard_build --parallel 8
cmake --install build/mgard_build

cmake -S c_codes -B build -DCMAKE_INSTALL_PREFIX="$PWD/install"
cmake --build build --parallel 8
cmake --install build
```

安装后的命令行程序位于`install/bin/mrcz_compress`和`install/bin/mrcz_decompress`。

默认只编译NekRS格式。需要读取MFEM或Nektar++数据时，在`cmake -S c_codes`命令中加上`-DMRCZ_WITH_MFEM=ON`（需先按上面的步骤构建MFEM）或`-DMRCZ_WITH_NEKTARPP=ON`。实验驱动程序总是构建MFEM并打开这两个选项，编出来的程序能读三种格式。

## 快速上手

### 命令行工具

下面的例子使用submodule中的一个NekRS小数据，以相对误差界1e-4和8个线程，用FDWZ压缩并解压其中两个field：

```bash
install/bin/mrcz_compress -format nekrs -i third_party/pySEMTools/examples/data/mixlay0.f00001 -fields '[UX,P]' -M REL 1e-4 -method FDWZ -max-cpus 8
```

```bash
install/bin/mrcz_decompress -format nekrs -i third_party/pySEMTools/examples/data/mixlay0.f00001 -fields '[UX,P]' -M REL 1e-4 -method FDWZ -max-cpus 8
```

每个field的压缩结果写入`<前缀>_<field>.<方法>`，同时生成元数据文件`<前缀>_header.mrcz`和`<前缀>_element_map.mrcz`。给了`-elements`时，压缩程序还把压缩的element范围记在`<前缀>_element_range.mrcz`里。前缀由`-z`给出，默认是输入文件的路径，所以这些文件默认写在输入文件旁边。同时处理同一个输入的几个作业各用一个前缀。解压程序按同一个前缀找到这些文件，和`-i`给出的原始数据比较，输出压缩比、比特率、最大误差和PSNR。同时把解压的field和element写入一个与输入格式相同的解压文件，路径由`-o`给出，默认是`<前缀>.<方法>.bin`。NekRS格式中，矢量field里没有解压的分量，以及排在所选标量之前但没有解压的标量都写成0，所以任意选择field都能得到合法的文件。MFEM的GridFunction必须覆盖全部element，只解压部分element时不生成这个文件。两个程序接受相同的参数：

| 参数 | 含义 |
|---|---|
| `-format nekrs\|mfem\|nektar++` | 输入数据格式 |
| `-i PATH` | 原始数据文件。压缩时必须给，解压时用来计算误差 |
| `-mesh PATH` | 网格文件，使用MFEM格式时必须指定 |
| `-fields [F1,F2,...]` | 要处理的field，默认处理全部field |
| `-elements [begin,end)` | 要处理的连续element范围。压缩时默认压缩整个文件。解压时默认解压整个压缩范围，给出的范围必须落在压缩范围内，只解压和这个范围重叠的partition |
| `-M ABS\|REL EB` | 误差控制模式和误差值 |
| `-method NAME` | `FDWZ`、`MRCZ`、`Marin`，或带布局的baseline，例如`SZ3-4D`、`ZFP-3D-fused` |
| `-max-cpus N` | OpenMP线程数 |
| `-partition-num N` | 独立压缩的partition数量 |
| `-z PREFIX` | 各field的压缩结果和元数据文件的路径前缀，默认是`-i`给出的路径 |
| `-o PATH` | 只用于解压：解压文件的路径，默认是`<前缀>.<方法>.bin` |
| `-compute-precision auto\|double` | 只用于压缩：计算用的精度。默认的`auto`按数据本身的精度计算；`double`时float数据也转成double计算 |
| `-mgard-device serial\|openmp` | 只用于MGARD：默认的`serial`由MRCZ自己的线程同时处理各个partition，每个线程里调用MGARD的串行后端；`openmp`逐个处理partition，由MGARD的OpenMP后端使用这些线程，至少需要2个线程 |
| `-reconstructed-output PATH` | 解压时输出重建场 |

`MRCZ`和`FDWZ`使用固定配置。`-transform`、`-fdwz-huffman-tree-num`、`-analyze-fdwz-tree-distributions`等调参和分析选项只对`MRCZ-ablation`和`FDWZ-ablation`有效，完整列表见`c_codes/mrcz_core/parse_compress_args.hpp`。把这些选项传给`MRCZ`或`FDWZ`会报错。

`Marin`是Marin et al.（2016）的DLT截断压缩器，实现在子模块`third_party/marin_dlt_truncation`中。它的阈值取`abs_eb`，约束的是每个element按体积平均的L2误差，而不是单点误差，所以最大误差通常会超过`abs_eb`，这时解压程序打印警告后继续运行。NekRS文件中有坐标时，压缩开始前会先由坐标计算每个element的Jacobian，这部分时间作为离线开销单独输出。

### 实验驱动程序

`t1_start_c_code.py`读取JSON配置，默认依次做三步：

1. 编译：编译并安装依赖库（装在`install/*_install`），再把MRCZ编译到`build/`。
2. 安装：把`build/`里的MRCZ装到安装目录，不管`build/`里的程序是不是最新的。安装目录默认是`install/`。
3. 运行：用安装目录里的程序，遍历field、误差界、方法和线程数的所有组合。

```bash
python3 t1_start_c_code.py configs/all_small_datasets.json
```

`--no-build`、`--no-install`分别关掉其中一步。config总是要给的，安装目录总是从config来。没有task的config只编译和安装，`configs/install.json`是`{}`，装到`install/`：

```bash
python3 t1_start_c_code.py install
```

config顶层是object，`tasks`是task列表，只有一个task时也写成列表：

```json
{
  "tasks":[
    {
      "name": "mixlay0",
      "data_path": "third_party/pySEMTools/examples/data/mixlay0.f00001",
      "format": "nekrs",
      "field_list": ["UX", "UY", "P", "T", "S00", "S01"],
      "eb_mode": "REL",
      "eb_list": [0.01, 0.001, 0.0001, 0.00001, 0.000001],
      "method_list": ["MRCZ", "FDWZ", "SZ3-4D"],
      "max_cpus_list": [1]
    }
  ]
}
```

大数据实验需要提交成Slurm作业，这时在`slurm`里写上资源。任何config都可以用`install_dir`换一个安装目录：

```json
{
  "install_dir":"install_fig8",
  "slurm":{"partition":"shared","cpus":64,"time":"00:15:00"},
  "tasks":[ ... ]
}
```

`install_dir`的相对路径从项目根目录算起，必须在`install/`外面，因为`install/`里放着依赖库。几个config写同一个目录，就共用同一份程序。`slurm`中写分区、CPU数（必须是2的幂）和时长，计时实验需要独占节点时用`wholenode`分区。内存按CPU数分配，不单独申请。时长按以往实验的耗时估计，重新跑过以后应更新。

加`--submit`时，当前机器上什么都不做，只把去掉`--submit`的同一条命令用sbatch提交，日志写到`results/slurm/`。命令里关掉了哪几步，作业里就不做哪几步：

```bash
# 作业里编译、安装、运行
python3 t1_start_c_code.py pb0_fig8_alpha_sweep --submit
# 先在登录节点上用configs/install.json编译、安装到同一个目录install/，作业只运行。
# 之后只要不再往这个安装目录里装，重新编译也不影响这个作业
python3 t1_start_c_code.py install
python3 t1_start_c_code.py pb0_fig8_alpha_sweep --no-build --no-install --submit
# 作业开始时把build/里当时的程序装到安装目录，再运行
python3 t1_start_c_code.py pb0_fig8_alpha_sweep --no-build --submit
```

config的读取、检查和作业提交由子模块`third_party/experiment_launcher`完成。

### 作为C++库使用

外部C++项目可以通过CMake导入header-only核心：

```cmake
find_package(MRCZ CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE mrcz::mrcz)
```

公共header为：

```cpp
#include <mrcz_core/mrcz.hpp>
```

`mrcz::compress(params)`和`mrcz::decompress(params)`支持MRCZ和FDWZ。命令行程序调用的是`c_codes/mrcz_compress.hpp`和`c_codes/mrcz_decompress.hpp`中的`mrcz::compress_any_method`和`mrcz::decompress_any_method`，它们加入了各baseline，不属于安装的库。安装的库支持的格式与配置时打开的选项一致。

## 算法流程

### FDWZ

FDWZ沿用SZ的预测--量化--编码流程，但将数值依赖限制在单个element内，并使用reference-space GLL坐标构造预测顺序和插值权重。

1. 根据element shape与各维GLL坐标预先构造预测层、访问顺序、reference位置和插值权重。每个有效维度的两个端点构成初始边界，随后递归选择reference space中最接近区间中点的未编码节点。
2. 二维或三维element的4或8个角点以零为预测值直接量化。其余节点使用当前可用的重建reference执行三次、二次或一次Lagrange插值。
3. 每次预测后立即量化residual并覆盖目标值，后续预测只引用重建值，使压缩端与解压端采用相同的误差传播路径。
4. 每个partition以固定间隔均匀采样element，比较六种维度顺序，再以选中的顺序执行正式cubic预测。默认采样间隔为128，最少采样32个element。
5. 量化符号按照角点和预测层分组，最多使用五棵Huffman tree。所有Huffman metadata与payload合并到一个Zstd frame。
6. 量化符号使用32位整数。`INT32_MIN`标记无法安全表示的值，对应原始浮点值按出现顺序附加到Huffman流之后。
7. partition之间独立并通过OpenMP并行。预测stencil与GLL权重预先计算，正式预测每次批量处理四个element。

### MRCZ

MRCZ以每个element的局部变换表示作为预测模型，再单独编码逐点residual。

1. 根据element shape和各维GLL节点构造DChT（Discrete Chebyshev Transform）的一维基函数求值矩阵及逆矩阵。
2. 对每个element执行张量积正变换。所有系数使用`coeff_eb=0.05*abs_eb`量化，并立即以量化后的值覆盖原系数。
3. 对量化系数执行逆变换，将重建模型作为全部节点的预测值。原始值与预测值之间的逐点residual使用用户指定的`abs_eb`量化，从而保证误差界。
4. coefficient QB从element-major重排为mode-major，使相同变换模式在不同element间连续排列。residual QB保持element-major。
5. coefficient与residual分别建立一棵Huffman tree，两个流共同压缩为一个Zstd frame。
6. 全局mode-major重排通过最多覆盖32个element和32个mode的cache-aware tile完成。每个OpenMP线程复用partition-local coefficient与residual缓冲区。

## 数据与baseline布局

仓库submodule包含三个可直接测试的NekRS小数据：

- `third_party/pySEMTools/examples/data/mixlay0.f00001`
- `third_party/pySEMTools/examples/data/tc_channel0.f00001`
- `third_party/fld_pyutils/demos/data/test0.f00001`

论文用到的两个MFEM数据集保存在`data/mfem/ex0`和`data/mfem/ex1`。Nektar++数据集用下面的命令生成：

```bash
python3 generate_mfem_and_nektar_data.py
```

脚本下载Nektar++ cylinder教程并转换成VTU。MFEM数据集只在缺失时才用MFEM的ex0和ex1重新生成。论文中的两个大规模NekRS数据集不保存在Git仓库中，其位置通过实验JSON配置指定。

baseline通过未经修改的官方API接入。设一个partition包含`E`个element，每个element shape为`[N0,N1,N2]`，且`N=N0*N1*N2`，候选布局定义如下：

| 布局 | API调用方式 |
|---|---|
| 1D | 将整个partition作为`[E*N]`调用一次 |
| 2D | 作为`[E,N]`调用一次 |
| fused 3D | 作为`[E*N0,N1,N2]`调用一次 |
| per-element 3D | 对每个`[N0,N1,N2]` element分别调用，并保存各bitstream长度 |
| 4D | 作为`[E,N0,N1,N2]`调用一次 |
| 4D+GLL | MGARD-X的4D nonuniform-coordinate接口 |

论文中的正式大数据baseline布局为SZ3-4D、SZ2-3D-fused、QoZ-4D、ZFP-3D-fused、SPERR-2D和MGARD-X-1D。SZ2的官方API使用进程级可变状态，不能安全执行并发调用，因此不参与多核throughput实验。MGARD-X的内存需求不允许其在大规模数据上运行与其他方法相同的高核数配置，相关图中只保留实测的小核结果和理想线性扩展上界。

## 复现实验与绘图

JSON配置保存在`configs/`，实验CSV和绘图中间结果保存在`results/`。主要入口包括：

| 文件 | 用途 |
|---|---|
| `t1_start_c_code.py` | 构建并运行rate-distortion、throughput和重建实验 |
| `t2_find_three_irregular_elements.py` | 在NekRS网格中寻找三个两两共享面的非平面element，并生成用于论文几何示意图的Plotly HTML |
| `t3_test_cubic_face_prediction.py` | 比较共享面上的跨element与面内cubic预测，汇总误差和量化符号熵；由prediction-entropy Slurm脚本调用 |
| `generate_mfem_and_nektar_data.py` | 生成MFEM与Nektar++验证数据 |
| `py_funcs/summarize_rd.py` | 在共同PSNR区间汇总逐field rate-distortion结果 |
| `py_funcs/summarize_end_to_end.py` | 合并codec时间与Globus传输记录 |
| `py_funcs/plot_style.py` | 统一论文图的字体、方法顺序、配色、marker和坐标轴样式 |
| `py_funcs/rasterize_paper_figures.py` | 按最终物理尺寸将复杂源图转换为300 dpi PNG |

主要论文图可由以下命令重新生成：

```bash
python3 py_funcs/plot_fdwz_tree_ablation.py
python3 py_funcs/plot_fig8_transform_comparison.py
python3 py_funcs/plot_transform_mode_statistics.py
python3 py_funcs/plot_mrcz_reordering_ablation.py
python3 py_funcs/plot_small_rd.py
python3 py_funcs/plot_large_rd.py
python3 py_funcs/plot_combined_throughput.py
python3 py_funcs/plot_end_to_end.py
python3 py_funcs/plot_transfer_size_time.py
```

可视化图还需要重建场和ParaView切片中间文件：

```bash
python3 t1_start_c_code.py visualization_cr33_reconstruct_T --submit # 输出中有作业号
sbatch --dependency=afterok:<作业号> run_visualization_cr33_render.sbatch
```

渲染任务会在`results/visualization/cr33_panel_masters/`保存原图和七种方法的1200 dpi单子图母版，并从这些母版缩小生成300 dpi论文图。以后只调整版式时可以跳过重建和ParaView切片：

```bash
python3 py_funcs/plot_pb0_cr33_visualization.py --compose-only
```

手工流程图直接使用定稿PNG，`cross-element.pdf`可按最终单栏宽度重新生成300 dpi PNG。Matplotlib统计图和场可视化按论文宽度和8 pt字号直接生成300 dpi PNG：

```bash
python3 py_funcs/rasterize_paper_figures.py
```

论文源码是Overleaf项目的git克隆，不纳入本仓库：`overleaf/`是投稿版本，不再修改；`overleaf_v2/`是修改中的版本，画图脚本把图写进这里。在其中运行`make`可用texlive/20200406编译出`main.pdf`。最终性能数字、消融结果、实验平台和统计口径以论文为准，README不再重复维护这些内容。

## 引用

介绍FDWZ和MRCZ的论文正在审稿中，发表后将在此补充引用信息。

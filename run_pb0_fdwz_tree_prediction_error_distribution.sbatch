#!/bin/bash
#SBATCH --job-name=fdwz-tree-distribution
#SBATCH --account=cis240669
#SBATCH --partition=wholenode
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=00:05:00
#SBATCH --output=results/RD/slurm-%x-%j.out
#SBATCH --error=results/RD/slurm-%x-%j.err

# 在REL 1e-4下导出FDWZ每棵Huffman tree的QB分布和prediction-error分布（分箱宽度1e-3），后者用于论文图fdwz-tree-ablation(a)
set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
export OMP_DYNAMIC=false
export OMP_PLACES=cores
export OMP_PROC_BIND=spread
qb_csv=results/RD/pb0_fdwz_tree_qb_distribution.csv
error_csv=results/RD/pb0_fdwz_tree_prediction_error_distribution_bin1e-3.csv
# 两个CSV都以追加方式写入，先删掉旧文件
rm -f "${qb_csv}" "${error_csv}"
srun --ntasks=1 --cpus-per-task=64 --cpu-bind=cores install/bin/mrcz_compress -format nekrs -i /anvil/projects/x-cis240192/x-zjian1-in-cis240192/element-data/hyuan/pb0.f00001 -M REL 0.0001 -method FDWZ-ablation -max-cpus 64 -partition-num 64 -fields '[P]' -analyze-fdwz-tree-distributions true -fdwz-tree-qb-distribution-path "${qb_csv}" -fdwz-tree-prediction-error-distribution-path "${error_csv}"

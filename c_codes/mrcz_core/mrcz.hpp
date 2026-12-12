#pragma once

#include <string>
#include <vector>
#include <unordered_map>
#include <stdexcept>
#include <cstring>
#include <type_traits>
#include <omp.h>
#include <immintrin.h>
#include <cmath>
#include <charconv>
#include <limits>
#include <algorithm>
#include <bit>
#include <memory>
#include <numeric>
#include "huffman.hpp"
#include "fast_huffman.hpp"
#include <zstd.h>

// Nektar++格式的header里保存VTU文档。只有开启MRCZ_WITH_NEKTARPP时才包含tinyxml2，这里只需要声明
namespace tinyxml2
{
    class XMLDocument;
}

namespace mrcz
{
    using namespace std;

    class header_class
    {
        public:
            string original_header;

            uint8_t word_size;
            uint8_t nekrs_space_dimension=3;
            vector<uint32_t> file_element_shape;//文件或原库使用的维度顺序；NekRS为[lx,ly,lz]
            vector<uint32_t> c_element_shape;//当前线性数据按C row-major解释的shape；NekRS为[lz,ly,lx]
            uint32_t element_size;
            uint64_t file_element_num;
            string variables;
            uint32_t passive_scalar_num;

            char endian_mode; // '<'表示小端，'>'表示大端
            uint64_t nekrs_data_end_address=0; //NekRS文件中最后一个field的结束位置，之后是3D文件的element最小值和最大值
            bool nekrs_has_tail=false; //NekRS文件末尾有没有每个element的最小值和最大值，有的3D文件没有

            uint64_t dof_num=0; //mfem格式中gf文件内dof的总数
            shared_ptr<tinyxml2::XMLDocument> header_doc; //nektar++的VTU结构（去掉了数值），解压时把数值填回去
    };

    class partition_class
    {
        public:
            uint64_t partition_id;
            uint64_t element_num;
            uint64_t begin_index,end_index;//partition包含的element在参与压缩的element中的相对位置

            vector<unsigned char> compressed_bs;//这个partition压缩后的bitstream，各压缩方法最终输出都放在这里
    };

    template<typename T>
    vector<T> compute_GLL_nodes(uint32_t n);
    template<typename T>
    vector<T> compute_grid_nodes(uint32_t n,const string &grid_assumption);

    template<typename T> // 表示压缩时使用的类型，可能和原始数据类型不同
    class param_class
    {
        public:
            string grid_assumption="GLL"; // GLL, chebyshev, uniform
            string mgard_device="serial"; //MGARD用的后端：serial时由MRCZ的线程并行处理各partition，openmp时逐个partition交给MGARD自己的OpenMP线程
            bool if_constant_compression=true;
            bool if_measure_phase_time=false;

            // MRCZ优化开关
            string transform="DChT"; // DLT, DChT, DST, DCT
            T coeff_eb_scale=0.05;
            bool if_coefficient_transpose=true;
            bool if_tiled_coefficient_transpose=true;
            bool if_analyze_mrcz_stream_sizes=false;

            // FDWZ优化开关
            bool if_max_huffman_tree=true; //仅FDWZ-ablation读取；不写入metadata，解压时必须与压缩一致
            uint32_t fdwz_huffman_tree_num=0; //0表示沿用if_max_huffman_tree，1--5表示强制tree数量
            uint32_t fdwz_decision_huffman_tree_num=0; //0表示使用编码tree数量；消融时可固定采样决策口径
            bool fdwz_use_gll_weights=true; //仅FDWZ-ablation消融使用
            bool fdwz_use_gll_order=true; //仅FDWZ-ablation消融使用
            bool if_analyze_fdwz_tree_distributions=false; //仅FDWZ-ablation读取；开启后导出每棵tree的QB与prediction-error分布
            bool if_analyze_fdwz_prediction_locality=false; //仅FDWZ-ablation读取；比较element-local与element-index预测误差
            string fdwz_tree_qb_distribution_path="fdwz_tree_qb_distribution.csv";
            string fdwz_tree_prediction_error_distribution_path="fdwz_tree_prediction_error_distribution.csv";
            uint64_t fdwz_sample_interval=128; //抽样element的近似间隔，必须为正整数
            uint64_t fdwz_min_sample_num=32; //使用采样间隔时每个partition的最少均匀样本数

            string format;
            string data_path;
            string mesh_path;
            string eb_mode;
            T input_eb;
            unordered_map<string,T> abs_eb,rel_eb; //每个field的绝对误差和相对误差
            string compute_precision="auto"; //auto按数据本身的精度计算，double时float数据也转成double计算
            string method;
            string reconstructed_output_path;
            string compressed_prefix; //压缩文件、header、element map和element范围的路径前缀，由-z给出，没给时用data_path
            string decompressed_path; //解压文件的路径，由-o给出，没给时写到<前缀>.<方法>.bin
            bool all_fields_to_process=false;
            vector<string> all_fields_in_file;
            vector<string> fields_to_process;
            unordered_map<string,uint64_t> field_begin_address;//field中参与压缩的element在文件中的起始位置
            unordered_map<string,uint64_t> field_end_address;
            bool got_element_range=false;
            uint64_t element_begin_index=0;
            uint64_t element_end_index=0; //内部统一使用[begin,end)半开区间
            uint64_t compressed_element_begin_index=0;
            uint64_t compressed_element_end_index=0; //解压时压缩数据覆盖的element范围[begin,end)，由set_element_range设置

            header_class header;
            unordered_map<string,T> data_range_min;
            unordered_map<string,T> data_range_max;
            vector<partition_class> partitions;

            uint64_t element_num_to_process; // 实际需要压缩的element数量
            vector<T> data;
            vector<T> decompressed_data;

            int max_cpus=128;
            uint64_t partition_num=0; //0表示压缩时沿用max_cpus；解压时从bitstream读取

            // x[dim]是第dim维的节点坐标，default_init中计算，FDWZ和MRCZ都使用。
            // L和inv_L只有MRCZ使用，在MRCZ压缩和解压开始时由build_mrcz_transform计算，不计入压缩时间。inv_L[dim]的第i行是第i个基函数在各节点上的值，用于逆变换（系数到数值），L[dim]是它的逆矩阵，用于正变换
            vector<vector<T>> x;
            vector<vector<T>> L,inv_L;

            vector<T> simple_invert_matrix(vector<T>& A,uint32_t n);

            // 压缩器入口
            template<bool measure_phase_time,bool ablation>
            void compress_mrcz(string field);
            template<bool measure_phase_time,bool ablation>
            void decompress_mrcz(string field);
            template<bool measure_phase_time,bool ablation>
            void compress_fdwz(string field);
            template<bool measure_phase_time,bool ablation>
            void decompress_fdwz(string field);

            // MRCZ变换
            void forward_transform(vector<T> &temp_element1,vector<T> &temp_element2,T *element,uint32_t n0,uint32_t n1,uint32_t n2,uint32_t n12,uint32_t n012,
                vector<T> &L0,vector<T> &L1,vector<T> &L2);
            void inverse_transform(vector<T> &temp_element1,vector<T> &temp_element2,uint32_t n0,uint32_t n1,uint32_t n2,uint32_t n12,uint32_t n012,
                vector<T> &inv_L0,vector<T> &inv_L1,vector<T> &inv_L2);

            // MRCZ coefficient QB无损编解码
            template<bool ablation>
            void lossless_compress_coeff_qb(uint64_t begin_index,uint64_t end_index,int32_t *coeff_qb,unsigned char *&huffman_bs,uint32_t n012);
            template<bool ablation>
            void lossless_decompress_coeff_qb(uint64_t begin_index,uint64_t end_index,int32_t *coeff_qb,const unsigned char *&huffman_bs,uint32_t n012);

            // MRCZ量化
            void quantize_and_overwrite_array(T *data,int32_t *qb,uint32_t size,T eb,T inv_2_eb);
            void quantize_array(T *pred,T *truth,int32_t *qb,uint32_t size,double inv_2_eb);

            // 由输入误差（ABS或REL）和field的值域，计算这个field的绝对误差和相对误差
            void set_error_bounds(const string &field,T data_range)
            {
                if (eb_mode=="ABS")
                {
                    abs_eb[field]=input_eb;
                    rel_eb[field]=input_eb/data_range;
                }
                else
                {
                    rel_eb[field]=input_eb;
                    abs_eb[field]=input_eb*data_range;
                }
            }

            // MRCZ和FDWZ量化残差用的误差界，比abs_eb略小。量化和重建都用double算，用float计算时也是，重建值只在最后存成文件的精度时舍入一次，
            // 最多半个精度单位，double计算本身也有很小的舍入。把这两部分留出来，存下来的值才不超过abs_eb。
            // double舍入的余量假设|预测值-原值|不超过重建值最大绝对值的16倍
            double quantization_eb(const string &field)
            {
                double eb=abs_eb[field];
                double max_abs=max(fabs(double(data_range_min[field])),fabs(double(data_range_max[field])))+eb; // 重建值的最大绝对值
                double output_half_spacing=ldexp(1.0,ilogb(max_abs)-(header.word_size==4?24:53));
                double compute_margin=64*numeric_limits<double>::epsilon()*max_abs;
                eb-=output_half_spacing+compute_margin;
                if (eb<=0)
                    throw runtime_error("field "+field+"的误差界"+to_string(abs_eb[field])+"小于输出精度能保证的范围");
                return eb;
            }

            void default_init()
            {
                if ((!is_same<T,float>::value) and (!is_same<T,double>::value))
                    throw runtime_error("仅能以float或double类型处理数据");
                if (header.c_element_shape.size()!=3)
                    throw runtime_error("element必须是三维的。如果是二维的，应该补上一个长度为1的维度。");
                if (grid_assumption!="GLL" and grid_assumption!="chebyshev" and grid_assumption!="uniform")
                    throw runtime_error("不支持的grid assumption: "+grid_assumption);
                x.assign(3,{});
                for (int dim=0;dim<3;dim++)
                    x[dim]=compute_grid_nodes<T>(header.c_element_shape[dim],grid_assumption);
            }

            // 按transform在x上构造MRCZ的变换矩阵
            void build_mrcz_transform()
            {
                if (transform!="DLT" and transform!="DChT" and transform!="DST" and transform!="DCT")
                    throw runtime_error("不支持的transform: "+transform);
                if (transform=="DST" and grid_assumption!="uniform")
                    throw runtime_error("DST在"+grid_assumption+"网格上是奇异的");
                L.assign(3,{});
                inv_L.assign(3,{});
                T pi=acos(T(-1));
                for (int dim=0;dim<3;dim++)
                {
                    uint32_t n=header.c_element_shape[dim];
                    for (uint32_t i=0;i<n;i++)
                    {
                        if (transform=="DLT")
                        {
                            if (i==0)
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(1);
                            else if (i==1)
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(x[dim][j]);
                            else
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(((2*i-1)*x[dim][j]*inv_L[dim][(i-1)*n+j]-(i-1)*inv_L[dim][(i-2)*n+j])/i);
                        }
                        else if (transform=="DChT")
                        {
                            if (i==0)
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(1);
                            else if (i==1)
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(x[dim][j]);
                            else
                                for (uint32_t j=0;j<n;j++)
                                    inv_L[dim].push_back(2*x[dim][j]*inv_L[dim][(i-1)*n+j]-inv_L[dim][(i-2)*n+j]);
                        }
                        else if (transform=="DST")
                            for(uint32_t j=0;j<n;j++)
                                inv_L[dim].push_back((T(2)/(n+1))*sin(pi*(i+1)*(j+1)/(n+1)));
                        else if (transform=="DCT")
                            for(uint32_t j=0;j<n;j++)
                                inv_L[dim].push_back(cos(pi*i*(x[dim][j]+1)/2));
                    }
                    L[dim]=simple_invert_matrix(inv_L[dim],n);
                }
            }

            param_class(){}

            template<typename T2>
            param_class(param_class<T2> &other,string data_to_copy="")
            {
                if_constant_compression=other.if_constant_compression;
                if_measure_phase_time=other.if_measure_phase_time;
                if_coefficient_transpose=other.if_coefficient_transpose;
                if_tiled_coefficient_transpose=other.if_tiled_coefficient_transpose;
                if_analyze_mrcz_stream_sizes=other.if_analyze_mrcz_stream_sizes;
                if_max_huffman_tree=other.if_max_huffman_tree;
                fdwz_huffman_tree_num=other.fdwz_huffman_tree_num;
                fdwz_decision_huffman_tree_num=other.fdwz_decision_huffman_tree_num;
                fdwz_use_gll_weights=other.fdwz_use_gll_weights;
                fdwz_use_gll_order=other.fdwz_use_gll_order;
                if_analyze_fdwz_tree_distributions=other.if_analyze_fdwz_tree_distributions;
                if_analyze_fdwz_prediction_locality=other.if_analyze_fdwz_prediction_locality;
                fdwz_tree_qb_distribution_path=other.fdwz_tree_qb_distribution_path;
                fdwz_tree_prediction_error_distribution_path=other.fdwz_tree_prediction_error_distribution_path;
                fdwz_sample_interval=other.fdwz_sample_interval;
                fdwz_min_sample_num=other.fdwz_min_sample_num;
                grid_assumption=other.grid_assumption;
                mgard_device=other.mgard_device;
                transform=other.transform;
                
                format=other.format;
                data_path=other.data_path;
                mesh_path=other.mesh_path;
                eb_mode=other.eb_mode;
                input_eb=other.input_eb;
                compute_precision=other.compute_precision;
                for (auto pair:other.abs_eb)
                    abs_eb[pair.first]=pair.second;
                for (auto pair:other.rel_eb)
                    rel_eb[pair.first]=pair.second;
                method=other.method;
                reconstructed_output_path=other.reconstructed_output_path;
                compressed_prefix=other.compressed_prefix;
                decompressed_path=other.decompressed_path;
                all_fields_to_process=other.all_fields_to_process;
                all_fields_in_file=other.all_fields_in_file;
                fields_to_process=other.fields_to_process;
                field_begin_address=other.field_begin_address;
                field_end_address=other.field_end_address;
                got_element_range=other.got_element_range;
                element_begin_index=other.element_begin_index;
                element_end_index=other.element_end_index;
                compressed_element_begin_index=other.compressed_element_begin_index;
                compressed_element_end_index=other.compressed_element_end_index;

                header=other.header;
                for (auto pair:other.data_range_min)
                    data_range_min[pair.first]=pair.second;
                for (auto pair:other.data_range_max)
                    data_range_max[pair.first]=pair.second;
                partitions=other.partitions;

                element_num_to_process=other.element_num_to_process;
                if (data_to_copy=="data")
                    data.assign(other.data.begin(),other.data.end());
                else if (!data_to_copy.empty())
                    throw runtime_error("不支持的data_to_copy: "+data_to_copy);

                max_cpus=other.max_cpus;
                partition_num=other.partition_num;
                coeff_eb_scale=other.coeff_eb_scale;
                default_init();
            }
    };
}

#include "coefficient_lossless_compress.tpp"
#include "coefficient_lossless_decompress.tpp"
#include "mrcz_compress.tpp"
#include "mrcz_decompress.tpp"
#include "gll_nodes.tpp"
#include "quantize.tpp"
#include "io.tpp"
#include "simple_matrix_tools.tpp"
#include "compress.tpp"
#include "decompress.tpp"

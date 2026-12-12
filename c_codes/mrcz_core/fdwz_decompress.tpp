#pragma once

#include "mrcz.hpp"
#include "fdwz_common.hpp"
#include <phase_timer.hpp>

namespace mrcz
{
    enum {fdwz_zstd_decode_phase,fdwz_huffman_decode_phase,fdwz_reconstruction_phase};

    // 解压一个partition。huffman_bs指向plan id之后的Huffman数据，unpredictable原值紧跟在Huffman数据之后，到huffman_bs_end结束。
    template<typename T,typename Timer>
    void fdwz_decompress_partition(mrcz::param_class<T> &params,uint64_t partition_id,const fdwz_layout<T> &layout,const vector<fdwz_stencil<T>> &prediction_stencils,
        const vector<uint32_t> &residual_group_ids,const vector<uint32_t> &residual_group_local_ids,double abs_eb,const unsigned char *huffman_bs,const unsigned char *huffman_bs_end,Timer &timer)
    {
        auto &partition=params.partitions[partition_id];
        auto &decompressed_data=params.decompressed_data;
        uint32_t n012=layout.n012,corner_num=layout.corner_num,residual_num=layout.residual_num,huffman_tree_num=layout.huffman_tree_num;
        auto &corner_positions=layout.corner_positions;
        auto &residual_group_offsets=layout.residual_group_offsets;
        uint64_t begin_index=partition.begin_index,end_index=partition.end_index,element_num=end_index-begin_index;
        array<uint64_t,6> tree_offsets=layout.tree_offsets(element_num);
        timer.start(partition_id);
        auto partition_qb=make_unique_for_overwrite<int32_t[]>(n012*element_num);
        for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
        {
            mrcz::huffman_encoder_class<int32_t> encoder;
            encoder.load(huffman_bs);
            encoder.decode(huffman_bs,partition_qb.get()+tree_offsets[tree_id],tree_offsets[tree_id+1]-tree_offsets[tree_id]);
        }
        timer.end_phase(partition_id,fdwz_huffman_decode_phase);
        const unsigned char *unpredictable_values=huffman_bs;
        auto corner_qb_at=[&](uint64_t relative_element_id,uint32_t corner_id)->int32_t
        {
            return huffman_tree_num==1?partition_qb[relative_element_id*n012+corner_id]:partition_qb[relative_element_id*corner_num+corner_id];
        };
        auto residual_qb_at=[&](uint64_t relative_element_id,uint32_t residual_id)->int32_t
        {
            if(huffman_tree_num==1)
                return partition_qb[relative_element_id*n012+corner_num+residual_id];
            uint32_t group_id=residual_group_ids[residual_id];
            uint32_t group_size=residual_group_offsets[group_id+1]-residual_group_offsets[group_id];
            return partition_qb[tree_offsets[group_id+1]+relative_element_id*group_size+residual_group_local_ids[residual_id]];
        };
        // INT32_MIN表示unpredictable，按顺序从Huffman数据之后取出原值
        auto recover_value=[&](T prediction,int32_t qb)->T
        {
            if(qb==numeric_limits<int32_t>::min())
            {
                if(unpredictable_values+sizeof(T)>huffman_bs_end)
                    throw runtime_error("FDWZ unpredictable原值数量不足");
                T value;
                memcpy(&value,unpredictable_values,sizeof(T));
                unpredictable_values+=sizeof(T);
                return value;
            }
            return T(double(prediction)-2*abs_eb*qb); // 用double重建，只在存成T时舍入一次，和压缩时相同
        };
        for(uint64_t i=begin_index;i<end_index;i++)
        {
            uint64_t relative_element_id=i-begin_index;
            for(uint32_t corner_id=0;corner_id<corner_num;corner_id++)
            {
                uint32_t target=corner_positions[corner_id];
                decompressed_data[i*n012+target]=recover_value(0,corner_qb_at(relative_element_id,corner_id));
            }
        }
        if(huffman_tree_num==1)
        {
            for(uint64_t i=begin_index;i<end_index;i++)
            {
                T *element=decompressed_data.data()+i*n012;
                uint64_t relative_element_id=i-begin_index;
                for(uint32_t residual_id=0;residual_id<residual_num;residual_id++)
                {
                    auto &stencil=prediction_stencils[residual_id];
                    T prediction=fdwz_predict_from_stencil(element,stencil);
                    element[stencil.target]=recover_value(prediction,residual_qb_at(relative_element_id,residual_id));
                }
            }
        }
        else
        {
            constexpr uint64_t batch_size=4;
            uint64_t batch_end=begin_index+(element_num/batch_size)*batch_size;
            for(uint64_t batch_begin=begin_index;batch_begin<batch_end;batch_begin+=batch_size)
                for(uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                {
                    uint32_t group_begin=residual_group_offsets[group_id],group_size=residual_group_offsets[group_id+1]-group_begin;
                    for(uint32_t local_id=0;local_id<group_size;local_id++)
                    {
                        uint32_t residual_id=group_begin+local_id;
                        auto &stencil=prediction_stencils[residual_id];
                        #pragma GCC unroll 4
                        for(uint64_t lane=0;lane<batch_size;lane++)
                        {
                            uint64_t i=batch_begin+lane,relative_element_id=i-begin_index;
                            T *element=decompressed_data.data()+i*n012;
                            T prediction=fdwz_predict_from_stencil(element,stencil);
                            element[stencil.target]=recover_value(prediction,residual_qb_at(relative_element_id,residual_id));
                        }
                    }
                }
            for(uint64_t i=batch_end;i<end_index;i++)
            {
                T *element=decompressed_data.data()+i*n012;
                uint64_t relative_element_id=i-begin_index;
                for(uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                {
                    uint32_t group_begin=residual_group_offsets[group_id],group_size=residual_group_offsets[group_id+1]-group_begin;
                    for(uint32_t local_id=0;local_id<group_size;local_id++)
                    {
                        uint32_t residual_id=group_begin+local_id;
                        auto &stencil=prediction_stencils[residual_id];
                        T prediction=fdwz_predict_from_stencil(element,stencil);
                        element[stencil.target]=recover_value(prediction,residual_qb_at(relative_element_id,residual_id));
                    }
                }
            }
        }
        if(unpredictable_values!=huffman_bs_end)
            throw runtime_error("FDWZ unpredictable原值数量过多");
        timer.end_phase(partition_id,fdwz_reconstruction_phase);
    }

    // 执行单个field的完整FDWZ解压，并使用与压缩端相同的shape和配置重建全部预测plan。
    template<bool measure_phase_time,typename T>
    void fdwz_decompress_impl(mrcz::param_class<T> &params,string field,uint32_t huffman_tree_num,bool use_gll_weights,bool use_gll_order)
    {
        auto &header=params.header;
        auto &partitions=params.partitions;
        double abs_eb=params.quantization_eb(field); // 量化用的误差界，和压缩时相同
        params.decompressed_data.resize(partitions.back().end_index*header.element_size); // 只解压一部分partition时，输出只包含这些partition
        // 与其他backend一致，输出数组分配不计时；总解压时间包含hierarchy、plan生成、无损解压和预测重构。
        double start_time=omp_get_wtime();

        // 解压端只重建正式预测使用的六种cubic plans，linear proxy只在压缩端选择维度顺序时使用。
        auto layout=fdwz_build_layout(params.x,false,huffman_tree_num,use_gll_weights,use_gll_order);
        // 每个residual_id所在的组和组内位置，用来在按tree存放的QB中找到它
        vector<uint32_t> residual_group_ids(layout.residual_num),residual_group_local_ids(layout.residual_num);
        auto &residual_group_offsets=layout.residual_group_offsets;
        for(uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
            for (uint32_t residual_id=residual_group_offsets[group_id];residual_id<residual_group_offsets[group_id+1];residual_id++)
                residual_group_ids[residual_id]=group_id,residual_group_local_ids[residual_id]=residual_id-residual_group_offsets[group_id];

        phase_timer<measure_phase_time,3> timer({"Zstd","Huffman","QB consumption+prediction+reconstruction"},partitions.size());
        // 每个partition拥有独立bitstream和不重叠的输出范围，可以并行完成解码与重构。
        #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
        for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            auto &partition=partitions[partition_id];
            timer.start(partition_id);
            // 先用Zstd恢复Huffman payload，再读取首字节中的plan id。
            uint64_t huffman_bs_len=ZSTD_getFrameContentSize(partition.compressed_bs.data(),partition.compressed_bs.size());
            if (huffman_bs_len==ZSTD_CONTENTSIZE_ERROR or huffman_bs_len==ZSTD_CONTENTSIZE_UNKNOWN)
                throw runtime_error("FDWZ partition的Zstd数据损坏");
            vector<unsigned char> huffman_bs_vec(huffman_bs_len);
            if (ZSTD_decompress(huffman_bs_vec.data(),huffman_bs_len,partition.compressed_bs.data(),partition.compressed_bs.size())!=huffman_bs_len)
                throw runtime_error("ZSTD_decompress error in decompress()");
            timer.end_phase(partition_id,fdwz_zstd_decode_phase);
            const unsigned char *huffman_bs=huffman_bs_vec.data();
            if (huffman_bs_len<1)
                throw runtime_error("FDWZ采样配置的bitstream过短");
            uint32_t plan_id=*huffman_bs++;
            if(plan_id<fdwz_cubic_plan_id_offset or plan_id>=fdwz_cubic_plan_id_offset+layout.cubic_plans.size())
                throw runtime_error("FDWZ采样配置metadata无效");
            auto &prediction_stencils=layout.cubic_plans[plan_id-fdwz_cubic_plan_id_offset].stencils;
            fdwz_decompress_partition(params,partition_id,layout,prediction_stencils,residual_group_ids,residual_group_local_ids,abs_eb,huffman_bs,huffman_bs_vec.data()+huffman_bs_len,timer);
        }
        double end_time=omp_get_wtime();
        timer.print("FDWZ decompression");
        printf("Decompression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, decompression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),partitions.back().end_index*layout.n012*header.word_size/((end_time-start_time)*1024*1024*params.max_cpus));
    }
}

namespace mrcz
{
    // 根据正式版或消融版配置选择Huffman tree数量，并进入FDWZ解压实现。bitstream不记录tree数量，FDWZ-ablation解压时的选项必须与压缩时一致。
    template<typename T>
    template<bool measure_phase_time,bool ablation>
    void param_class<T>::decompress_fdwz(string field)
    {
        if constexpr(!ablation)
            return fdwz_decompress_impl<measure_phase_time>(*this,field,0,true,true);
        uint32_t huffman_tree_num=fdwz_huffman_tree_num>0?fdwz_huffman_tree_num:(if_max_huffman_tree?0:1);
        fdwz_decompress_impl<measure_phase_time>(*this,field,huffman_tree_num,fdwz_use_gll_weights,fdwz_use_gll_order);
    }
}

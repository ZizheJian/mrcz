#pragma once

#include <array>
#include <memory>
#include "mrcz.hpp"
#include "fdwz_common.hpp"
#include "huffman.hpp"
#include <phase_timer.hpp>
#include <fstream>
#include <iomanip>
#include <random>
#include <zstd.h>

namespace mrcz
{
    constexpr long double fdwz_prediction_error_bin_width=1e-3L;

    inline string fdwz_tree_group_name(uint32_t tree_id,uint32_t huffman_tree_num)
    {
        if(huffman_tree_num==1)
            return "all";
        return tree_id==0?"corner":(tree_id+1==huffman_tree_num?"remaining":"prediction-level-"+to_string(tree_id-1));
    }

    template<typename T>
    inline int32_t fdwz_prediction_error_bin(T error)
    {
        long double bin=floor(static_cast<long double>(error)/fdwz_prediction_error_bin_width+0.5L);
        if(!isfinite(bin) or bin<=numeric_limits<int32_t>::min() or bin>numeric_limits<int32_t>::max())
            return numeric_limits<int32_t>::min();
        return static_cast<int32_t>(bin);
    }

    // 复用候选方案评估所需的临时数组，避免每个partition连续评估6个方案时反复申请大块内存。
    template<typename T>
    struct fdwz_sampling_workspace
    {
        vector<T> original_sample,sample;
        vector<vector<int32_t>> tree_qb;
        vector<unsigned char> huffman_bs,zstd_bs;
    };

    // INT32_MIN作为unpredictable标记；量化后的QB无法放入int32时原值无损保存。
    template<bool check_qb_range,typename T>
    inline int32_t fdwz_quantize_or_save_unpredictable(T &value,T prediction,T abs_eb,T inv_2_eb,vector<T> &unpredictable)
    {
        T scaled=(prediction-value)*inv_2_eb;
        T rounded=round(scaled);
        if constexpr(!check_qb_range)
        {
            int32_t qb=static_cast<int32_t>(rounded);
            value=prediction-qb*2*abs_eb;
            return qb;
        }
        else
        {
            long double rounded_bound=static_cast<long double>(rounded);
            if(rounded_bound>=-static_cast<long double>(numeric_limits<int32_t>::max()) and rounded_bound<=static_cast<long double>(numeric_limits<int32_t>::max()))
            {
                int32_t qb=static_cast<int32_t>(rounded);
                value=prediction-qb*2*abs_eb;
                return qb;
            }
        }
        unpredictable.push_back(value);
        return numeric_limits<int32_t>::min();
    }

    // 根据field值域、ABS EB和全部候选stencil权重估计预测误差QB上界；无法证明int32安全时改为逐点检查。角点相对零量化，因此始终逐点检查。
    template<typename T>
    bool fdwz_residual_qb_range_is_safe(T data_min,T data_max,T abs_eb,const vector<fdwz_prediction_plan<T>> &plans)
    {
        long double lower=data_min,upper=data_max,range=upper-lower,max_abs=max(abs(lower),abs(upper));
        long double epsilon=numeric_limits<T>::epsilon();
        for(auto &plan:plans)
            for(auto &stencil:plan.stencils)
            {
                long double weight_sum=0,weight_abs_sum=0;
                for(uint32_t i=0;i<stencil.point_num;i++)
                    weight_sum+=stencil.weights[i],weight_abs_sum+=abs(static_cast<long double>(stencil.weights[i]));
                long double residual_bound=(range+2*abs_eb)*(weight_abs_sum+1)+max_abs*(abs(weight_sum-1)+64*epsilon*weight_abs_sum);
                long double qb_bound=residual_bound/(2*static_cast<long double>(abs_eb))+0.5L;
                if(!isfinite(qb_bound) or qb_bound>numeric_limits<int32_t>::max())
                    return false;
            }
        return true;
    }

    // 在抽样element上执行预测、量化、Huffman和Zstd，以最终字节数评价一个候选plan。
    template<typename T>
    uint64_t fdwz_sample_compressed_size(vector<T> &original_sample,uint32_t n012,const vector<uint32_t> &corner_positions,const fdwz_prediction_plan<T> &plan,
        const vector<uint32_t> &residual_group_offsets,uint32_t huffman_tree_num,T abs_eb,unsigned char configuration,fdwz_sampling_workspace<T> &workspace)
    {
        uint64_t sample_num=original_sample.size()/n012;
        uint32_t corner_num=corner_positions.size();
        uint32_t residual_num=n012-corner_num;
        T inv_2_eb=1/(2*abs_eb);
        // 预测会原地写入重构值；每个候选plan必须从完全相同的原始sample开始。
        auto &sample=workspace.sample;
        sample=original_sample;
        // 直接量化到Huffman tree需要的最终布局，避免每个候选方案再完整重排一遍QB。
        auto &tree_qb=workspace.tree_qb;
        vector<T> unpredictable;
        tree_qb.resize(huffman_tree_num);
        if (huffman_tree_num==1)
            tree_qb[0].resize(sample_num*n012);
        else
        {
            tree_qb[0].resize(sample_num*corner_num);
            for (uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                tree_qb[group_id+1].resize(sample_num*(residual_group_offsets[group_id+1]-residual_group_offsets[group_id]));
        }
        for (uint64_t sample_id=0;sample_id<sample_num;sample_id++)
        {
            T *element=sample.data()+sample_id*n012;
            int32_t *element_corner_qb=tree_qb[0].data()+sample_id*(huffman_tree_num==1?n012:corner_num);
            for (uint32_t corner_id=0;corner_id<corner_num;corner_id++)
            {
                uint32_t target=corner_positions[corner_id];
                element_corner_qb[corner_id]=fdwz_quantize_or_save_unpredictable<true>(element[target],T(0),abs_eb,inv_2_eb,unpredictable);
            }
            if (huffman_tree_num==1)
            {
                int32_t *element_residual_qb=element_corner_qb+corner_num;
                for (uint32_t residual_id=0;residual_id<residual_num;residual_id++)
                {
                    auto &stencil=plan.stencils[residual_id];
                    T prediction=fdwz_predict_from_stencil(element,stencil);
                    element_residual_qb[residual_id]=fdwz_quantize_or_save_unpredictable<true>(element[stencil.target],prediction,abs_eb,inv_2_eb,unpredictable);
                }
            }
            else
            {
                for (uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                {
                    uint32_t group_begin=residual_group_offsets[group_id],group_size=residual_group_offsets[group_id+1]-group_begin;
                    int32_t *element_group_qb=tree_qb[group_id+1].data()+sample_id*group_size;
                    for (uint32_t local_id=0;local_id<group_size;local_id++)
                    {
                        auto &stencil=plan.stencils[group_begin+local_id];
                        T prediction=fdwz_predict_from_stencil(element,stencil);
                        element_group_qb[local_id]=fdwz_quantize_or_save_unpredictable<true>(element[stencil.target],prediction,abs_eb,inv_2_eb,unpredictable);
                    }
                }
            }
        }
        // sample评分使用保守的临时空间；首字节保存当前候选plan id，让评分包含和正式bitstream相同的metadata开销。
        auto &huffman_bs_vec=workspace.huffman_bs;
        huffman_bs_vec.resize(sample_num*n012*32+4096*huffman_tree_num+sizeof(uint64_t)+1);
        unsigned char *huffman_bs=huffman_bs_vec.data();
        *huffman_bs++=configuration|fdwz_sampling_plan_id_flag;
        for (auto &values:tree_qb)
        {
            mrcz::huffman_encoder_class<int32_t> encoder;
            encoder.preprocess_encode(values.data(),values.size());
            encoder.save(huffman_bs);
            encoder.encode(values.data(),values.size(),huffman_bs);
        }
        if(!unpredictable.empty())
        {
            memcpy(huffman_bs,unpredictable.data(),unpredictable.size()*sizeof(T));
            huffman_bs+=unpredictable.size()*sizeof(T);
        }
        uint64_t huffman_bs_len=huffman_bs-huffman_bs_vec.data();
        auto &zstd_bs=workspace.zstd_bs;
        zstd_bs.resize(ZSTD_compressBound(huffman_bs_len));
        uint64_t zstd_bs_len=ZSTD_compress(zstd_bs.data(),zstd_bs.size(),huffman_bs_vec.data(),huffman_bs_len,3);
        if (ZSTD_isError(zstd_bs_len))
            throw runtime_error("ZSTD_compress error while sampling FDWZ configuration");
        return zstd_bs_len;
    }

    enum {fdwz_decision_phase,fdwz_prediction_phase,fdwz_huffman_phase,fdwz_zstd_phase};

    // 压缩一个partition，返回unpredictable值的数量。QB固定为int32，INT32_MIN标记unpredictable，原值直接保存在Huffman数据之后。
    // partition_prediction_error_bins只在统计tree分布时写入，否则可以和partition_qb相同。
    template<bool check_residual_qb_range,bool analyze_tree_distributions,typename T,typename Timer>
    uint64_t fdwz_compress_partition(mrcz::param_class<T> &params,uint64_t partition_id,const fdwz_layout<T> &layout,const vector<fdwz_stencil<T>> &prediction_stencils,
        T abs_eb,unsigned char plan_id,int32_t *partition_qb,int32_t *partition_prediction_error_bins,Timer &timer)
    {
        auto &partition=params.partitions[partition_id];
        auto &data=params.data;
        uint32_t n012=layout.n012,corner_num=layout.corner_num,residual_num=layout.residual_num,huffman_tree_num=layout.huffman_tree_num;
        auto &corner_positions=layout.corner_positions;
        auto &residual_group_offsets=layout.residual_group_offsets;
        T inv_2_eb=1/(2*abs_eb);
        uint64_t begin_index=partition.begin_index,end_index=partition.end_index,element_num=end_index-begin_index;
        array<uint64_t,6> tree_offsets=layout.tree_offsets(element_num);
        timer.start(partition_id);
        vector<T> unpredictable;
        for(uint64_t i=begin_index;i<end_index;i++)
        {
            uint64_t relative_element_id=i-begin_index;
            int32_t *element_corner_qb=partition_qb+relative_element_id*(huffman_tree_num==1?n012:corner_num);
            int32_t *element_corner_prediction_error_bins=partition_prediction_error_bins+relative_element_id*(huffman_tree_num==1?n012:corner_num);
            for(uint32_t corner_id=0;corner_id<corner_num;corner_id++)
            {
                uint32_t target=corner_positions[corner_id];
                if constexpr(analyze_tree_distributions)
                    element_corner_prediction_error_bins[corner_id]=fdwz_prediction_error_bin(data[i*n012+target]);
                element_corner_qb[corner_id]=fdwz_quantize_or_save_unpredictable<true>(data[i*n012+target],T(0),abs_eb,inv_2_eb,unpredictable);
            }
        }
        if(huffman_tree_num==1)
        {
            for(uint64_t i=begin_index;i<end_index;i++)
            {
                T *element=data.data()+i*n012;
                uint64_t relative_element_id=i-begin_index;
                int32_t *element_residual_qb=partition_qb+relative_element_id*n012+corner_num;
                int32_t *element_residual_prediction_error_bins=partition_prediction_error_bins+relative_element_id*n012+corner_num;
                for(uint32_t residual_id=0;residual_id<residual_num;residual_id++)
                {
                    auto &stencil=prediction_stencils[residual_id];
                    T prediction=fdwz_predict_from_stencil(element,stencil);
                    if constexpr(analyze_tree_distributions)
                        element_residual_prediction_error_bins[residual_id]=fdwz_prediction_error_bin(element[stencil.target]-prediction);
                    element_residual_qb[residual_id]=fdwz_quantize_or_save_unpredictable<check_residual_qb_range>(element[stencil.target],prediction,abs_eb,inv_2_eb,unpredictable);
                }
            }
        }
        else
        {
            // 每次同时预测4个element的同一个位置，让编译器把它们向量化
            constexpr uint64_t batch_size=4;
            uint64_t batch_end=begin_index+(element_num/batch_size)*batch_size;
            for(uint64_t batch_begin=begin_index;batch_begin<batch_end;batch_begin+=batch_size)
            {
                uint64_t batch_relative_element_id=batch_begin-begin_index;
                for(uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                {
                    uint32_t group_begin=residual_group_offsets[group_id],group_size=residual_group_offsets[group_id+1]-group_begin;
                    int32_t *batch_group_qb=partition_qb+tree_offsets[group_id+1]+batch_relative_element_id*group_size;
                    int32_t *batch_group_prediction_error_bins=partition_prediction_error_bins+tree_offsets[group_id+1]+batch_relative_element_id*group_size;
                    for(uint32_t local_id=0;local_id<group_size;local_id++)
                    {
                        auto &stencil=prediction_stencils[group_begin+local_id];
                        #pragma GCC unroll 4
                        for(uint64_t lane=0;lane<batch_size;lane++)
                        {
                            T *batch_element=data.data()+(batch_begin+lane)*n012;
                            T prediction=fdwz_predict_from_stencil(batch_element,stencil);
                            if constexpr(analyze_tree_distributions)
                                batch_group_prediction_error_bins[lane*group_size+local_id]=fdwz_prediction_error_bin(batch_element[stencil.target]-prediction);
                            batch_group_qb[lane*group_size+local_id]=fdwz_quantize_or_save_unpredictable<check_residual_qb_range>(batch_element[stencil.target],prediction,abs_eb,inv_2_eb,unpredictable);
                        }
                    }
                }
            }
            for(uint64_t i=batch_end;i<end_index;i++)
            {
                T *element=data.data()+i*n012;
                uint64_t relative_element_id=i-begin_index;
                for(uint32_t group_id=0;group_id+1<residual_group_offsets.size();group_id++)
                {
                    uint32_t group_begin=residual_group_offsets[group_id],group_size=residual_group_offsets[group_id+1]-group_begin;
                    int32_t *element_group_qb=partition_qb+tree_offsets[group_id+1]+relative_element_id*group_size;
                    int32_t *element_group_prediction_error_bins=partition_prediction_error_bins+tree_offsets[group_id+1]+relative_element_id*group_size;
                    for(uint32_t local_id=0;local_id<group_size;local_id++)
                    {
                        auto &stencil=prediction_stencils[group_begin+local_id];
                        T prediction=fdwz_predict_from_stencil(element,stencil);
                        if constexpr(analyze_tree_distributions)
                            element_group_prediction_error_bins[local_id]=fdwz_prediction_error_bin(element[stencil.target]-prediction);
                        element_group_qb[local_id]=fdwz_quantize_or_save_unpredictable<check_residual_qb_range>(element[stencil.target],prediction,abs_eb,inv_2_eb,unpredictable);
                    }
                }
            }
        }
        timer.end_phase(partition_id,fdwz_prediction_phase);
        uint64_t huffman_bs_capacity=n012*element_num*sizeof(int64_t)+unpredictable.size()*sizeof(T)+4096*huffman_tree_num+1;
        auto huffman_bs_buffer=make_unique_for_overwrite<unsigned char[]>(huffman_bs_capacity);
        unsigned char *huffman_bs_begin=huffman_bs_buffer.get(),*huffman_bs=huffman_bs_begin;
        *huffman_bs++=plan_id;
        timer.start(partition_id);
        for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
        {
            int32_t *tree_qb=partition_qb+tree_offsets[tree_id];
            uint64_t tree_qb_num=tree_offsets[tree_id+1]-tree_offsets[tree_id];
            mrcz::huffman_encoder_class<int32_t> encoder;
            encoder.preprocess_encode(tree_qb,tree_qb_num);
            encoder.save(huffman_bs);
            encoder.encode(tree_qb,tree_qb_num,huffman_bs);
        }
        if(!unpredictable.empty())
        {
            memcpy(huffman_bs,unpredictable.data(),unpredictable.size()*sizeof(T));
            huffman_bs+=unpredictable.size()*sizeof(T);
        }
        timer.end_phase(partition_id,fdwz_huffman_phase);
        uint64_t huffman_bs_len=huffman_bs-huffman_bs_begin;
        uint64_t max_zstd_bs_len=ZSTD_compressBound(huffman_bs_len);
        auto zstd_bs_buffer=make_unique_for_overwrite<unsigned char[]>(max_zstd_bs_len);
        uint64_t zstd_bs_len=ZSTD_compress(zstd_bs_buffer.get(),max_zstd_bs_len,huffman_bs_begin,huffman_bs_len,3);
        if (ZSTD_isError(zstd_bs_len))
            throw runtime_error(string("ZSTD_compress error in FDWZ: ")+ZSTD_getErrorName(zstd_bs_len));
        partition.compressed_bs.assign(zstd_bs_buffer.get(),zstd_bs_buffer.get()+zstd_bs_len);
        timer.end_phase(partition_id,fdwz_zstd_phase);
        return unpredictable.size();
    }

    // 导出正式量化阶段中每棵Huffman tree实际接收的QB频数；统计在压缩计时结束后执行，不改变bitstream。
    template<typename T>
    void fdwz_write_tree_qb_distribution(mrcz::param_class<T> &params,string field,uint32_t huffman_tree_num,const array<uint32_t,5> &tree_value_num,vector<unique_ptr<int32_t[]>> &partition_qb)
    {
        vector<unordered_map<int32_t,uint64_t>> distributions(huffman_tree_num);
        for(uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
        {
            uint64_t element_num=params.partitions[partition_id].element_num;
            uint64_t offset=0;
            for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
            {
                uint64_t tree_qb_num=tree_value_num[tree_id]*element_num;
                int32_t *tree_qb=partition_qb[partition_id].get()+offset;
                auto &distribution=distributions[tree_id];
                for(uint64_t qb_id=0;qb_id<tree_qb_num;qb_id++)
                    distribution[tree_qb[qb_id]]++;
                offset+=tree_qb_num;
            }
        }
        ifstream existing_file(params.fdwz_tree_qb_distribution_path,ios::binary|ios::ate);
        bool write_header=!existing_file.good() or existing_file.tellg()==0;
        existing_file.close();
        ofstream output(params.fdwz_tree_qb_distribution_path,ios::app);
        if(!output)
            throw runtime_error("无法写入FDWZ tree QB分布: "+params.fdwz_tree_qb_distribution_path);
        if(write_header)
            output<<"Field,REL EB,ABS EB,Tree ID,Group,QB,Count\n";
        output<<setprecision(17);
        for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
        {
            string group=fdwz_tree_group_name(tree_id,huffman_tree_num);
            vector<pair<int32_t,uint64_t>> sorted_distribution(distributions[tree_id].begin(),distributions[tree_id].end());
            sort(sorted_distribution.begin(),sorted_distribution.end(),[](auto &left,auto &right){return left.first<right.first;});
            for(auto &[qb,count]:sorted_distribution)
                output<<field<<','<<params.rel_eb[field]<<','<<params.abs_eb[field]<<','<<tree_id<<','<<group<<','<<qb<<','<<count<<'\n';
        }
        printf("FDWZ tree QB distribution written to %s\n",params.fdwz_tree_qb_distribution_path.c_str());
    }

    template<typename T>
    void fdwz_write_tree_prediction_error_distribution(mrcz::param_class<T> &params,string field,uint32_t huffman_tree_num,const array<uint32_t,5> &tree_value_num,vector<unique_ptr<int32_t[]>> &partition_prediction_error_bins)
    {
        vector<int32_t> minimum_bins(huffman_tree_num,numeric_limits<int32_t>::max()),maximum_bins(huffman_tree_num,numeric_limits<int32_t>::min());
        for(uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
        {
            uint64_t element_num=params.partitions[partition_id].element_num,offset=0;
            for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
            {
                uint64_t tree_value_count=tree_value_num[tree_id]*element_num;
                int32_t *tree_bins=partition_prediction_error_bins[partition_id].get()+offset;
                for(uint64_t value_id=0;value_id<tree_value_count;value_id++)
                {
                    if(tree_bins[value_id]==numeric_limits<int32_t>::min())
                        throw runtime_error("FDWZ prediction error无法用1e-3宽度的int32 bin表示");
                    minimum_bins[tree_id]=min(minimum_bins[tree_id],tree_bins[value_id]);
                    maximum_bins[tree_id]=max(maximum_bins[tree_id],tree_bins[value_id]);
                }
                offset+=tree_value_count;
            }
        }
        vector<vector<uint64_t>> distributions(huffman_tree_num);
        for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
            distributions[tree_id].resize(static_cast<uint64_t>(maximum_bins[tree_id])-minimum_bins[tree_id]+1,0);
        for(uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
        {
            uint64_t element_num=params.partitions[partition_id].element_num,offset=0;
            for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
            {
                uint64_t tree_value_count=tree_value_num[tree_id]*element_num;
                int32_t *tree_bins=partition_prediction_error_bins[partition_id].get()+offset;
                for(uint64_t value_id=0;value_id<tree_value_count;value_id++)
                    distributions[tree_id][static_cast<int64_t>(tree_bins[value_id])-minimum_bins[tree_id]]++;
                offset+=tree_value_count;
            }
        }
        ifstream existing_file(params.fdwz_tree_prediction_error_distribution_path,ios::binary|ios::ate);
        bool write_header=!existing_file.good() or existing_file.tellg()==0;
        existing_file.close();
        ofstream output(params.fdwz_tree_prediction_error_distribution_path,ios::app);
        if(!output)
            throw runtime_error("无法写入FDWZ tree prediction-error分布: "+params.fdwz_tree_prediction_error_distribution_path);
        if(write_header)
            output<<"Field,REL EB,ABS EB,Tree ID,Group,Bin ID,Bin Width,Prediction Error,Count\n";
        output<<setprecision(17);
        for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
        {
            string group=fdwz_tree_group_name(tree_id,huffman_tree_num);
            for(uint64_t distribution_id=0;distribution_id<distributions[tree_id].size();distribution_id++)
            {
                uint64_t count=distributions[tree_id][distribution_id];
                if(count==0)
                    continue;
                int64_t bin_id=static_cast<int64_t>(minimum_bins[tree_id])+distribution_id;
                long double prediction_error=bin_id*fdwz_prediction_error_bin_width;
                output<<field<<','<<params.rel_eb[field]<<','<<params.abs_eb[field]<<','<<tree_id<<','<<group<<','<<bin_id<<','<<fdwz_prediction_error_bin_width<<','<<prediction_error<<','<<count<<'\n';
            }
        }
        printf("FDWZ tree prediction-error distribution written to %s\n",params.fdwz_tree_prediction_error_distribution_path.c_str());
    }

    // 一种预测方式的误差统计。每个线程累加自己的部分，打印时合并
    struct fdwz_prediction_error_statistics
    {
        vector<double> absolute_error_sum,squared_error_sum;
        vector<uint64_t> value_num;
        vector<unordered_map<int64_t,uint64_t>> symbol_counts; // 误差按2*abs_eb量化后的符号频数，用来估计熵

        explicit fdwz_prediction_error_statistics(int thread_num)
        {
            absolute_error_sum.assign(thread_num,0);
            squared_error_sum.assign(thread_num,0);
            value_num.assign(thread_num,0);
            symbol_counts.resize(thread_num);
        }

        void print(const char *method,double field_range) const
        {
            double total_absolute_error=accumulate(absolute_error_sum.begin(),absolute_error_sum.end(),0.0);
            double total_squared_error=accumulate(squared_error_sum.begin(),squared_error_sum.end(),0.0);
            uint64_t total_value_num=accumulate(value_num.begin(),value_num.end(),uint64_t(0));
            unordered_map<int64_t,uint64_t> counts;
            for(const auto &thread_counts:symbol_counts)
                for(const auto &[symbol,count]:thread_counts)
                    counts[symbol]+=count;
            double weighted_log_sum=0;
            for(const auto &[symbol,count]:counts)
                weighted_log_sum+=double(count)*log2(double(count));
            double entropy=log2(double(total_value_num))-weighted_log_sum/double(total_value_num);
            double nrmse=sqrt(total_squared_error/total_value_num)/field_range;
            double nmae=(total_absolute_error/total_value_num)/field_range;
            printf("FDWZ prediction locality: method=%s, NRMSE=%.10e, NMAE=%.10e, entropy=%.10e bits/symbol, value num=%lu\n",method,nrmse,nmae,entropy,total_value_num);
        }
    };

    // 比较三种预测方式的误差：element内的FDWZ预测、沿element-index方向在相邻element的同一位置之间插值，以及把element顺序打乱后再沿element-index方向插值。
    // 三种方式都使用量化前的原始值，目标集合相同：全部非pivot element中的非角点。必须在压缩线程团队内、正式压缩覆盖data之前调用。
    template<typename T>
    void fdwz_analyze_prediction_locality(mrcz::param_class<T> &params,const string &field,const fdwz_layout<T> &layout,const vector<unsigned char> &selected_order_ids,
        const vector<vector<fdwz_stencil<T>>> &element_index_stencils,T abs_eb,fdwz_prediction_error_statistics &element_local,fdwz_prediction_error_statistics &element_index,fdwz_prediction_error_statistics &shuffled_element_index)
    {
        auto &partitions=params.partitions;
        auto &data=params.data;
        uint32_t n012=layout.n012;
        auto add_error=[&](fdwz_prediction_error_statistics &statistics,double error,double &absolute_error_sum,double &squared_error_sum)
        {
            statistics.symbol_counts[omp_get_thread_num()][llround(error/(2*double(abs_eb)))]++;
            absolute_error_sum+=fabs(error);
            squared_error_sum+=error*error;
        };
        auto finish_partition=[&](fdwz_prediction_error_statistics &statistics,double absolute_error_sum,double squared_error_sum,uint64_t value_num)
        {
            int thread_id=omp_get_thread_num();
            statistics.absolute_error_sum[thread_id]+=absolute_error_sum;
            statistics.squared_error_sum[thread_id]+=squared_error_sum;
            statistics.value_num[thread_id]+=value_num;
        };
        #pragma omp for schedule(static)
        for(uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            auto &partition=partitions[partition_id];
            auto &prediction_stencils=layout.cubic_plans[selected_order_ids[partition_id]].stencils;
            double absolute_error_sum=0,squared_error_sum=0;
            uint64_t value_num=0;
            for(const auto &element_stencil:element_index_stencils[partition_id])
            {
                const T *element=data.data()+(partition.begin_index+element_stencil.target)*n012;
                for(const auto &stencil:prediction_stencils)
                {
                    double prediction=0;
                    for(uint32_t reference_id=0;reference_id<stencil.point_num;reference_id++)
                        prediction+=double(stencil.weights[reference_id])*double(element[stencil.indices[reference_id]]);
                    add_error(element_local,double(element[stencil.target])-prediction,absolute_error_sum,squared_error_sum);
                    value_num++;
                }
            }
            finish_partition(element_local,absolute_error_sum,squared_error_sum,value_num);
        }
        // shuffle为true时把partition内的element顺序随机打乱，用来检验相邻element之间的相关性
        auto analyze_element_index=[&](fdwz_prediction_error_statistics &statistics,bool shuffle_elements)
        {
            #pragma omp for schedule(static)
            for(uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
            {
                auto &partition=partitions[partition_id];
                vector<uint32_t> element_ids(partition.element_num);
                iota(element_ids.begin(),element_ids.end(),uint32_t(0));
                if(shuffle_elements)
                {
                    mt19937_64 generator(0x6a09e667f3bcc909ULL+partition_id);
                    shuffle(element_ids.begin(),element_ids.end(),generator);
                }
                // 所有dimension order覆盖相同的非角点集合，因此plan 0仅用于列举element-local位置。
                auto &local_targets=layout.cubic_plans[0].stencils;
                double absolute_error_sum=0,squared_error_sum=0;
                uint64_t value_num=0;
                for(const auto &element_stencil:element_index_stencils[partition_id])
                {
                    const T *target_element=data.data()+(partition.begin_index+element_ids[element_stencil.target])*n012;
                    for(const auto &local_target:local_targets)
                    {
                        double prediction=0;
                        for(uint32_t reference_id=0;reference_id<element_stencil.point_num;reference_id++)
                        {
                            const T *reference_element=data.data()+(partition.begin_index+element_ids[element_stencil.indices[reference_id]])*n012;
                            prediction+=double(element_stencil.weights[reference_id])*double(reference_element[local_target.target]);
                        }
                        add_error(statistics,double(target_element[local_target.target])-prediction,absolute_error_sum,squared_error_sum);
                        value_num++;
                    }
                }
                finish_partition(statistics,absolute_error_sum,squared_error_sum,value_num);
            }
        };
        analyze_element_index(element_index,false);
        analyze_element_index(shuffled_element_index,true);
        #pragma omp master
        {
            double field_range=double(params.data_range_max[field])-double(params.data_range_min[field]);
            printf("FDWZ prediction locality: element-index pivot stride=%u\n",fdwz_element_index_pivot_stride);
            element_local.print("element-local",field_range);
            element_index.print("element-index",field_range);
            shuffled_element_index.print("shuffled-element-index",field_range);
        }
        #pragma omp barrier
    }

    // 执行单个field的完整FDWZ压缩；模板参数决定是否编译计时和消融统计代码。
    template<bool measure_phase_time,bool analyze_tree_distributions,bool analyze_prediction_locality,typename T>
    void fdwz_compress_impl(mrcz::param_class<T> &params,string field,uint32_t huffman_tree_num,bool use_gll_weights,bool use_gll_order)
    {
        auto &header=params.header;
        auto &partitions=params.partitions;
        auto &data=params.data;
        T abs_eb=params.abs_eb[field];
        if(params.fdwz_sample_interval==0)
            throw runtime_error("FDWZ sampling interval必须为正整数");
        // 与SZ3计时口径一致，总压缩时间包含内部工作区分配、plan生成、决策、预测量化和无损压缩。
        double start_time=omp_get_wtime();

        auto layout=fdwz_build_layout(params.x,true,huffman_tree_num,use_gll_weights,use_gll_order);
        uint32_t n012=layout.n012;
        auto all_orders=fdwz_all_dimension_orders();
        bool residual_qb_range_safe=fdwz_residual_qb_range_is_safe(params.data_range_min[field],params.data_range_max[field],abs_eb,layout.cubic_plans);
        // 采样决策可以用和正式编码不同的tree数量，用于消融实验
        uint32_t decision_huffman_tree_num=params.fdwz_decision_huffman_tree_num==0?layout.huffman_tree_num:params.fdwz_decision_huffman_tree_num;
        vector<uint32_t> decision_residual_group_offsets=fdwz_residual_group_offsets(layout.cubic_plans[0].level_offsets,layout.residual_num,decision_huffman_tree_num);
        double structure_generation_time=omp_get_wtime()-start_time;
        vector<unique_ptr<int32_t[]>> partition_qb(partitions.size());
        for(uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
            partition_qb[partition_id]=make_unique_for_overwrite<int32_t[]>(n012*partitions[partition_id].element_num);
        vector<unsigned char> selected_order_ids(partitions.size(),0);
        vector<uint64_t> sample_element_counts(partitions.size(),0);
        vector<uint64_t> unpredictable_counts(partitions.size(),0);
        vector<vector<fdwz_stencil<T>>> element_index_stencils;
        int thread_num=analyze_prediction_locality?params.max_cpus:0;
        fdwz_prediction_error_statistics element_local_statistics(thread_num),element_index_statistics(thread_num),shuffled_element_index_statistics(thread_num);
        if constexpr(analyze_prediction_locality)
            for(auto &partition:partitions)
                element_index_stencils.push_back(fdwz_generate_element_index_stencils<T>(partition.element_num));
        vector<unique_ptr<int32_t[]>> partition_prediction_error_bins(analyze_tree_distributions?partitions.size():0);
        if constexpr(analyze_tree_distributions)
            for(uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
                partition_prediction_error_bins[partition_id]=make_unique_for_overwrite<int32_t[]>(n012*partitions[partition_id].element_num);
        phase_timer<measure_phase_time,4> timer({"decision","prediction+quantization+QB placement","Huffman","Zstd"},partitions.size());
        double decision_start_time=omp_get_wtime(),decision_wall_time=0;
        // decision和正式压缩共用同一个OpenMP线程团队；两个omp for之间的barrier保证全部plan选择完成后才开始写正式bitstream。
        #pragma omp parallel num_threads(params.max_cpus)
        {
            fdwz_sampling_workspace<T> sampling_workspace;
            // 每个partition独立采样，因此可以并行为不同空间区域选择不同plan；同一线程复用全部候选评估工作区。
            #pragma omp for schedule(static)
            for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
            {
                timer.start(partition_id);
                auto &partition=partitions[partition_id];
                uint64_t element_num=partition.end_index-partition.begin_index;
                uint64_t sample_num=min<uint64_t>(element_num,max<uint64_t>(params.fdwz_min_sample_num,1+(element_num-1)/params.fdwz_sample_interval));
                sample_element_counts[partition_id]=sample_num;
                auto &original_sample=sampling_workspace.original_sample;
                original_sample.resize(sample_num*n012);
                for (uint64_t sample_id=0;sample_id<sample_num;sample_id++)
                {
                    uint64_t relative_element_id=((2*sample_id+1)*element_num)/(2*sample_num);
                    memcpy(original_sample.data()+sample_id*n012,data.data()+(partition.begin_index+relative_element_id)*n012,n012*sizeof(T));
                }
                // 在样本上用linear proxy评估6种维度顺序，选压缩后最小的
                uint32_t best_plan_id=0;
                uint64_t best_size=fdwz_sample_compressed_size(original_sample,n012,layout.corner_positions,layout.linear_plans[best_plan_id],decision_residual_group_offsets,decision_huffman_tree_num,abs_eb,best_plan_id,sampling_workspace);
                for(uint32_t plan_id=1;plan_id<6;plan_id++)
                {
                    uint64_t candidate_size=fdwz_sample_compressed_size(original_sample,n012,layout.corner_positions,layout.linear_plans[plan_id],decision_residual_group_offsets,decision_huffman_tree_num,abs_eb,plan_id,sampling_workspace);
                    if(candidate_size<best_size)
                        best_size=candidate_size,best_plan_id=plan_id;
                }
                selected_order_ids[partition_id]=best_plan_id;
                timer.end_phase(partition_id,fdwz_decision_phase);
            }
            #pragma omp master
            decision_wall_time=omp_get_wtime()-decision_start_time;
            #pragma omp barrier
            if constexpr(analyze_prediction_locality)
                fdwz_analyze_prediction_locality(params,field,layout,selected_order_ids,element_index_stencils,abs_eb,element_local_statistics,element_index_statistics,shuffled_element_index_statistics);
            // partition覆盖互不重叠的element和QB范围，因此各线程可以安全地原地覆盖data并写入各自的bitstream。
            #pragma omp for schedule(static)
            for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
            {
                timer.start(partition_id);
                uint32_t selected_order_id=selected_order_ids[partition_id];
                auto &prediction_stencils=layout.cubic_plans[selected_order_id].stencils;
                unsigned char plan_id=selected_order_id+fdwz_cubic_plan_id_offset;
                int32_t *qb=partition_qb[partition_id].get();
                int32_t *prediction_error_bins=analyze_tree_distributions?partition_prediction_error_bins[partition_id].get():qb;
                if(residual_qb_range_safe)
                    unpredictable_counts[partition_id]=fdwz_compress_partition<false,analyze_tree_distributions>(params,partition_id,layout,prediction_stencils,abs_eb,plan_id,qb,prediction_error_bins,timer);
                else
                    unpredictable_counts[partition_id]=fdwz_compress_partition<true,analyze_tree_distributions>(params,partition_id,layout,prediction_stencils,abs_eb,plan_id,qb,prediction_error_bins,timer);
            }
        }
        double end_time=omp_get_wtime();
        if constexpr(analyze_tree_distributions)
        {
            fdwz_write_tree_qb_distribution(params,field,layout.huffman_tree_num,layout.tree_value_num,partition_qb);
            fdwz_write_tree_prediction_error_distribution(params,field,layout.huffman_tree_num,layout.tree_value_num,partition_prediction_error_bins);
        }
        vector<uint64_t> configuration_counts(all_orders.size(),0);
        for(auto order_id:selected_order_ids)
            configuration_counts[order_id]++;
        printf("Sampled configurations:");
        for(uint32_t order_id=0;order_id<configuration_counts.size();order_id++)
            if(configuration_counts[order_id]>0)
                printf(" %c%c%c-cubic=%lu","XYZ"[all_orders[order_id][0]],"XYZ"[all_orders[order_id][1]],"XYZ"[all_orders[order_id][2]],configuration_counts[order_id]);
        printf("\n");
        printf("FDWZ QB width= 32 bits, unpredictable value num= %lu, residual QB range check= %s\n",accumulate(unpredictable_counts.begin(),unpredictable_counts.end(),uint64_t(0)),residual_qb_range_safe?"field":"per-value");
        uint64_t total_sample_element_num=accumulate(sample_element_counts.begin(),sample_element_counts.end(),uint64_t(0));
        printf("FDWZ sampling interval= %lu, minimum samples per partition= %lu, sampled element num= %lu\n",params.fdwz_sample_interval,params.fdwz_min_sample_num,total_sample_element_num);
        if constexpr(measure_phase_time)
        {
            // 分段时间是所有partition的CPU时间之和；Compression time则是包含并行加速后的wall time。
            printf("FDWZ prediction structure generation time= %f seconds\n",structure_generation_time);
            printf("FDWZ decision wall time= %f seconds, decision time summed over partitions= %f seconds\n",decision_wall_time,timer.total_seconds(fdwz_decision_phase));
            timer.print("FDWZ compression");
        }
        printf("Compression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, compression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),params.element_num_to_process*n012*header.word_size/((end_time-start_time)*1024*1024*params.max_cpus));
    }
}

namespace mrcz
{
    // 根据正式版或消融版配置选择Huffman tree数量，并进入FDWZ压缩实现。
    template<typename T>
    template<bool measure_phase_time,bool ablation>
    void param_class<T>::compress_fdwz(string field)
    {
        // 正式FDWZ使用自动tree数量；FDWZ-ablation才读取消融开关。
        if constexpr(!ablation)
            return fdwz_compress_impl<measure_phase_time,false,false>(*this,field,0,true,true);
        uint32_t huffman_tree_num=fdwz_huffman_tree_num>0?fdwz_huffman_tree_num:(if_max_huffman_tree?0:1);
        if(if_analyze_fdwz_tree_distributions)
        {
            if(if_analyze_fdwz_prediction_locality)
                return fdwz_compress_impl<measure_phase_time,true,true>(*this,field,huffman_tree_num,fdwz_use_gll_weights,fdwz_use_gll_order);
            return fdwz_compress_impl<measure_phase_time,true,false>(*this,field,huffman_tree_num,fdwz_use_gll_weights,fdwz_use_gll_order);
        }
        if(if_analyze_fdwz_prediction_locality)
            return fdwz_compress_impl<measure_phase_time,false,true>(*this,field,huffman_tree_num,fdwz_use_gll_weights,fdwz_use_gll_order);
        fdwz_compress_impl<measure_phase_time,false,false>(*this,field,huffman_tree_num,fdwz_use_gll_weights,fdwz_use_gll_order);
    }
}

#pragma once

#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <get_max_cpus.hpp>
#include "io.tpp"
#include "fdwz_compress.tpp"
#include "validate_params.hpp"

namespace mrcz
{
    template<typename T,typename CompressField>
    void compress_field_and_write(param_class<T> &params,const string &field,CompressField compress_field)
    {
        T data_min=params.data_range_min[field],data_max=params.data_range_max[field];
        T constant_value=midpoint(data_min,data_max);
        // 常数值存成文件的精度后，和最小值、最大值之差就是最大误差。float数据与float常数值之差在double里是精确的
        double stored_constant=params.header.word_size==4?double(float(constant_value)):double(constant_value);
        double constant_max_error=max(stored_constant-double(data_min),double(data_max)-stored_constant);
        bool use_constant_compression=params.if_constant_compression and constant_max_error<=params.abs_eb[field];
        if (use_constant_compression)
            printf("Field %s is compressed as constant: value=%.*e, max possible error=%.*e\n",field.c_str(),numeric_limits<T>::max_digits10,static_cast<double>(constant_value),numeric_limits<T>::max_digits10,static_cast<double>(constant_max_error));
        else
            compress_field(params,field);

        double compressed_bytes=0;
        string compressed_path=compressed_path_prefix(params)+"_"+field+"."+params.method;
        ofstream compressed_file(compressed_path,ios::binary);
        if (!compressed_file)
            throw runtime_error("无法创建压缩文件: "+compressed_path);

        uint8_t word_size_during_compression=sizeof(T);
        compressed_file.write(reinterpret_cast<const char*>(&word_size_during_compression),1);
        compressed_bytes+=1;
        if (use_constant_compression)
        {
            unsigned char constant_flag=1;
            compressed_file.write(reinterpret_cast<const char*>(&constant_flag),1);
            compressed_file.write(reinterpret_cast<const char*>(&constant_value),sizeof(T));
            compressed_bytes+=1+sizeof(T);
        }
        else
        {
            unsigned char constant_flag=0;
            compressed_file.write(reinterpret_cast<const char*>(&constant_flag),1);
            uint64_t partition_num=params.partitions.size();
            compressed_file.write(reinterpret_cast<const char*>(&partition_num),sizeof(partition_num));
            compressed_file.write(reinterpret_cast<const char*>(&params.data_range_min[field]),sizeof(T));
            compressed_file.write(reinterpret_cast<const char*>(&params.data_range_max[field]),sizeof(T));
            compressed_bytes+=1+sizeof(partition_num)+2*sizeof(T);
            for (auto &partition:params.partitions)
            {
                uint64_t compressed_size=partition.compressed_bs.size();
                compressed_file.write(reinterpret_cast<const char*>(&compressed_size),sizeof(compressed_size));
                compressed_bytes+=sizeof(compressed_size);
            }
            for (auto &partition:params.partitions)
            {
                compressed_file.write(reinterpret_cast<const char*>(partition.compressed_bs.data()),partition.compressed_bs.size());
                compressed_bytes+=partition.compressed_bs.size();
                partition.compressed_bs.clear();
                partition.compressed_bs.shrink_to_fit();
            }
        }
        compressed_file.close();
        double bits_per_value=compressed_bytes*8/(params.element_num_to_process*params.header.element_size);
        double compression_ratio=(8*params.header.word_size)/bits_per_value;
        printf("\033[91mBR= %f bits/value, CR= %f\n\033[0m",bits_per_value,compression_ratio);
    }

    template<typename T,typename CompressField>
    void compress_all_fields(param_class<T> &params,CompressField compress_field)
    {
        for (auto &field:params.fields_to_process)
        {
            printf("Field= %s\n",field.c_str());
            params.data.resize(params.element_num_to_process*params.header.element_size);
            read_data(params,field);

            T global_min=params.data[0];
            T global_max=params.data[0];
            #pragma omp parallel for schedule(static) num_threads(params.max_cpus) reduction(min:global_min) reduction(max:global_max)
            for (uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
            {
                auto &partition=params.partitions[partition_id];
                uint64_t begin_address=partition.begin_index*params.header.element_size;
                uint64_t end_address=partition.end_index*params.header.element_size;
                for (uint64_t i=begin_address;i<end_address;i++)
                {
                    global_min=min(global_min,params.data[i]);
                    global_max=max(global_max,params.data[i]);
                }
            }
            params.data_range_min[field]=global_min;
            params.data_range_max[field]=global_max;
            params.set_error_bounds(field,global_max-global_min);
            printf("Data range: [%f, %f], abs_eb=%e, rel_eb=%e\n",global_min,global_max,params.abs_eb[field],params.rel_eb[field]);

            // 默认按数据本身的精度计算。-compute-precision double时float数据也转成double计算
            bool use_double=is_same_v<T,double> or params.compute_precision=="double";
            printf("Compute precision= %s\n",use_double?"double":"float");
            if constexpr (is_same_v<T,float>)
                if (use_double)
                {
                    param_class<double> double_params(params,"data");
                    double_params.set_error_bounds(field,double_params.data_range_max[field]-double_params.data_range_min[field]);
                    params.data.clear();
                    params.data.shrink_to_fit();
                    compress_field_and_write(double_params,field,compress_field);
                    continue;
                }
            compress_field_and_write(params,field,compress_field);
            params.data.clear();
            params.data.shrink_to_fit();
        }
    }

    template<typename T,typename CompressField>
    void compress_file(param_class<T> &params,CompressField compress_field)
    {
        validate_common_params(params);
        if (params.data_path.empty())
            throw runtime_error("压缩时必须用-i给出原始文件");
        create_parent_directory(compressed_path_prefix(params));
        // FDWZ tree分布按field追加写入。每次运行开始时先清空，文件里只有这一次运行的各个field
        if (params.if_analyze_fdwz_tree_distributions)
            for (const string &path:{params.fdwz_tree_qb_distribution_path,params.fdwz_tree_prediction_error_distribution_path})
                if (!path.empty())
                    ofstream(path,ios::trunc);
        params.all_fields_to_process=params.fields_to_process.empty();
        read_header(params,"compress");
        validate_fields_in_file(params);
        params.default_init();
        save_header_and_element_map(params,"compress");
        save_element_range(params);
        params.max_cpus=get_max_cpus(static_cast<int>(min<uint64_t>(params.max_cpus,params.element_num_to_process)));
        if (params.partition_num==0)
            params.partition_num=params.max_cpus;
        params.partition_num=min(params.partition_num,params.element_num_to_process);

        params.partitions.resize(params.partition_num);
        for (uint64_t i=0;i<params.partition_num;i++)
        {
            auto &partition=params.partitions[i];
            partition.partition_id=i;
            partition.begin_index=(i*params.element_num_to_process)/params.partition_num;
            partition.end_index=((i+1)*params.element_num_to_process)/params.partition_num;
            partition.element_num=partition.end_index-partition.begin_index;
        }
        printf("Max CPUs= %d, partition num= %lu\n",params.max_cpus,params.partition_num);

        if (params.header.word_size==8 and is_same_v<T,float>)
        {
            param_class<double> double_params(params);
            compress_all_fields(double_params,compress_field);
        }
        else
            compress_all_fields(params,compress_field);
    }

    inline bool is_core_method(const string &method)
    {
        return method=="MRCZ" or method=="MRCZ-ablation" or method=="FDWZ" or method=="FDWZ-ablation";
    }

    // 用MRCZ或FDWZ压缩params.data中的一个field，结果放进各partition的compressed_bs
    template<typename T>
    void compress_core_field(param_class<T> &params,const string &field)
    {
        auto run=[&]<bool measure_phase_time>(bool_constant<measure_phase_time>)
        {
            if (params.method=="MRCZ")
                params.template compress_mrcz<measure_phase_time,false>(field);
            else if (params.method=="MRCZ-ablation")
                params.template compress_mrcz<measure_phase_time,true>(field);
            else if (params.method=="FDWZ")
                params.template compress_fdwz<measure_phase_time,false>(field);
            else if (params.method=="FDWZ-ablation")
                params.template compress_fdwz<measure_phase_time,true>(field);
            else
                throw runtime_error("不是MRCZ或FDWZ方法: "+params.method);
        };
        if (params.if_measure_phase_time)
            run(true_type());
        else
            run(false_type());
    }

    // 只包含MRCZ和FDWZ的压缩入口，不依赖其他压缩器。命令行程序用mrcz_compress.hpp中支持全部方法的compress_any_method
    template<typename T>
    void compress(param_class<T> &params)
    {
        if (params.method.empty())
            params.method="MRCZ";
        if (!is_core_method(params.method))
            throw runtime_error("mrcz::compress只支持MRCZ和FDWZ，其他压缩方法需要包含mrcz_compress.hpp并调用compress_any_method: "+params.method);
        validate_core_method_params(params);
        compress_file(params,[]<typename U>(param_class<U> &field_params,const string &field){compress_core_field(field_params,field);});
    }
}

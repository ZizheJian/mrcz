#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <get_max_cpus.hpp>
#include "io.tpp"
#include "fdwz_decompress.tpp"
#include "validate_params.hpp"

namespace mrcz
{
    template<typename T,typename DecompressField>
    void decompress_field_and_evaluate(param_class<T> &params,const string &field,DecompressField decompress_field)
    {
        double br=0,cr=0,max_err=0,mse=0,psnr=0;
        string compressed_path=compressed_path_prefix(params)+"_"+field+"."+params.method;
        ifstream compressed_file(compressed_path,ios::binary);
        if (!compressed_file)
            throw runtime_error("无法打开压缩文件: "+compressed_path);
        // BR和CR按整个压缩文件和压缩时的element数算，只解压一部分element时也和压缩时一样
        uint64_t compressed_element_num=params.compressed_element_end_index-params.compressed_element_begin_index;
        double compressed_value_num=static_cast<double>(compressed_element_num)*params.header.element_size;
        compressed_file.seekg(1,ios::beg);
        unsigned char constant_flag=0;
        compressed_file.read(reinterpret_cast<char*>(&constant_flag),1);
        if (constant_flag==1)
        {
            T constant_value=0;
            compressed_file.read(reinterpret_cast<char*>(&constant_value),sizeof(T));
            params.data_range_min[field]=params.data_range_max[field]=constant_value;
            params.decompressed_data.assign(params.element_num_to_process*params.header.element_size,constant_value);
            br=static_cast<double>(compressed_file.tellg())*8/compressed_value_num;
            cr=(params.header.word_size*8)/br;
        }
        else if (constant_flag==0)
        {
            uint64_t partition_num=0;
            compressed_file.read(reinterpret_cast<char*>(&partition_num),sizeof(partition_num));
            if (partition_num==0 or partition_num>compressed_element_num)
                throw runtime_error("bitstream中的partition数量无效: "+to_string(partition_num));
            if (params.partition_num!=0 and params.partition_num!=partition_num)
                throw runtime_error("命令行指定的partition数量与bitstream不一致: requested="+to_string(params.partition_num)+", stored="+to_string(partition_num));
            params.partition_num=partition_num;
            compressed_file.read(reinterpret_cast<char*>(&params.data_range_min[field]),sizeof(T));
            compressed_file.read(reinterpret_cast<char*>(&params.data_range_max[field]),sizeof(T));
            vector<uint64_t> compressed_sizes(partition_num);
            compressed_file.read(reinterpret_cast<char*>(compressed_sizes.data()),partition_num*sizeof(uint64_t));
            // 按压缩时的公式算出每个partition在压缩范围内的位置，只保留和解压范围[begin,end)重叠的partition。
            // 保留的partition从decoded_begin开始重新编号，解压出的数据从decoded_begin开始，之后再截取解压范围
            uint64_t begin=params.element_begin_index-params.compressed_element_begin_index;
            uint64_t end=params.element_end_index-params.compressed_element_begin_index;
            uint64_t decoded_begin=0,skipped_bytes=0;
            params.partitions.clear();
            for (uint64_t i=0;i<partition_num;i++)
            {
                uint64_t partition_begin=(i*compressed_element_num)/partition_num;
                uint64_t partition_end=((i+1)*compressed_element_num)/partition_num;
                if (partition_end<=begin)
                {
                    skipped_bytes+=compressed_sizes[i];
                    continue;
                }
                if (partition_begin>=end)
                    break;
                if (params.partitions.empty())
                    decoded_begin=partition_begin;
                auto &partition=params.partitions.emplace_back();
                partition.partition_id=params.partitions.size()-1;
                partition.begin_index=partition_begin-decoded_begin;
                partition.end_index=partition_end-decoded_begin;
                partition.element_num=partition.end_index-partition.begin_index;
                partition.compressed_bs.resize(compressed_sizes[i]);
            }
            compressed_file.seekg(skipped_bytes,ios::cur);
            for (auto &partition:params.partitions)
                compressed_file.read(reinterpret_cast<char*>(partition.compressed_bs.data()),partition.compressed_bs.size());
            if (!compressed_file)
                throw runtime_error("压缩文件不完整: "+compressed_path);
            br=static_cast<double>(filesystem::file_size(compressed_path))*8/compressed_value_num;
            cr=(params.header.word_size*8)/br;
            compressed_file.close();
            printf("Max CPUs= %d, partition num= %lu\n",params.max_cpus,params.partition_num);

            params.set_error_bounds(field,params.data_range_max[field]-params.data_range_min[field]);
            printf("params.method= %s\n",params.method.c_str());
            decompress_field(params,field);
            for (auto &partition:params.partitions)
            {
                partition.compressed_bs.clear();
                partition.compressed_bs.shrink_to_fit();
            }
            // 从所选partition解压出的数据里截取解压范围
            uint64_t element_size=params.header.element_size;
            auto &decompressed_data=params.decompressed_data;
            decompressed_data.erase(decompressed_data.begin(),decompressed_data.begin()+(begin-decoded_begin)*element_size);
            decompressed_data.resize(params.element_num_to_process*element_size);
        }
        else
            throw runtime_error("不支持的constant flag: "+to_string(constant_flag));

        if (writes_decompressed_file(params))
            write_data(params,field);
        else
            printf("%s，不生成解压文件\n",decompressed_file_problem(params).c_str());

        if (!params.reconstructed_output_path.empty())
        {
            string output_path=params.reconstructed_output_path;
            if (params.fields_to_process.size()>1)
                output_path+="_"+field;
            filesystem::path output_directory=filesystem::path(output_path).parent_path();
            if (!output_directory.empty())
                filesystem::create_directories(output_directory); // 输出目录不存在时先创建
            ofstream reconstructed_file(output_path,ios::binary);
            if (!reconstructed_file)
                throw runtime_error("无法创建重建字段文件: "+output_path);
            write_values(reconstructed_file,params.decompressed_data.data(),params.decompressed_data.size(),params.header.word_size);
            if (!reconstructed_file)
                throw runtime_error("写入重建字段文件失败: "+output_path);
            reconstructed_file.close();
            printf("Reconstructed field output= %s\n",output_path.c_str());
        }

        ifstream original_file(params.data_path,ios::binary);
        if (original_file)
        {
            original_file.close();
            params.data.resize(params.element_num_to_process*params.header.element_size);
            read_data(params,field);

            if (constant_flag==1)
            {
                auto range=minmax_element(params.data.begin(),params.data.end());
                params.data_range_min[field]=*range.first;
                params.data_range_max[field]=*range.second;
                params.set_error_bounds(field,*range.second-*range.first);
            }

            #pragma omp parallel for reduction(max:max_err) reduction(+:mse) schedule(static) num_threads(params.max_cpus)
            for (uint64_t i=0;i<params.data.size();i++)
            {
                T error=fabs(params.data[i]-params.decompressed_data[i]);
                max_err=max(max_err,static_cast<double>(error));
                mse+=error*error;
            }
            // 留出10%余量给浮点舍入误差，超过时打印误差最大的位置
            if (max_err>params.abs_eb[field]*1.1)
            {
                uint64_t max_err_index=0;
                for (uint64_t i=0;i<params.data.size();i++)
                    if (fabs(params.data[i]-params.decompressed_data[i])==max_err)
                    {
                        max_err_index=i;
                        break;
                    }
                printf("Warning: index=%lu, original=%.17e, decompressed=%.17e, max_err=%e, abs_eb=%e\n",
                    max_err_index,static_cast<double>(params.data[max_err_index]),
                    static_cast<double>(params.decompressed_data[max_err_index]),max_err,params.abs_eb[field]);
            }
            mse/=params.data.size();
            double data_range=params.data_range_max[field]-params.data_range_min[field];
            psnr=(mse==0) ? INFINITY : 10*log10(data_range*data_range/mse);
        }
        else
            printf("原始数据不存在，无法计算压缩质量\n");

        printf("\033[91mField= %s, abs_eb= %.15f, rel_eb= %.15f, BR= %.15f, CR= %.15f, max_err= %.15f (%f%%), MSE= %.15f, PSNR= %.15f dB\033[0m\n",
            field.c_str(),params.abs_eb[field],params.rel_eb[field],br,cr,max_err,
            params.abs_eb[field]==0 ? 0 : max_err/params.abs_eb[field]*100,mse,psnr);
        params.data.clear();
        params.decompressed_data.clear();
    }

    template<typename T,typename DecompressField>
    void decompress_all_fields(param_class<T> &params,DecompressField decompress_field)
    {
        for (auto &field:params.fields_to_process)
        {
            printf("Field= %s\n",field.c_str());
            ifstream compressed_file(compressed_path_prefix(params)+"_"+field+"."+params.method,ios::binary);
            if (!compressed_file)
                throw runtime_error("无法打开压缩文件: "+compressed_path_prefix(params)+"_"+field+"."+params.method);
            uint8_t compressed_word_size=0;
            compressed_file.read(reinterpret_cast<char*>(&compressed_word_size),1);
            if constexpr (is_same_v<T,float>)
            {
                if (compressed_word_size==8)
                {
                    param_class<double> double_params(params);
                    decompress_field_and_evaluate(double_params,field,decompress_field);
                }
                else
                    decompress_field_and_evaluate(params,field,decompress_field);
            }
            else
                decompress_field_and_evaluate(params,field,decompress_field);
        }
    }

    template<typename T,typename DecompressField>
    void decompress_file(param_class<T> &params,DecompressField decompress_field)
    {
        validate_common_params(params);
        if (params.data_path.empty() and params.compressed_prefix.empty())
            throw runtime_error("解压时必须用-z给出压缩文件的路径前缀，或者用-i给出原始文件");
        if (params.format=="mfem" and params.data_path.empty())
            throw runtime_error("MFEM格式解压时也要用-i给出原始文件，用来构造GridFunction的有限元空间");
        create_parent_directory(decompressed_file_path(params));
        if (params.method.empty())
            params.method="MRCZ";
        params.all_fields_to_process=params.fields_to_process.empty();
        read_header(params,"decompress");
        validate_fields_in_file(params);
        params.default_init();
        save_header_and_element_map(params,"decompress");
        params.max_cpus=get_max_cpus(static_cast<int>(min<uint64_t>(params.max_cpus,params.element_num_to_process)));
        if (params.header.word_size==8 and is_same_v<T,float>)
        {
            param_class<double> double_params(params);
            decompress_all_fields(double_params,decompress_field);
        }
        else
            decompress_all_fields(params,decompress_field);
    }

    // 用MRCZ或FDWZ解压一个field到params.decompressed_data
    template<typename T>
    void decompress_core_field(param_class<T> &params,const string &field)
    {
        auto run=[&]<bool measure_phase_time>(bool_constant<measure_phase_time>)
        {
            if (params.method=="MRCZ")
                params.template decompress_mrcz<measure_phase_time,false>(field);
            else if (params.method=="MRCZ-ablation")
                params.template decompress_mrcz<measure_phase_time,true>(field);
            else if (params.method=="FDWZ")
                params.template decompress_fdwz<measure_phase_time,false>(field);
            else if (params.method=="FDWZ-ablation")
                params.template decompress_fdwz<measure_phase_time,true>(field);
            else
                throw runtime_error("不是MRCZ或FDWZ方法: "+params.method);
        };
        if (params.if_measure_phase_time)
            run(true_type());
        else
            run(false_type());
    }

    // 只包含MRCZ和FDWZ的解压入口，命令行程序用mrcz_decompress.hpp中支持全部方法的decompress_any_method
    template<typename T>
    void decompress(param_class<T> &params)
    {
        if (params.method.empty())
            params.method="MRCZ";
        if (!is_core_method(params.method))
            throw runtime_error("mrcz::decompress只支持MRCZ和FDWZ，其他压缩方法需要包含mrcz_decompress.hpp并调用decompress_any_method: "+params.method);
        validate_core_method_params(params);
        decompress_file(params,[]<typename U>(param_class<U> &field_params,const string &field){decompress_core_field(field_params,field);});
    }
}

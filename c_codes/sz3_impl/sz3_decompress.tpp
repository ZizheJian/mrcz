#pragma once

#include "sz3_compress.tpp"

namespace mrcz
{
    template<typename T>
    void sz3_decompress(param_class<T> &params,string field)
    {
        auto &header=params.header;
        auto &partitions=params.partitions;
        auto &decompressed_data=params.decompressed_data;
        decompressed_data.resize(params.element_num_to_process*header.element_size);
        double start_time=omp_get_wtime();
        #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
        for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            auto &partition=partitions[partition_id];
            uint64_t begin=partition.begin_index*header.element_size;
            if (partition.compressed_bs.empty())
                throw runtime_error(params.method+" partition bitstream为空");
            if (params.method=="SZ3-3D-per-element")
            {
                size_t offset=0;
                for (uint64_t element_id=0;element_id<partition.element_num;element_id++)
                {
                    uint64_t compressed_size=read_uint64(partition.compressed_bs,offset);
                    if (compressed_size>partition.compressed_bs.size()-offset)
                        throw runtime_error(params.method+"逐element bitstream不完整");
                    SZ3::Config config;
                    T *output=decompressed_data.data()+begin+element_id*header.element_size;
                    SZ_decompress<T>(config,reinterpret_cast<const char*>(partition.compressed_bs.data()+offset),compressed_size,output);
                    SZ3::Config expected=make_sz3_api_config(params,partition,params.method);
                    if (config.dims!=expected.dims)
                        throw runtime_error(params.method+"逐element bitstream尺寸不匹配");
                    offset+=compressed_size;
                }
                if (offset!=partition.compressed_bs.size())
                    throw runtime_error(params.method+"逐element bitstream包含多余数据");
            }
            else
            {
                SZ3::Config config;
                T *output=decompressed_data.data()+begin;
                SZ_decompress<T>(config,reinterpret_cast<const char*>(partition.compressed_bs.data()),partition.compressed_bs.size(),output);
                SZ3::Config expected=make_sz3_api_config(params,partition,params.method);
                if (config.dims!=expected.dims)
                    throw runtime_error(params.method+" partition尺寸与bitstream不一致");
            }
        }
        double end_time=omp_get_wtime();
        printf("Decompression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, decompression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),params.element_num_to_process*header.element_size*header.word_size/((end_time-start_time)*1024*1024*params.max_cpus));
    }
}

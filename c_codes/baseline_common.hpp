#pragma once

#include "mrcz_core/mrcz.hpp"

// 各baseline共用的压缩和解压流程：逐partition调用后端压缩或解压一段数据，最后打印时间和吞吐率。
// per-element布局逐element调用后端，每个element的bitstream前面记录它的长度
namespace mrcz
{
    inline void append_uint64(vector<unsigned char> &output,uint64_t value)
    {
        size_t old_size=output.size();
        output.resize(old_size+sizeof(value));
        memcpy(output.data()+old_size,&value,sizeof(value));
    }

    inline uint64_t read_uint64(const vector<unsigned char> &input,size_t &offset)
    {
        if (offset+sizeof(uint64_t)>input.size())
            throw runtime_error("逐element API bitstream的长度表不完整");
        uint64_t value;
        memcpy(&value,input.data()+offset,sizeof(value));
        offset+=sizeof(value);
        return value;
    }

    // task是Compression或Decompression，cpu_num用来换算每个CPU的吞吐率。数据量按处理的partition算，解压时可能只解压了一部分partition
    template<typename T>
    void print_baseline_throughput(const param_class<T> &params,const string &field,const char *task,double seconds,int cpu_num)
    {
        string lower_task=task;
        lower_task[0]=tolower(lower_task[0]);
        printf("%s time= %f seconds\n",task,seconds);
        printf("\033[91mField= %s, %s bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),lower_task.c_str(),params.partitions.back().end_index*params.header.element_size*params.header.word_size/(seconds*1024*1024*cpu_num));
    }

    // compress_block(partition,data,output)把从data开始的一段数据压成bitstream写进output：per_element为true时这段是一个element，否则是整个partition。
    // parallel为false时串行处理partition，用于不能并发调用的后端
    template<typename T,typename CompressBlock>
    void compress_partitions(param_class<T> &params,const string &field,bool per_element,bool parallel,CompressBlock compress_block)
    {
        uint64_t element_size=params.header.element_size;
        auto compress_partition=[&](partition_class &partition)
        {
            const T *data=params.data.data()+partition.begin_index*element_size;
            partition.compressed_bs.clear();
            if (!per_element)
            {
                compress_block(partition,data,partition.compressed_bs);
                return;
            }
            vector<unsigned char> compressed;
            for (uint64_t element_id=0;element_id<partition.element_num;element_id++)
            {
                compressed.clear();
                compress_block(partition,data+element_id*element_size,compressed);
                append_uint64(partition.compressed_bs,compressed.size());
                partition.compressed_bs.insert(partition.compressed_bs.end(),compressed.begin(),compressed.end());
            }
        };
        double start_time=omp_get_wtime();
        if (parallel)
        {
            #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
            for (uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
                compress_partition(params.partitions[partition_id]);
        }
        else
            for (auto &partition:params.partitions)
                compress_partition(partition);
        print_baseline_throughput(params,field,"Compression",omp_get_wtime()-start_time,parallel?params.max_cpus:1);
    }

    // decompress_block(partition,compressed,compressed_size,output)把一段bitstream解压到output，per_element为true时一段对应一个element
    template<typename T,typename DecompressBlock>
    void decompress_partitions(param_class<T> &params,const string &field,bool per_element,bool parallel,DecompressBlock decompress_block)
    {
        uint64_t element_size=params.header.element_size;
        params.decompressed_data.resize(params.partitions.back().end_index*element_size); // 只解压一部分partition时，输出只包含这些partition
        auto decompress_partition=[&](partition_class &partition)
        {
            T *output=params.decompressed_data.data()+partition.begin_index*element_size;
            auto &bitstream=partition.compressed_bs;
            if (bitstream.empty())
                throw runtime_error(params.method+" partition bitstream为空");
            if (!per_element)
            {
                decompress_block(partition,bitstream.data(),bitstream.size(),output);
                return;
            }
            size_t offset=0;
            for (uint64_t element_id=0;element_id<partition.element_num;element_id++)
            {
                uint64_t compressed_size=read_uint64(bitstream,offset);
                if (compressed_size>bitstream.size()-offset)
                    throw runtime_error(params.method+"逐element bitstream不完整");
                decompress_block(partition,bitstream.data()+offset,compressed_size,output+element_id*element_size);
                offset+=compressed_size;
            }
            if (offset!=bitstream.size())
                throw runtime_error(params.method+"逐element bitstream包含多余数据");
        };
        double start_time=omp_get_wtime();
        if (parallel)
        {
            #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
            for (uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
                decompress_partition(params.partitions[partition_id]);
        }
        else
            for (auto &partition:params.partitions)
                decompress_partition(partition);
        print_baseline_throughput(params,field,"Decompression",omp_get_wtime()-start_time,parallel?params.max_cpus:1);
    }
}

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

    // 各partition怎样并行：
    //   partition_threads：用max_cpus个OpenMP线程同时处理不同partition，每个线程里串行调用后端；
    //   sequential：逐个处理partition，只用一个线程，用于不能并发调用的后端；
    //   backend_threads：逐个处理partition，由后端自己用max_cpus个OpenMP线程并行
    enum class partition_parallelism{partition_threads,sequential,backend_threads};

    // 按parallelism处理全部partition，计时并打印吞吐率
    template<typename T,typename ProcessPartition>
    void process_partitions(param_class<T> &params,const string &field,const char *task,partition_parallelism parallelism,ProcessPartition process_partition)
    {
        double start_time=omp_get_wtime();
        if (parallelism==partition_parallelism::partition_threads)
        {
            #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
            for (uint64_t partition_id=0;partition_id<params.partitions.size();partition_id++)
                process_partition(params.partitions[partition_id]);
        }
        else
        {
            // 后端在调用它的线程里开OpenMP并行区，线程数取这个线程的默认值
            if (parallelism==partition_parallelism::backend_threads)
                omp_set_num_threads(params.max_cpus);
            for (auto &partition:params.partitions)
                process_partition(partition);
        }
        print_baseline_throughput(params,field,task,omp_get_wtime()-start_time,parallelism==partition_parallelism::sequential?1:params.max_cpus);
    }

    // compress_block(partition,data,output)把从data开始的一段数据压成bitstream写进output：per_element为true时这段是一个element，否则是整个partition
    template<typename T,typename CompressBlock>
    void compress_partitions(param_class<T> &params,const string &field,bool per_element,partition_parallelism parallelism,CompressBlock compress_block)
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
        process_partitions(params,field,"Compression",parallelism,compress_partition);
    }

    // decompress_block(partition,compressed,compressed_size,output)把一段bitstream解压到output，per_element为true时一段对应一个element
    template<typename T,typename DecompressBlock>
    void decompress_partitions(param_class<T> &params,const string &field,bool per_element,partition_parallelism parallelism,DecompressBlock decompress_block)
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
        process_partitions(params,field,"Decompression",parallelism,decompress_partition);
    }
}

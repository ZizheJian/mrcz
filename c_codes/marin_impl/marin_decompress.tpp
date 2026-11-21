#pragma once

#include "marin_compress.tpp"

namespace mrcz
{
    template<typename T>
    void marin_decompress(param_class<T> &params,string field)
    {
        auto &header=params.header;
        auto &partitions=params.partitions;
        auto &decompressed_data=params.decompressed_data;
        uint32_t element_size=header.element_size;
        auto transform=make_marin_transform(params);
        decompressed_data.resize(params.element_num_to_process*element_size);
        double start_time=omp_get_wtime();
        #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
        for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            auto &partition=partitions[partition_id];
            vector<T> coefficients(element_size),temp(element_size);
            marin_dlt_truncation::bit_reader reader(partition.compressed_bs.data(),partition.compressed_bs.size());
            for (uint64_t element_id=partition.begin_index;element_id<partition.end_index;element_id++)
            {
                if (header.word_size==4)
                    marin_dlt_truncation::decode<float>(reader,coefficients.data(),element_size);
                else
                    marin_dlt_truncation::decode<double>(reader,coefficients.data(),element_size);
                transform.inverse(coefficients.data(),decompressed_data.data()+element_id*element_size,temp.data());
            }
            if (reader.bytes_read()!=partition.compressed_bs.size())
                throw runtime_error("Marin partition bitstream包含多余数据");
        }
        double end_time=omp_get_wtime();
        printf("Decompression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, decompression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),params.element_num_to_process*element_size*header.word_size/((end_time-start_time)*1024*1024*params.max_cpus));
    }
}

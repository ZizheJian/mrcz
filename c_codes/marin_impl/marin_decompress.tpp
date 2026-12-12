#pragma once

#include "marin_compress.tpp"

namespace mrcz
{
    template<typename T>
    void marin_decompress(param_class<T> &params,string field)
    {
        auto &header=params.header;
        uint32_t element_size=header.element_size;
        auto transform=make_marin_transform(params);
        decompress_partitions(params,field,false,partition_parallelism::partition_threads,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            vector<T> coefficients(element_size),temp(element_size);
            marin_dlt_truncation::bit_reader reader(compressed,compressed_size);
            for (uint64_t element_id=0;element_id<partition.element_num;element_id++)
            {
                if (header.word_size==4)
                    marin_dlt_truncation::decode<float>(reader,coefficients.data(),element_size);
                else
                    marin_dlt_truncation::decode<double>(reader,coefficients.data(),element_size);
                transform.inverse(coefficients.data(),output+element_id*element_size,temp.data());
            }
            if (reader.bytes_read()!=compressed_size)
                throw runtime_error("Marin partition bitstream包含多余数据");
        });
    }
}

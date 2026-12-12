#pragma once

#include "qoz_compress.tpp"

namespace mrcz
{
    template<typename T>
    void qoz_decompress(param_class<T> &params,string field)
    {
        decompress_partitions(params,field,params.method=="QoZ-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            qoz_decompress_nd(compressed,compressed_size,output);
        });
    }
}

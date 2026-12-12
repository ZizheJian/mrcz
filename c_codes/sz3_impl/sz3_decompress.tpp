#pragma once

#include "sz3_compress.tpp"

namespace mrcz
{
    template<typename T>
    void sz3_decompress(param_class<T> &params,string field)
    {
        decompress_partitions(params,field,params.method=="SZ3-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            SZ3::Config config;
            SZ_decompress<T>(config,reinterpret_cast<const char*>(compressed),compressed_size,output);
            if (config.dims!=make_sz3_api_config(params,partition,params.method).dims)
                throw runtime_error(params.method+" bitstream的尺寸与partition不一致");
        });
    }
}

#pragma once

#include "zfp_compress.tpp"

namespace mrcz
{
    template<typename T>
    void zfp_decompress_field(param_class<T> &params,partition_class &partition,string method,T *output,T abs_eb,const unsigned char *compressed,size_t compressed_size)
    {
        zfp_stream *zfp=zfp_stream_open(nullptr);
        zfp_stream_set_accuracy(zfp,abs_eb);
        bitstream *input_bs=stream_open(const_cast<unsigned char*>(compressed),compressed_size);
        zfp_stream_set_bit_stream(zfp,input_bs);
        zfp_field *zfp_data=make_zfp_api_field(params,partition,method,output);
        if (!zfp_decompress(zfp,zfp_data))
            throw runtime_error("ZFP解压失败");
        stream_close(input_bs);
        zfp_field_free(zfp_data);
        zfp_stream_close(zfp);
    }

    template<typename T>
    void zfp_decompress(param_class<T> &params,string field)
    {
        T abs_eb=params.abs_eb[field];
        decompress_partitions(params,field,params.method=="ZFP-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            zfp_decompress_field(params,partition,params.method,output,abs_eb,compressed,compressed_size);
        });
    }
}

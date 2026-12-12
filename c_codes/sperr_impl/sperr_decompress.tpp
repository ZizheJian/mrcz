#pragma once

#include "sperr_compress.tpp"

namespace mrcz
{
    template<typename T>
    void sperr_decompress_field(param_class<T> &params,partition_class &partition,string method,T *output,const unsigned char *compressed,size_t compressed_size)
    {
        auto &header=params.header;
        size_t n0=header.c_element_shape[0];
        size_t n1=header.c_element_shape[1];
        size_t n2=header.c_element_shape[2];
        int is_float=is_same<T,float>::value?1:0;
        void *decompressed=nullptr;
        int status;
        if (method=="SPERR-2D")
            status=C_API::sperr_decomp_2d(compressed,compressed_size,is_float,header.element_size,partition.element_num,&decompressed);
        else if (method=="SPERR-3D-fused" or method=="SPERR-3D-per-element")
        {
            size_t dimx=0,dimy=0,dimz=0;
            status=C_API::sperr_decomp_3d(compressed,compressed_size,is_float,1,&dimx,&dimy,&dimz,&decompressed);
            size_t expected_element_num=method=="SPERR-3D-per-element"?1:partition.element_num;
            if (status==0 and (dimx!=n2 or dimy!=n1 or dimz!=expected_element_num*n0))
                throw runtime_error(params.method+" bitstream尺寸不匹配");
        }
        else
            throw runtime_error("未知的SPERR布局: "+method);
        if (status!=0)
            throw runtime_error("SPERR解压失败，状态码="+to_string(status));
        size_t value_num=method=="SPERR-3D-per-element"?header.element_size:partition.element_num*header.element_size;
        memcpy(output,decompressed,value_num*sizeof(T));
        free(decompressed);
    }

    template<typename T>
    void sperr_decompress(param_class<T> &params,string field)
    {
        decompress_partitions(params,field,params.method=="SPERR-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            sperr_decompress_field(params,partition,params.method,output,compressed,compressed_size);
        });
    }
}

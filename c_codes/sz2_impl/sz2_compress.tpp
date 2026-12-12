#pragma once

#include "../baseline_common.hpp"
#include "sz.h"

namespace mrcz
{
    struct sz2_api_dims
    {
        size_t r5=0,r4=0,r3=0,r2=0,r1=0;
    };

    template<typename T>
    sz2_api_dims make_sz2_api_dims(param_class<T> &params,partition_class &partition,string method)
    {
        auto &header=params.header;
        size_t n0=header.c_element_shape[0];
        size_t n1=header.c_element_shape[1];
        size_t n2=header.c_element_shape[2];
        if (method=="SZ2-1D")
            return {.r1=partition.element_num*header.element_size};
        if (method=="SZ2-2D")
            return {.r2=partition.element_num,.r1=header.element_size};
        if (method=="SZ2-3D-fused")
            return {.r3=partition.element_num*n0,.r2=n1,.r1=n2};
        if (method=="SZ2-4D")
            return {.r4=partition.element_num,.r3=n0,.r2=n1,.r1=n2};
        if (method=="SZ2-3D-per-element")
            return {.r3=n0,.r2=n1,.r1=n2};
        throw runtime_error("未知的SZ2布局: "+method);
    }

    template<typename T>
    vector<unsigned char> sz2_compress_field(param_class<T> &params,partition_class &partition,string method,const T *data,T abs_eb)
    {
        sz2_api_dims dims=make_sz2_api_dims(params,partition,method);
        size_t compressed_size=0;
        int data_type=is_same<T,float>::value?SZ_FLOAT:SZ_DOUBLE;
        unsigned char *compressed=SZ_compress_args(data_type,const_cast<T*>(data),&compressed_size,ABS,abs_eb,0,0,dims.r5,dims.r4,dims.r3,dims.r2,dims.r1);
        if (compressed==nullptr)
            throw runtime_error("SZ2压缩失败");
        vector<unsigned char> output(compressed,compressed+compressed_size);
        free(compressed);
        return output;
    }

    template<typename T>
    void sz2_compress(param_class<T> &params,string field)
    {
        T abs_eb=params.abs_eb[field];
        if (SZ_Init(nullptr)!=SZ_SCES)
            throw runtime_error("SZ2初始化失败");
        // SZ2官方API在一次进程内共享全局状态，并发压缩多个partition会产生损坏的bitstream，所以串行处理partition
        compress_partitions(params,field,params.method=="SZ2-3D-per-element",partition_parallelism::sequential,[&](partition_class &partition,const T *data,vector<unsigned char> &output)
        {
            output=sz2_compress_field(params,partition,params.method,data,abs_eb);
        });
        SZ_Finalize();
    }
}

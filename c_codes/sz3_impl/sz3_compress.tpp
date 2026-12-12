#pragma once

#include "../baseline_common.hpp"
#include "SZ3/api/sz.hpp"

namespace mrcz
{
    template<typename T>
    SZ3::Config make_sz3_api_config(param_class<T> &params,partition_class &partition,string method)
    {
        auto &header=params.header;
        uint64_t n0=header.c_element_shape[0];
        uint64_t n1=header.c_element_shape[1];
        uint64_t n2=header.c_element_shape[2];
        if (method=="SZ3-1D")
            return SZ3::Config(partition.element_num*header.element_size);
        if (method=="SZ3-2D")
            return SZ3::Config(partition.element_num,header.element_size);
        if (method=="SZ3-3D-fused")
            return SZ3::Config(partition.element_num*n0,n1,n2);
        if (method=="SZ3-4D")
            return SZ3::Config(partition.element_num,n0,n1,n2);
        if (method=="SZ3-3D-per-element")
            return SZ3::Config(n0,n1,n2);
        throw runtime_error("未知的SZ3布局: "+method);
    }

    template<typename T>
    void sz3_compress(param_class<T> &params,string field)
    {
        T abs_eb=params.abs_eb[field];
        compress_partitions(params,field,params.method=="SZ3-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const T *data,vector<unsigned char> &output)
        {
            SZ3::Config config=make_sz3_api_config(params,partition,params.method);
            config.errorBoundMode=SZ3::EB_ABS;
            config.absErrorBound=abs_eb;
            size_t compressed_size=0;
            char *compressed_data=SZ_compress<T>(config,data,compressed_size);
            output.assign(compressed_data,compressed_data+compressed_size);
            delete[] compressed_data;
        });
    }
}

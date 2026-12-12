#pragma once

#include "../baseline_common.hpp"
#include "../third_party/sperr/include/SPERR_C_API.h"

namespace mrcz
{
    template<typename T>
    vector<unsigned char> sperr_compress_field(param_class<T> &params,partition_class &partition,string method,const T *data,T abs_eb)
    {
        auto &header=params.header;
        size_t n0=header.c_element_shape[0];
        size_t n1=header.c_element_shape[1];
        size_t n2=header.c_element_shape[2];
        int is_float=is_same<T,float>::value?1:0;
        void *compressed=nullptr;
        size_t compressed_size=0;
        int status;
        if (method=="SPERR-2D")
            status=C_API::sperr_comp_2d(data,is_float,header.element_size,partition.element_num,3,abs_eb,0,&compressed,&compressed_size);
        else if (method=="SPERR-3D-fused" or method=="SPERR-3D-per-element")
        {
            size_t element_num=method=="SPERR-3D-per-element"?1:partition.element_num;
            status=C_API::sperr_comp_3d(data,is_float,n2,n1,element_num*n0,n2,n1,n0,3,abs_eb,1,&compressed,&compressed_size);
        }
        else
            throw runtime_error("未知的SPERR布局: "+method);
        if (status!=0)
            throw runtime_error("SPERR压缩失败，状态码="+to_string(status));
        vector<unsigned char> output(reinterpret_cast<unsigned char*>(compressed),reinterpret_cast<unsigned char*>(compressed)+compressed_size);
        free(compressed);
        return output;
    }

    template<typename T>
    void sperr_compress(param_class<T> &params,string field)
    {
        T abs_eb=params.abs_eb[field];
        compress_partitions(params,field,params.method=="SPERR-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const T *data,vector<unsigned char> &output)
        {
            output=sperr_compress_field(params,partition,params.method,data,abs_eb);
        });
    }
}

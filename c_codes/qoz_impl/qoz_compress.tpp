#pragma once

#include "../baseline_common.hpp"
#include "qoz_bridge.hpp"

namespace mrcz
{
    template<typename T>
    vector<size_t> make_qoz_api_dims(param_class<T> &params,partition_class &partition,string method)
    {
        auto &header=params.header;
        size_t n0=header.c_element_shape[0];
        size_t n1=header.c_element_shape[1];
        size_t n2=header.c_element_shape[2];
        vector<size_t> dims;
        if (method=="QoZ-1D")
            dims={partition.element_num*header.element_size};
        else if (method=="QoZ-2D")
            dims={partition.element_num,header.element_size};
        else if (method=="QoZ-3D-fused")
            dims={partition.element_num*n0,n1,n2};
        else if (method=="QoZ-4D")
            dims={partition.element_num,n0,n1,n2};
        else if (method=="QoZ-3D-per-element")
            dims={n0,n1,n2};
        else
            throw runtime_error("未知的QoZ布局: "+method);
        dims.erase(remove(dims.begin(),dims.end(),1),dims.end());
        if (dims.empty())
            dims.push_back(1);
        return dims;
    }

    template<typename T>
    void qoz_compress(param_class<T> &params,string field)
    {
        T abs_eb=params.abs_eb[field];
        compress_partitions(params,field,params.method=="QoZ-3D-per-element",partition_parallelism::partition_threads,[&](partition_class &partition,const T *data,vector<unsigned char> &output)
        {
            qoz_compress_nd(data,make_qoz_api_dims(params,partition,params.method),abs_eb,output);
        });
    }
}

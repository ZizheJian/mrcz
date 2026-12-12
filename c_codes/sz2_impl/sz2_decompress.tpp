#pragma once

#include "sz2_compress.tpp"

namespace mrcz
{
    template<typename T>
    void sz2_decompress_field(param_class<T> &params,partition_class &partition,string method,T *output,const unsigned char *compressed,size_t compressed_size)
    {
        sz2_api_dims dims=make_sz2_api_dims(params,partition,method);
        int data_type=is_same<T,float>::value?SZ_FLOAT:SZ_DOUBLE;
        void *decompressed=SZ_decompress(data_type,const_cast<unsigned char*>(compressed),compressed_size,dims.r5,dims.r4,dims.r3,dims.r2,dims.r1);
        if (decompressed==nullptr)
            throw runtime_error("SZ2解压失败");
        size_t value_num=method=="SZ2-3D-per-element"?params.header.element_size:partition.element_num*params.header.element_size;
        memcpy(output,decompressed,value_num*sizeof(T));
        free(decompressed);
    }

    template<typename T>
    void sz2_decompress(param_class<T> &params,string field)
    {
        if (SZ_Init(nullptr)!=SZ_SCES)
            throw runtime_error("SZ2初始化失败");
        // SZ2官方threadsafe解压入口仍直接调用共享全局状态的普通API，因此必须串行处理partition
        decompress_partitions(params,field,params.method=="SZ2-3D-per-element",partition_parallelism::sequential,[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            sz2_decompress_field(params,partition,params.method,output,compressed,compressed_size);
        });
        SZ_Finalize();
    }
}

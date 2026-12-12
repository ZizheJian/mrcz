#pragma once

#include "mgard_compress.tpp"

namespace mrcz
{
    template<typename T>
    void mgard_decompress_array(const unsigned char *compressed,size_t compressed_size,T *output,const vector<mgard_x::SIZE> &expected_shape,const string &device)
    {
        void *output_ptr=output;
        vector<mgard_x::SIZE> shape;
        mgard_x::data_type dtype;
        auto status=mgard_x::decompress(compressed,compressed_size,output_ptr,shape,dtype,make_mgard_config(device),true);
        if(status!=mgard_x::compress_status_type::Success)
            throw runtime_error("MGARD解压失败，状态码="+to_string(static_cast<int>(status)));
        auto expected_dtype=is_same_v<T,float>?mgard_x::data_type::Float:mgard_x::data_type::Double;
        if(output_ptr!=output or shape!=expected_shape or dtype!=expected_dtype)
            throw runtime_error("MGARD解压结果的地址、尺寸或数据类型不匹配");
    }

    template<typename T>
    void mgard_decompress(param_class<T> &params,string field)
    {
        decompress_partitions(params,field,mgard_is_per_element(params.method),mgard_parallelism(params),[&](partition_class &partition,const unsigned char *compressed,size_t compressed_size,T *output)
        {
            mgard_decompress_array(compressed,compressed_size,output,make_mgard_api_grid(params,partition,params.method).shape,params.mgard_device);
        });
    }
}

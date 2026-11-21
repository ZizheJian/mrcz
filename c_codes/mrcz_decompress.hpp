#pragma once

#include "mrcz_compress.hpp"
#include "sz2_impl/sz2_decompress.tpp"
#include "sz3_impl/sz3_decompress.tpp"
#include "qoz_impl/qoz_decompress.tpp"
#include "zfp_impl/zfp_decompress.tpp"
#include "sperr_impl/sperr_decompress.tpp"
#include "mgard_impl/mgard_decompress.tpp"
#include "marin_impl/marin_decompress.tpp"

namespace mrcz
{
    // 按params.method选择压缩器，解压一个field到params.decompressed_data
    template<typename T>
    void decompress_field_with_method(param_class<T> &params,const string &field)
    {
        string compressor=method_compressor(params.method);
        if (is_core_method(compressor))
            decompress_core_field(params,field);
        else if (compressor=="SZ2")
            sz2_decompress(params,field);
        else if (compressor=="SZ3")
            sz3_decompress(params,field);
        else if (compressor=="QoZ")
            qoz_decompress(params,field);
        else if (compressor=="ZFP")
            zfp_decompress(params,field);
        else if (compressor=="SPERR")
            sperr_decompress(params,field);
        else if (compressor=="MGARD")
            mgard_decompress(params,field);
        else if (compressor=="Marin")
            marin_decompress(params,field);
    }

    // 支持全部压缩方法的解压入口
    template<typename T>
    void decompress_any_method(param_class<T> &params)
    {
        if (params.method.empty())
            params.method="MRCZ";
        method_compressor(params.method);
        validate_core_method_params(params);
        decompress_file(params,[]<typename U>(param_class<U> &field_params,const string &field){decompress_field_with_method(field_params,field);});
    }
}

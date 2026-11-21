#pragma once

#include "mrcz_core/mrcz.hpp"
#include "sz2_impl/sz2_compress.tpp"
#include "sz3_impl/sz3_compress.tpp"
#include "qoz_impl/qoz_compress.tpp"
#include "zfp_impl/zfp_compress.tpp"
#include "sperr_impl/sperr_compress.tpp"
#include "mgard_impl/mgard_compress.tpp"
#include "marin_impl/marin_compress.tpp"

namespace mrcz
{
    // 方法名是压缩器名，或者"压缩器名-数据布局"，例如SZ3-3D-fused表示用SZ3把每个partition当作一个三维数组压缩。
    // 返回方法名中的压缩器名，方法名不合法时报错。新增压缩器或布局时只需要改这张表和下面的分派
    inline string method_compressor(const string &method)
    {
        static const vector<string> layouts={"1D","2D","3D-fused","3D-per-element","4D"};
        static const vector<pair<string,vector<string>>> compressor_layouts={
            {"MRCZ",{""}},{"MRCZ-ablation",{""}},{"FDWZ",{""}},{"FDWZ-ablation",{""}},{"Marin",{""}},
            {"SZ2",layouts},{"SZ3",layouts},{"QoZ",layouts},{"ZFP",layouts},
            {"SPERR",{"2D","3D-fused","3D-per-element"}},
            {"MGARD",{"1D","2D","3D-fused","3D-per-element","4D","3D-per-element-GLL","4D-GLL"}}};
        for (auto &[compressor,compressor_layout_list]:compressor_layouts)
            for (auto &layout:compressor_layout_list)
                if (method==(layout.empty()?compressor:compressor+"-"+layout))
                    return compressor;
        throw runtime_error("未知的压缩方法: "+method);
    }

    // 按params.method选择压缩器，压缩params.data中的一个field，结果放进各partition的compressed_bs
    template<typename T>
    void compress_field_with_method(param_class<T> &params,const string &field)
    {
        string compressor=method_compressor(params.method);
        if (is_core_method(compressor))
            compress_core_field(params,field);
        else if (compressor=="SZ2")
            sz2_compress(params,field);
        else if (compressor=="SZ3")
            sz3_compress(params,field);
        else if (compressor=="QoZ")
            qoz_compress(params,field);
        else if (compressor=="ZFP")
            zfp_compress(params,field);
        else if (compressor=="SPERR")
            sperr_compress(params,field);
        else if (compressor=="MGARD")
            mgard_compress(params,field);
        else if (compressor=="Marin")
            marin_compress(params,field);
    }

    // 支持全部压缩方法的压缩入口
    template<typename T>
    void compress_any_method(param_class<T> &params)
    {
        if (params.method.empty())
            params.method="MRCZ";
        method_compressor(params.method);
        validate_core_method_params(params);
        compress_file(params,[]<typename U>(param_class<U> &field_params,const string &field){compress_field_with_method(field_params,field);});
    }
}

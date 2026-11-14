#pragma once

#include <algorithm>
#include <stdexcept>

#include "mrcz.hpp"

namespace mrcz
{
    template<typename T>
    void validate_common_params(param_class<T> &params)
    {
        if (params.format!="nekrs" and params.format!="mfem" and params.format!="nektar++")
            throw runtime_error("必须指定数据格式，目前支持: nekrs, mfem, nektar++");
        if (params.data_path.empty())
            throw runtime_error("必须指定数据路径");
        if (params.format=="mfem" and params.mesh_path.empty())
            throw runtime_error("使用mfem格式时必须指定网格文件路径");
        if (params.eb_mode!="ABS" and params.eb_mode!="REL")
            throw runtime_error("误差控制模式必须是ABS或REL");
        if (params.input_eb<=0)
            throw runtime_error("误差值必须为正数");
        if (params.max_cpus<=0)
            throw runtime_error("max_cpus必须是正整数");
        if (params.got_element_range and params.element_begin_index>=params.element_end_index)
            throw runtime_error("element范围必须满足begin<end");
    }

    // 读取header之后调用，检查用户选择的field都在文件里
    template<typename T>
    void validate_fields_in_file(param_class<T> &params)
    {
        for (auto &field:params.fields_to_process)
            if (find(params.all_fields_in_file.begin(),params.all_fields_in_file.end(),field)==params.all_fields_in_file.end())
                throw runtime_error("文件中没有field "+field);
    }

    // MRCZ和FDWZ的正式版使用固定配置，调参选项只对-ablation版本有效。传给正式版时报错，避免选项被忽略
    template<typename T>
    void validate_core_method_params(param_class<T> &params)
    {
        if (params.method=="MRCZ" and (params.grid_assumption!="GLL" or params.transform!="DChT" or params.coeff_eb_scale!=T(0.05) or !params.if_coefficient_transpose or !params.if_tiled_coefficient_transpose))
            throw runtime_error("MRCZ使用固定配置（-grid-assumption GLL、-transform DChT、-coeff-eb-scale 0.05、开启两种coefficient transpose），调整这些选项需要使用MRCZ-ablation");
        if ((params.method=="FDWZ" or params.method=="FDWZ-ablation") and params.grid_assumption!="GLL")
            throw runtime_error("FDWZ只支持-grid-assumption GLL");
        if (params.method=="FDWZ" and (params.fdwz_huffman_tree_num!=0 or params.fdwz_decision_huffman_tree_num!=0 or !params.if_max_huffman_tree or !params.fdwz_use_gll_weights or !params.fdwz_use_gll_order or params.if_analyze_fdwz_tree_distributions or params.if_analyze_fdwz_prediction_locality))
            throw runtime_error("FDWZ使用固定配置，-fdwz-*、-max-huffman-tree和-analyze-fdwz-*选项需要使用FDWZ-ablation");
    }
}

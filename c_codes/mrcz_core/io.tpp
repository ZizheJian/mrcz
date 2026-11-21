#pragma once

#include "io_common.tpp"
#include "io_nekrs.tpp"
#ifdef MRCZ_WITH_MFEM
#include "io_mfem.tpp"
#endif
#ifdef MRCZ_WITH_NEKTARPP
#include "io_nektarpp.tpp"
#endif

// 按params.format调用对应格式的读写函数。默认只编译NekRS格式，MFEM和Nektar++需要在cmake时打开MRCZ_WITH_MFEM、MRCZ_WITH_NEKTARPP
namespace mrcz
{
    // 检查这个格式在编译时是否开启
    inline void check_format_supported(const string &format)
    {
        if (format=="nekrs")
            return;
        if (format=="mfem")
        {
#ifdef MRCZ_WITH_MFEM
            return;
#else
            throw runtime_error("编译时没有开启MFEM格式，需要在cmake时加-DMRCZ_WITH_MFEM=ON");
#endif
        }
        if (format=="nektar++")
        {
#ifdef MRCZ_WITH_NEKTARPP
            return;
#else
            throw runtime_error("编译时没有开启Nektar++格式，需要在cmake时加-DMRCZ_WITH_NEKTARPP=ON");
#endif
        }
        throw runtime_error("必须指定数据格式，目前支持: nekrs, mfem, nektar++");
    }

    // 读取header，确定文件中的field和要处理的element范围。task为compress时读原始文件，为decompress时读压缩时保存的header
    template<typename T>
    void read_header(param_class<T> &params,const string &task)
    {
        if (params.format=="nekrs")
            read_header_nekrs(params,task);
#ifdef MRCZ_WITH_MFEM
        else if (params.format=="mfem")
            read_header_mfem(params,task);
#endif
#ifdef MRCZ_WITH_NEKTARPP
        else if (params.format=="nektar++")
            read_header_nektarpp(params,task);
#endif
        else
            check_format_supported(params.format);
    }

    // 压缩时保存header和element map，解压时在需要生成解压文件的情况下先写好它们
    template<typename T>
    void save_header_and_element_map(param_class<T> &params,const string &task)
    {
        if (params.format=="nekrs")
            save_header_and_element_map_nekrs(params,task);
#ifdef MRCZ_WITH_MFEM
        else if (params.format=="mfem")
            save_header_and_element_map_mfem(params,task);
#endif
#ifdef MRCZ_WITH_NEKTARPP
        else if (params.format=="nektar++")
            save_header_and_element_map_nektarpp(params,task);
#endif
        else
            check_format_supported(params.format);
    }

    // 读取指定field中参与压缩的element到params.data，调用前需分配好params.data
    template<typename T>
    void read_data(param_class<T> &params,const string &field)
    {
        if (params.format=="nekrs")
            read_data_nekrs(params,field);
#ifdef MRCZ_WITH_MFEM
        else if (params.format=="mfem")
            read_data_mfem(params,field);
#endif
#ifdef MRCZ_WITH_NEKTARPP
        else if (params.format=="nektar++")
            read_data_nektarpp(params,field);
#endif
        else
            check_format_supported(params.format);
    }

    // 把params.decompressed_data写进解压文件，调用前需确认writes_decompressed_file(params)
    template<typename T>
    void write_data(param_class<T> &params,const string &field)
    {
        if (params.format=="nekrs")
            write_data_nekrs(params,field);
#ifdef MRCZ_WITH_MFEM
        else if (params.format=="mfem")
            write_data_mfem(params,field);
#endif
#ifdef MRCZ_WITH_NEKTARPP
        else if (params.format=="nektar++")
            write_data_nektarpp(params,field);
#endif
        else
            check_format_supported(params.format);
    }
}

#pragma once

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unordered_set>
#include "mrcz.hpp"

// 三种格式共用的读写工具。各格式自己的读写在io_nekrs.tpp、io_mfem.tpp、io_nektarpp.tpp中，入口在io.tpp中
namespace mrcz
{
    // 文件里的浮点数是word_size字节，计算用的T可能和它不同。下面两个函数在两者之间转换，word_size和sizeof(T)相同时直接读写
    template<typename T>
    void read_values(istream &file,T *values,uint64_t count,uint8_t word_size)
    {
        if (word_size==sizeof(T))
        {
            file.read(reinterpret_cast<char*>(values),count*sizeof(T));
            return;
        }
        auto convert=[&]<typename F>(F)
        {
            vector<F> buffer(count);
            file.read(reinterpret_cast<char*>(buffer.data()),count*sizeof(F));
            copy(buffer.begin(),buffer.end(),values);
        };
        if (word_size==4)
            convert(float());
        else if (word_size==8)
            convert(double());
        else
            throw runtime_error("不支持的word size: "+to_string(word_size));
    }

    template<typename T>
    void write_values(ostream &file,const T *values,uint64_t count,uint8_t word_size)
    {
        if (word_size==sizeof(T))
        {
            file.write(reinterpret_cast<const char*>(values),count*sizeof(T));
            return;
        }
        auto convert=[&]<typename F>(F)
        {
            vector<F> buffer(values,values+count);
            file.write(reinterpret_cast<const char*>(buffer.data()),count*sizeof(F));
        };
        if (word_size==4)
            convert(float());
        else if (word_size==8)
            convert(double());
        else
            throw runtime_error("不支持的word size: "+to_string(word_size));
    }

    // 把count个T值按word_size字节写进内存中的bytes
    template<typename T>
    void encode_values(const T *values,uint64_t count,uint8_t word_size,char *bytes)
    {
        auto convert=[&]<typename F>(F)
        {
            for (uint64_t i=0;i<count;i++)
            {
                F value=static_cast<F>(values[i]);
                memcpy(bytes+i*sizeof(F),&value,sizeof(F));
            }
        };
        if (word_size==4)
            convert(float());
        else if (word_size==8)
            convert(double());
        else
            throw runtime_error("不支持的word size: "+to_string(word_size));
    }

    template<typename T>
    void decode_values(const char *bytes,uint64_t count,uint8_t word_size,T *values)
    {
        auto convert=[&]<typename F>(F)
        {
            for (uint64_t i=0;i<count;i++)
            {
                F value;
                memcpy(&value,bytes+i*sizeof(F),sizeof(F));
                values[i]=static_cast<T>(value);
            }
        };
        if (word_size==4)
            convert(float());
        else if (word_size==8)
            convert(double());
        else
            throw runtime_error("不支持的word size: "+to_string(word_size));
    }

    // 压缩时从原始数据文件读header，解压时从压缩时保存的<input>_header.mrcz读
    template<typename T>
    string header_input_path(const param_class<T> &params,const string &task)
    {
        return task=="compress"?params.data_path:params.data_path+"_header.mrcz";
    }

    // 读完header、知道文件里有多少element之后调用，确定要处理的element范围[element_begin_index,element_end_index)
    template<typename T>
    void set_element_range(param_class<T> &params)
    {
        if (!params.got_element_range)
        {
            params.element_begin_index=0;
            params.element_end_index=params.header.file_element_num;
        }
        else if (params.element_end_index>params.header.file_element_num)
            throw runtime_error("element范围超出文件中的element数量"+to_string(params.header.file_element_num));
        params.element_num_to_process=params.element_end_index-params.element_begin_index;
    }

    template<typename T>
    string decompressed_file_path(const param_class<T> &params)
    {
        return params.data_path+"."+params.method+".bin";
    }

    // 返回不能生成解压文件的原因，能生成时返回空字符串。NekRS和Nektar++的解压文件可以只包含所选的field和element，MFEM的gf文件必须包含全部element
    template<typename T>
    string decompressed_file_problem(const param_class<T> &params)
    {
        if (params.format=="mfem" and params.element_num_to_process!=params.header.file_element_num)
            return "MFEM的gf文件必须包含全部element";
        return "";
    }

    template<typename T>
    bool writes_decompressed_file(const param_class<T> &params)
    {
        return decompressed_file_problem(params).empty();
    }
}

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

    // 压缩文件、header、element map和element范围的路径前缀：给了-z时是它，否则是原始文件的路径
    template<typename T>
    string compressed_path_prefix(const param_class<T> &params)
    {
        return params.compressed_prefix.empty()?params.data_path:params.compressed_prefix;
    }

    // path所在的目录不存在时先创建
    inline void create_parent_directory(const string &path)
    {
        filesystem::path parent=filesystem::path(path).parent_path();
        if (!parent.empty())
            filesystem::create_directories(parent);
    }

    // 压缩时从原始数据文件读header，解压时从压缩时保存的<前缀>_header.mrcz读
    template<typename T>
    string header_input_path(const param_class<T> &params,const string &task)
    {
        return task=="compress"?params.data_path:compressed_path_prefix(params)+"_header.mrcz";
    }

    // 压缩时给了-elements，就把压缩的element范围按[begin,end)写在这个文件里
    template<typename T>
    string element_range_path(const param_class<T> &params)
    {
        return compressed_path_prefix(params)+"_element_range.mrcz";
    }

    // 压缩时调用。给了-elements就写<input>_element_range.mrcz。没给时压缩整个文件，删掉以前压缩一部分element时留下的这个文件
    template<typename T>
    void save_element_range(const param_class<T> &params)
    {
        string range_path=element_range_path(params);
        if (!params.got_element_range)
        {
            filesystem::remove(range_path);
            return;
        }
        ofstream range_file(range_path);
        range_file<<"["<<params.element_begin_index<<","<<params.element_end_index<<")\n";
        if (!range_file)
            throw runtime_error("无法写入element范围: "+range_path);
    }

    // 读完header、知道文件里有多少element之后调用，确定要处理的element范围[element_begin_index,element_end_index)。
    // 压缩时可选的范围是整个文件。解压时可选的范围是压缩时的范围：<input>_element_range.mrcz存在就从中读出，不存在说明压缩了整个文件。
    // 没给-elements时处理整个可选范围，给了的话必须落在可选范围内
    template<typename T>
    void set_element_range(param_class<T> &params,const string &task)
    {
        uint64_t available_begin=0,available_end=params.header.file_element_num;
        string range_path=element_range_path(params);
        if (task=="decompress")
        {
            if (filesystem::exists(range_path))
            {
                ifstream range_file(range_path);
                char left=0,comma=0,right=0;
                range_file>>left>>available_begin>>comma>>available_end>>right;
                if (!range_file or left!='[' or comma!=',' or right!=')' or available_begin>=available_end or available_end>params.header.file_element_num)
                    throw runtime_error(range_path+"中的element范围无效，应为[begin,end)，文件中有"+to_string(params.header.file_element_num)+"个element");
            }
            params.compressed_element_begin_index=available_begin;
            params.compressed_element_end_index=available_end;
        }
        if (!params.got_element_range)
        {
            params.element_begin_index=available_begin;
            params.element_end_index=available_end;
        }
        else if (params.element_begin_index<available_begin or params.element_end_index>available_end)
        {
            if (task=="compress")
                throw runtime_error("element范围超出文件中的element数量"+to_string(params.header.file_element_num));
            throw runtime_error("解压的element范围["+to_string(params.element_begin_index)+","+to_string(params.element_end_index)+")不在压缩时的范围["+to_string(available_begin)+","+to_string(available_end)+")内");
        }
        params.element_num_to_process=params.element_end_index-params.element_begin_index;
    }

    template<typename T>
    string decompressed_file_path(const param_class<T> &params)
    {
        return params.decompressed_path.empty()?compressed_path_prefix(params)+"."+params.method+".bin":params.decompressed_path;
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

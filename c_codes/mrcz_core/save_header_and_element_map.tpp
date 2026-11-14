#pragma once

namespace mrcz
{
    template<typename T>
    void param_class<T>::save_header_and_element_map(string task)
    {
        if (format=="nekrs")
            save_header_and_element_map_nekrs(task);
        else if (format=="mfem")
            save_header_and_element_map_mfem(task);
        else if (format=="nektar++")
            save_header_and_element_map_nektarpp(task);
    }

    template<typename T>
    void param_class<T>::save_header_and_element_map_nekrs(string task)
    {
        uint64_t element_map_size=header.file_element_num*4;
        string element_map(element_map_size,0);
        if (task=="compress")
        {
            ofstream header_file(data_path+"_header.mrcz",ios::binary);
            header_file.write(&header.original_header[0],header.original_header.size());
            ifstream data_file(data_path,ios::binary);
            data_file.seekg(136,ios::beg);
            data_file.read(&element_map[0],element_map_size);
            ofstream element_map_file(data_path+"_element_map.mrcz",ios::binary);
            element_map_file.write(&element_map[0],element_map_size);
            // 解压时会根据解压数据重新计算尾部的element最小值和最大值，原文件尾部如果不是这个结构，解压文件的尾部会和原文件不同
            uint64_t expected_size=header.nekrs_data_end_address+nekrs_tail_size(header);
            if (filesystem::file_size(data_path)!=expected_size)
                printf("Warning: NekRS文件大小为%lu字节，按header推算应为%lu字节，解压文件的尾部会与原文件不同\n",filesystem::file_size(data_path),expected_size);
        }
        else if (writes_decompressed_file(*this))
        {
            // 先写header和element map，并把文件扩展到原文件的长度，之后每个field解压后写回自己的位置
            string path=decompressed_file_path(*this);
            ofstream decompressed_file(path,ios::binary);
            decompressed_file.write(&header.original_header[0],header.original_header.size());
            ifstream element_map_file(data_path+"_element_map.mrcz",ios::binary);
            element_map_file.read(&element_map[0],element_map_size);
            decompressed_file.write(&element_map[0],element_map_size);
            decompressed_file.close();
            filesystem::resize_file(path,header.nekrs_data_end_address+nekrs_tail_size(header));
        }
    }

    template<typename T>
    void param_class<T>::save_header_and_element_map_mfem(string task)
    {
        if (task=="compress")
        {
            // 只需要写header，没有element_map
            ofstream header_file(data_path+"_header.mrcz");
            header_file.write(header.original_header.data(),header.original_header.size());
            string s="DofNum="+to_string(header.dof_num)+"\n";
            header_file.write(s.data(),s.size());
            header_file.close();
        }
        else
        {
            // 什么都不干
        }
    }

    template<typename T>
    void param_class<T>::save_header_and_element_map_nektarpp(string task)
    {
        if (task=="compress" and header.header_doc->SaveFile((data_path+"_header.mrcz").c_str())!=tinyxml2::XML_SUCCESS)
            throw runtime_error("无法写入header: "+data_path+"_header.mrcz");
    }
}

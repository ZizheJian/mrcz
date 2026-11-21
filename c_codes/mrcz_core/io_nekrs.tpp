#pragma once

#include "io_common.tpp"

// NekRS/Nek5000 field文件：136字节header，4*element数字节的element编号，之后按header中的变量顺序依次存放各field，3D文件末尾可能还有每个element的最小值和最大值
namespace mrcz
{
    // NekRS把坐标X/Y/Z和速度UX/UY/UZ按element交错存放：每个element先存全部X，再存全部Y、Z。返回field是第几个分量，标量field返回-1
    inline int nekrs_component_id(const string &field)
    {
        if (field=="X" or field=="UX")
            return 0;
        if (field=="Y" or field=="UY")
            return 1;
        if (field=="Z" or field=="UZ")
            return 2;
        return -1;
    }

    // 3D NekRS文件通常在全部field之后保存每个element每个分量的最小值和最大值（float32），顺序与field相同，2D文件没有这部分。
    // 这个函数返回按这种结构尾部应有的字节数，文件是否真的有尾部记录在header.nekrs_has_tail中
    inline uint64_t nekrs_min_max_size(const header_class &header)
    {
        if (header.nekrs_space_dimension!=3)
            return 0;
        uint64_t header_size=136+header.file_element_num*4;
        uint64_t element_component_num=(header.nekrs_data_end_address-header_size)/(header.element_size*header.word_size);
        return element_component_num*2*sizeof(float);
    }

    inline uint64_t nekrs_tail_size(const header_class &header)
    {
        return header.nekrs_has_tail?nekrs_min_max_size(header):0;
    }

    // 返回从field_begin_address开始的field块，它的最小值和最大值在文件尾部的起始位置
    inline uint64_t nekrs_tail_block_address(const header_class &header,uint64_t field_begin_address)
    {
        uint64_t header_size=136+header.file_element_num*4;
        uint64_t previous_element_component_num=(field_begin_address-header_size)/(header.element_size*header.word_size);
        return header.nekrs_data_end_address+previous_element_component_num*2*sizeof(float);
    }

    template<typename T>
    void read_header_nekrs(param_class<T> &params,const string &task)
    {
        auto &header=params.header;
        string header_path=header_input_path(params,task);
        ifstream header_file(header_path,ios::binary);
        if (!header_file)
            throw runtime_error("无法打开: "+header_path);
        header.original_header.resize(136);
        header_file.read(&header.original_header[0],136);
        // 压缩时保存的header文件在136字节之后多存1个字节，记录原文件有没有尾部的最小值和最大值。旧版本保存的header文件没有这个字节
        int saved_tail_flag=task=="decompress"?header_file.get():EOF;
        header_file.close();
        //////// 检查是大端数据还是小端数据 ////////
        const char *etagb=header.original_header.data()+132;
        float etagL=0;
        memcpy(&etagL,etagb,4);
        etagL=static_cast<float>(static_cast<int>(etagL*1e5))/1e5;
        char etagb_reversed[4]={etagb[3],etagb[2],etagb[1],etagb[0]};
        float etagB=0;
        memcpy(&etagB,etagb_reversed,4);
        etagB=static_cast<float>(static_cast<int>(etagB*1e5))/1e5;
        if (fabs(etagL-6.54321)<1e-5)
            header.endian_mode='<';
        else if (fabs(etagB-6.54321)<1e-5)
            header.endian_mode='>';
        else
            throw runtime_error("无法识别数据是大端还是小端格式");
        //////// 读取剩余header信息 ////////
        istringstream header_stream(header.original_header);
        string term;
        int term_index=0;
        while (header_stream>>term)
        {
            if (term_index==1)
                header.word_size=stoi(term);
            else if (term_index==2)
                header.file_element_shape.push_back(stoi(term));
            else if (term_index==3)
                header.file_element_shape.push_back(stoi(term));
            else if (term_index==4)
                header.file_element_shape.push_back(stoi(term));
            else if (term_index==5)
                header.file_element_num=stoull(term); // 本文件的element数。第6项是全局element数，多文件输出时比它大
            else if (term_index==11)
                header.variables=term;
            term_index++;
        }
        header.nekrs_space_dimension=header.file_element_shape[2]>1?3:(header.file_element_shape[1]>1?2:1);
        header.c_element_shape={header.file_element_shape[2],header.file_element_shape[1],header.file_element_shape[0]};
        header.element_size=header.file_element_shape[0]*header.file_element_shape[1]*header.file_element_shape[2];
        size_t s_pos=header.variables.find('S');
        if (s_pos!=string::npos)
            header.passive_scalar_num=stoi(header.variables.substr(s_pos+1,2));
        else
            header.passive_scalar_num=0;

        //////// 生成all_fields_in_file,fields_to_process，并计算每个field在源文件中的起始和结束地址 ////////
        uint64_t last_field_end_address=136+header.file_element_num*4;
        // 坐标X和速度U是矢量，各分量按element交错存放在同一块里，所以各分量的起止地址相同
        auto add_field_block=[&](vector<string> names)
        {
            for (auto &name:names)
            {
                params.all_fields_in_file.push_back(name);
                params.field_begin_address[name]=last_field_end_address;
            }
            last_field_end_address+=header.file_element_num*header.element_size*header.word_size*names.size();
            for (auto &name:names)
                params.field_end_address[name]=last_field_end_address;
        };
        vector<string> coordinate_names={"X","Y","Z"},velocity_names={"UX","UY","UZ"};
        coordinate_names.resize(header.nekrs_space_dimension);
        velocity_names.resize(header.nekrs_space_dimension);
        for (uint32_t i=0;i<header.variables.size();i++)
        {
            char c=header.variables[i];
            if (c=='X')
                add_field_block(coordinate_names);
            else if (c=='U')
                add_field_block(velocity_names);
            else if (c=='P' or c=='T')
                add_field_block({string(1,c)});
            else if (c=='S')
            {
                for (uint32_t j=0;j<header.passive_scalar_num;j++)
                    add_field_block({j<10?"S0"+to_string(j):"S"+to_string(j)});
                i+=2;
            }
        }
        header.nekrs_data_end_address=last_field_end_address;
        if (params.all_fields_to_process)
            params.fields_to_process=params.all_fields_in_file;

        //////// 判断文件末尾有没有每个element的最小值和最大值 ////////
        uint64_t min_max_size=nekrs_min_max_size(header);
        if (task=="compress")
        {
            uint64_t file_size=filesystem::file_size(params.data_path);
            if (file_size==header.nekrs_data_end_address+min_max_size)
                header.nekrs_has_tail=min_max_size>0;
            else if (file_size==header.nekrs_data_end_address)
                header.nekrs_has_tail=false;
            else
            {
                printf("Warning: NekRS文件大小为%lu字节，按header推算应为%lu字节（不带尾部）或%lu字节（带尾部），解压文件不写尾部\n",file_size,header.nekrs_data_end_address,header.nekrs_data_end_address+min_max_size);
                header.nekrs_has_tail=false;
            }
        }
        else
            header.nekrs_has_tail=saved_tail_flag==EOF?min_max_size>0:saved_tail_flag==1;

        //////// 计算实际需要处理的element范围，并调整fields的起始和结束地址。其他方法可能读取未选中的field（例如Marin读取坐标），所以所有field都要调整 ////////
        set_element_range(params);
        for (auto &field:params.all_fields_in_file)
        {
            uint64_t component_num=nekrs_component_id(field)<0?1:header.nekrs_space_dimension;
            uint64_t element_bytes=header.element_size*header.word_size*component_num;
            params.field_begin_address[field]+=element_bytes*params.element_begin_index;
            params.field_end_address[field]=params.field_begin_address[field]+element_bytes*params.element_num_to_process;
        }
    }

    template<typename T>
    void save_header_and_element_map_nekrs(param_class<T> &params,const string &task)
    {
        auto &header=params.header;
        uint64_t element_map_size=header.file_element_num*4;
        string element_map(element_map_size,0);
        if (task=="compress")
        {
            ofstream header_file(params.data_path+"_header.mrcz",ios::binary);
            header_file.write(&header.original_header[0],header.original_header.size());
            header_file.put(header.nekrs_has_tail?1:0);
            ifstream data_file(params.data_path,ios::binary);
            data_file.seekg(136,ios::beg);
            data_file.read(&element_map[0],element_map_size);
            ofstream element_map_file(params.data_path+"_element_map.mrcz",ios::binary);
            element_map_file.write(&element_map[0],element_map_size);
        }
        else if (writes_decompressed_file(params))
        {
            // 先写header和element map，并把文件扩展到原文件的长度，之后每个field解压后写回自己的位置
            string path=decompressed_file_path(params);
            ofstream decompressed_file(path,ios::binary);
            decompressed_file.write(&header.original_header[0],header.original_header.size());
            ifstream element_map_file(params.data_path+"_element_map.mrcz",ios::binary);
            element_map_file.read(&element_map[0],element_map_size);
            decompressed_file.write(&element_map[0],element_map_size);
            decompressed_file.close();
            filesystem::resize_file(path,header.nekrs_data_end_address+nekrs_tail_size(header));
        }
    }

    template<typename T>
    void read_data_nekrs(param_class<T> &params,const string &field)
    {
        auto &header=params.header;
        ifstream data_file(params.data_path,ios::binary);
        if (!data_file)
            throw runtime_error("无法打开数据文件: "+params.data_path);
        data_file.seekg(params.field_begin_address.at(field));
        uint64_t element_num=params.element_num_to_process,element_size=header.element_size;
        int component_id=nekrs_component_id(field);
        if (component_id<0)
            read_values(data_file,params.data.data(),element_num*element_size,header.word_size);
        else
        {
            uint64_t component_num=header.nekrs_space_dimension,element_bytes=element_size*header.word_size;
            if (static_cast<uint64_t>(component_id)>=component_num)
                throw runtime_error(to_string(component_num)+"维NekRS数据不包含"+field+"分量");
            vector<char> bytes(element_num*component_num*element_bytes);
            data_file.read(bytes.data(),bytes.size());
            for (uint64_t element_id=0;element_id<element_num;element_id++)
                decode_values(bytes.data()+(element_id*component_num+component_id)*element_bytes,element_size,header.word_size,params.data.data()+element_id*element_size);
        }
        if (!data_file)
            throw runtime_error("读取"+field+"失败，数据文件可能被截断: "+params.data_path);
    }

    // 解压文件已经写好header和element map，并扩展到原文件的长度（见save_header_and_element_map_nekrs），这里把field写回它在原文件中的位置
    template<typename T>
    void write_data_nekrs(param_class<T> &params,const string &field)
    {
        auto &header=params.header;
        string path=decompressed_file_path(params);
        fstream file(path,ios::in|ios::out|ios::binary);
        if (!file)
            throw runtime_error("无法打开解压文件: "+path);
        uint64_t element_num=params.element_num_to_process,element_size=header.element_size,element_bytes=element_size*header.word_size;
        int component_id=nekrs_component_id(field);
        uint64_t component_num=component_id<0?1:header.nekrs_space_dimension;
        component_id=max(component_id,0);
        uint64_t field_begin_address=params.field_begin_address.at(field);
        // 一次处理一批element：读出这批element的全部分量，替换其中一个分量后写回
        uint64_t batch_element_num=max<uint64_t>(1,(uint64_t(64)<<20)/(component_num*element_bytes));
        vector<char> bytes;
        for (uint64_t batch_begin=0;batch_begin<element_num;batch_begin+=batch_element_num)
        {
            uint64_t batch_end=min(element_num,batch_begin+batch_element_num);
            uint64_t address=field_begin_address+batch_begin*component_num*element_bytes;
            bytes.resize((batch_end-batch_begin)*component_num*element_bytes);
            if (component_num>1)
            {
                file.seekg(address);
                file.read(bytes.data(),bytes.size());
            }
            for (uint64_t element_id=batch_begin;element_id<batch_end;element_id++)
                encode_values(params.decompressed_data.data()+element_id*element_size,element_size,header.word_size,bytes.data()+((element_id-batch_begin)*component_num+component_id)*element_bytes);
            file.seekp(address);
            file.write(bytes.data(),bytes.size());
        }
        // 根据解压数据更新文件尾部的element最小值和最大值
        if (nekrs_tail_size(header)>0)
        {
            uint64_t address=nekrs_tail_block_address(header,field_begin_address);
            vector<float> min_max(element_num*component_num*2);
            if (component_num>1)
            {
                file.seekg(address);
                file.read(reinterpret_cast<char*>(min_max.data()),min_max.size()*sizeof(float));
            }
            for (uint64_t element_id=0;element_id<element_num;element_id++)
            {
                auto element=params.decompressed_data.begin()+element_id*element_size;
                auto [minimum,maximum]=minmax_element(element,element+element_size);
                min_max[(element_id*component_num+component_id)*2]=static_cast<float>(*minimum);
                min_max[(element_id*component_num+component_id)*2+1]=static_cast<float>(*maximum);
            }
            file.seekp(address);
            file.write(reinterpret_cast<const char*>(min_max.data()),min_max.size()*sizeof(float));
        }
        if (!file)
            throw runtime_error("写入解压文件失败: "+path);
    }
}

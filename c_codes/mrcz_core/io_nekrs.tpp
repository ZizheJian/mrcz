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

    // 文件中按header变量顺序存放的数据块。坐标X和速度U是矢量，各分量按element交错存放在同一块里，每个标量各占一块
    struct nekrs_block
    {
        char kind; // 'X'、'U'、'P'、'T'或'S'
        vector<string> fields;
    };

    inline vector<nekrs_block> nekrs_blocks(const header_class &header)
    {
        vector<string> coordinates={"X","Y","Z"},velocities={"UX","UY","UZ"};
        coordinates.resize(header.nekrs_space_dimension);
        velocities.resize(header.nekrs_space_dimension);
        vector<nekrs_block> blocks;
        for (uint32_t i=0;i<header.variables.size();i++)
        {
            char c=header.variables[i];
            if (c=='X')
                blocks.push_back({'X',coordinates});
            else if (c=='U')
                blocks.push_back({'U',velocities});
            else if (c=='P' or c=='T')
                blocks.push_back({c,{string(1,c)}});
            else if (c=='S')
            {
                for (uint32_t j=0;j<header.passive_scalar_num;j++)
                    blocks.push_back({'S',{j<10?"S0"+to_string(j):"S"+to_string(j)}});
                i+=2;
            }
        }
        return blocks;
    }

    // 解压文件只包含所选field所在的数据块和所选的element。矢量块中没有选的分量，以及排在所选标量之前但没有选的标量，都写成0，这样任意选field都能得到合法的NekRS文件
    struct nekrs_output_layout
    {
        string variables; // 解压文件header中的变量，例如"UP"
        uint64_t data_end_address=0; // 最后一个数据块的结束位置
        uint64_t tail_size=0; // 原文件有尾部时，解压文件尾部的字节数
        unordered_map<string,uint64_t> block_address; // 每个field所在数据块在解压文件中的起始位置
        unordered_map<string,uint64_t> tail_address; // 每个field所在数据块的最小值和最大值在解压文件尾部的起始位置
    };

    template<typename T>
    nekrs_output_layout plan_nekrs_output(const param_class<T> &params)
    {
        auto &header=params.header;
        unordered_set<string> selected(params.fields_to_process.begin(),params.fields_to_process.end());
        vector<nekrs_block> blocks=nekrs_blocks(header);
        // 标量块必须从S00开始连续，所以一直写到所选标量中编号最大的那个
        uint32_t scalar_num=0,scalar_id=0;
        for (auto &block:blocks)
            if (block.kind=='S' and (++scalar_id,selected.count(block.fields[0])))
                scalar_num=scalar_id;
        nekrs_output_layout layout;
        uint64_t element_num=params.element_num_to_process,element_bytes=header.element_size*header.word_size;
        uint64_t address=136+element_num*4;
        vector<const nekrs_block*> written_blocks;
        scalar_id=0;
        for (auto &block:blocks)
        {
            bool write=block.kind=='S'?scalar_id++<scalar_num:any_of(block.fields.begin(),block.fields.end(),[&](const string &field){return selected.count(field)>0;});
            if (!write)
                continue;
            if (block.kind!='S')
                layout.variables+=block.kind;
            for (auto &field:block.fields)
                layout.block_address[field]=address;
            address+=element_num*element_bytes*block.fields.size();
            written_blocks.push_back(&block);
        }
        if (scalar_num>0)
            layout.variables+=(scalar_num<10?"S0":"S")+to_string(scalar_num);
        layout.data_end_address=address;
        if (header.nekrs_has_tail)
        {
            for (auto *block:written_blocks)
            {
                for (auto &field:block->fields)
                    layout.tail_address[field]=address;
                address+=element_num*block->fields.size()*2*sizeof(float);
            }
            layout.tail_size=address-layout.data_end_address;
        }
        return layout;
    }

    // 把header中本文件的element数（第5项）和变量（第11项）换成新值，其他内容和每一项的宽度不变
    inline string rewrite_nekrs_header(const string &original_header,uint64_t element_num,const string &variables)
    {
        string header=original_header;
        vector<pair<size_t,size_t>> tokens; // 前132个字符中每一项的[起点,终点)
        for (size_t i=0;i<132;)
        {
            while (i<132 and header[i]==' ')
                i++;
            if (i==132)
                break;
            size_t j=i;
            while (j<132 and header[j]!=' ')
                j++;
            tokens.push_back({i,j});
            i=j;
        }
        if (tokens.size()<12)
            throw runtime_error("无法识别NekRS header的格式");
        // element数右对齐，写在它与前一项之间
        string count=to_string(element_num);
        size_t begin=tokens[4].second+1,end=tokens[5].second;
        if (count.size()>end-begin)
            throw runtime_error("NekRS header中放不下element数"+count);
        header.replace(begin,end-begin,string(end-begin-count.size(),' ')+count);
        // 变量左对齐，写在它与后一项之间，后面至少留一个空格
        begin=tokens[11].first;
        end=tokens.size()>12?tokens[12].first-1:132;
        if (variables.size()>end-begin)
            throw runtime_error("NekRS header中放不下变量"+variables);
        header.replace(begin,end-begin,variables+string(end-begin-variables.size(),' '));
        return header;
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
        // 矢量块中各分量按element交错存放，所以各分量的起止地址相同
        uint64_t last_field_end_address=136+header.file_element_num*4;
        for (auto &block:nekrs_blocks(header))
        {
            for (auto &field:block.fields)
            {
                params.all_fields_in_file.push_back(field);
                params.field_begin_address[field]=last_field_end_address;
            }
            last_field_end_address+=header.file_element_num*header.element_size*header.word_size*block.fields.size();
            for (auto &field:block.fields)
                params.field_end_address[field]=last_field_end_address;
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
        set_element_range(params,task);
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
            ofstream header_file(compressed_path_prefix(params)+"_header.mrcz",ios::binary);
            header_file.write(&header.original_header[0],header.original_header.size());
            header_file.put(header.nekrs_has_tail?1:0);
            ifstream data_file(params.data_path,ios::binary);
            data_file.seekg(136,ios::beg);
            data_file.read(&element_map[0],element_map_size);
            ofstream element_map_file(compressed_path_prefix(params)+"_element_map.mrcz",ios::binary);
            element_map_file.write(&element_map[0],element_map_size);
        }
        else if (writes_decompressed_file(params))
        {
            // 先写header和所选element的编号，并把文件扩展到最终长度（扩展部分为0），之后每个field解压后写到自己的位置
            auto layout=plan_nekrs_output(params);
            string path=decompressed_file_path(params);
            ofstream decompressed_file(path,ios::binary);
            string output_header=header.original_header;
            if (layout.variables!=header.variables or params.element_num_to_process!=header.file_element_num)
                output_header=rewrite_nekrs_header(header.original_header,params.element_num_to_process,layout.variables);
            decompressed_file.write(output_header.data(),output_header.size());
            ifstream element_map_file(compressed_path_prefix(params)+"_element_map.mrcz",ios::binary);
            element_map_file.seekg(params.element_begin_index*4);
            element_map.resize(params.element_num_to_process*4);
            element_map_file.read(&element_map[0],element_map.size());
            decompressed_file.write(&element_map[0],element_map.size());
            decompressed_file.close();
            filesystem::resize_file(path,layout.data_end_address+layout.tail_size);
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

    // 解压文件已经写好header和element编号，并扩展到最终长度（见save_header_and_element_map_nekrs），这里把field写到它在解压文件中的位置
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
        auto layout=plan_nekrs_output(params);
        uint64_t field_begin_address=layout.block_address.at(field);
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
        if (layout.tail_size>0)
        {
            uint64_t address=layout.tail_address.at(field);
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

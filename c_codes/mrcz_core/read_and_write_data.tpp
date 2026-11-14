#pragma once

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <sstream>
#include "mrcz.hpp"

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

    template<typename T>
    string decompressed_file_path(const param_class<T> &params)
    {
        return params.data_path+"."+params.method+".bin";
    }

    // 只有解压了文件中的全部field和全部element时，才能拼出完整的解压文件
    template<typename T>
    bool writes_decompressed_file(const param_class<T> &params)
    {
        vector<string> selected=params.fields_to_process,all=params.all_fields_in_file;
        sort(selected.begin(),selected.end());
        selected.erase(unique(selected.begin(),selected.end()),selected.end());
        sort(all.begin(),all.end());
        return selected==all and params.header.file_element_num==params.element_num_to_process;
    }

    //////// NekRS ////////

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

    // 3D NekRS文件在全部field之后保存每个element每个分量的最小值和最大值（float32），顺序与field相同。2D文件没有这部分
    inline uint64_t nekrs_tail_size(const header_class &header)
    {
        if (header.nekrs_space_dimension!=3)
            return 0;
        uint64_t header_size=136+header.file_element_num*4;
        uint64_t element_component_num=(header.nekrs_data_end_address-header_size)/(header.element_size*header.word_size);
        return element_component_num*2*sizeof(float);
    }

    // 返回从field_begin_address开始的field块，它的最小值和最大值在文件尾部的起始位置
    inline uint64_t nekrs_tail_block_address(const header_class &header,uint64_t field_begin_address)
    {
        uint64_t header_size=136+header.file_element_num*4;
        uint64_t previous_element_component_num=(field_begin_address-header_size)/(header.element_size*header.word_size);
        return header.nekrs_data_end_address+previous_element_component_num*2*sizeof(float);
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

    //////// MFEM ////////

    // MFEM给出element内节点在[0,1]^3里的坐标(ip.x,ip.y,ip.z)。每个方向上按坐标从小到大给节点编号，得到节点在C-order element中的位置。
    // 节点顺序只由MFEM的实际坐标决定，与grid assumption无关
    class mfem_node_position_map
    {
        public:
            mfem_node_position_map(const mfem::IntegrationRule &ir,const vector<uint32_t> &shape)
            {
                for (int dim=0;dim<3;dim++)
                {
                    for (int i=0;i<ir.GetNPoints();i++)
                        axis_coordinates[dim].push_back(coordinate(ir.IntPoint(i),dim));
                    sort(axis_coordinates[dim].begin(),axis_coordinates[dim].end());
                    axis_coordinates[dim].erase(unique(axis_coordinates[dim].begin(),axis_coordinates[dim].end(),[](double a,double b){return b-a<tolerance;}),axis_coordinates[dim].end());
                    if (axis_coordinates[dim].size()!=shape[dim])
                        throw runtime_error("MFEM element的节点不是张量积排列");
                }
            }
            uint32_t operator()(const mfem::IntegrationPoint &ip) const
            {
                return index(ip,0)*axis_coordinates[1].size()*axis_coordinates[2].size()+index(ip,1)*axis_coordinates[2].size()+index(ip,2);
            }
        private:
            static constexpr double tolerance=1e-9;
            vector<double> axis_coordinates[3];
            static double coordinate(const mfem::IntegrationPoint &ip,int dim)
            {
                return dim==0?ip.x:(dim==1?ip.y:ip.z);
            }
            uint32_t index(const mfem::IntegrationPoint &ip,int dim) const
            {
                double value=coordinate(ip,dim);
                auto found=lower_bound(axis_coordinates[dim].begin(),axis_coordinates[dim].end(),value-tolerance);
                if (found==axis_coordinates[dim].end() or *found-value>tolerance)
                    throw runtime_error("MFEM element的节点坐标与第一个element不一致");
                return found-axis_coordinates[dim].begin();
            }
    };

    template<typename T>
    void read_data_mfem(param_class<T> &params,const string &field)
    {
        auto &header=params.header;
        ifstream data_file(params.data_path);
        ifstream mesh_file(params.mesh_path);
        mfem::Mesh mesh(mesh_file,1,1);
        mfem::GridFunction gf(&mesh,data_file);
        mfem::FiniteElementSpace *fes=gf.FESpace();
        mfem_node_position_map node_position(fes->GetFE(0)->GetNodes(),header.c_element_shape);
        for (uint64_t element_id=0;element_id<params.element_num_to_process;element_id++)
        {
            uint64_t e=params.element_begin_index+element_id;
            const mfem::FiniteElement *fe=fes->GetFE(e);
            if (fe->GetOrder()!=fes->GetFE(0)->GetOrder())
                throw runtime_error("不支持不同order的element");
            if (mesh.GetElementBaseGeometry(e)!=mesh.GetElementBaseGeometry(0))
                throw runtime_error("不支持不同形状的element");
            if (fe->GetDof()!=fes->GetFE(0)->GetDof())
                throw runtime_error("不支持不同dof的element");
            const mfem::IntegrationRule &ir=fe->GetNodes();
            mfem::Array<int> vdofs;
            fes->GetElementVDofs(e,vdofs);
            for (uint32_t i=0;i<header.element_size;i++)
                params.data[element_id*header.element_size+node_position(ir.IntPoint(i))]=gf(vdofs[i]);
        }
    }

    // 相邻element共享边界上的dof，每个dof会被解压出多次。取这些值的平均值作为dof的值，再按gf文本格式写出
    template<typename T>
    void write_data_mfem(param_class<T> &params,const string &field)
    {
        auto &header=params.header;
        // 用header和占位数据构造GridFunction，只是为了得到和原文件相同的finite element space
        stringstream placeholder_gf;
        placeholder_gf<<header.original_header<<'\n';
        for (uint64_t i=0;i<header.dof_num;i++)
            placeholder_gf<<"0\n";
        ifstream mesh_file(params.mesh_path);
        mfem::Mesh mesh(mesh_file,1,1);
        mfem::GridFunction gf(&mesh,placeholder_gf);
        mfem::FiniteElementSpace *fes=gf.FESpace();
        mfem_node_position_map node_position(fes->GetFE(0)->GetNodes(),header.c_element_shape);
        vector<T> dof_values(header.dof_num,0);
        vector<uint64_t> dof_duplicate_times(header.dof_num,0);
        for (uint64_t e=0;e<params.element_num_to_process;e++)
        {
            const mfem::IntegrationRule &ir=fes->GetFE(e)->GetNodes();
            mfem::Array<int> vdofs;
            fes->GetElementVDofs(e,vdofs);
            for (uint32_t i=0;i<header.element_size;i++)
            {
                if (vdofs[i]<0 or static_cast<uint64_t>(vdofs[i])>=header.dof_num)
                    throw runtime_error("不支持带方向或越界的MFEM dof");
                dof_values[vdofs[i]]+=params.decompressed_data[e*header.element_size+node_position(ir.IntPoint(i))];
                dof_duplicate_times[vdofs[i]]++;
            }
        }
        ofstream decompressed_file(decompressed_file_path(params));
        decompressed_file.write(header.original_header.c_str(),header.original_header.size());
        decompressed_file.put('\n');
        char buffer[64];
        for (uint64_t i=0;i<header.dof_num;i++)
        {
            if (dof_duplicate_times[i]==0)
                throw runtime_error("MFEM dof "+to_string(i)+"不属于任何element");
            auto [end,error]=to_chars(buffer,buffer+64,dof_values[i]/dof_duplicate_times[i],chars_format::general,16);
            *end++='\n';
            decompressed_file.write(buffer,end-buffer);
        }
        if (!decompressed_file)
            throw runtime_error("写入解压文件失败: "+decompressed_file_path(params));
    }

    //////// Nektar++ ////////

    // Nektar++导出的VTU文件中，每个Piece是一个element，PointData里每个DataArray是一个field，值以文本形式保存
    inline tinyxml2::XMLElement *nektarpp_first_piece(tinyxml2::XMLDocument &doc)
    {
        auto *vtk=doc.FirstChildElement("VTKFile");
        auto *grid=vtk?vtk->FirstChildElement("UnstructuredGrid"):nullptr;
        auto *piece=grid?grid->FirstChildElement("Piece"):nullptr;
        if (!piece)
            throw runtime_error("VTU文件中没有UnstructuredGrid/Piece");
        return piece;
    }

    inline tinyxml2::XMLElement *nektarpp_field_array(tinyxml2::XMLElement *piece,const string &field)
    {
        auto *point_data=piece->FirstChildElement("PointData");
        for (auto *array=point_data?point_data->FirstChildElement("DataArray"):nullptr;array;array=array->NextSiblingElement("DataArray"))
            if (array->Attribute("Name",field.c_str()))
                return array;
        throw runtime_error("VTU Piece中没有field "+field);
    }

    template<typename T>
    void read_data_nektarpp(param_class<T> &params,const string &field)
    {
        tinyxml2::XMLDocument data_doc;
        if (data_doc.LoadFile(params.data_path.c_str())!=tinyxml2::XML_SUCCESS)
            throw runtime_error("无法读取VTU文件: "+params.data_path);
        uint64_t element_id=0;
        for (auto *piece=nektarpp_first_piece(data_doc);piece and element_id<params.element_end_index;piece=piece->NextSiblingElement("Piece"),element_id++)
        {
            if (element_id<params.element_begin_index)
                continue;
            const char *text=nektarpp_field_array(piece,field)->GetText();
            T *element=params.data.data()+(element_id-params.element_begin_index)*params.header.element_size;
            for (uint32_t point_id=0;point_id<params.header.element_size;point_id++)
            {
                char *end;
                element[point_id]=static_cast<T>(strtod(text,&end));
                if (end==text)
                    throw runtime_error("VTU field "+field+"的值数量少于NumberOfPoints");
                text=end;
            }
        }
    }

    // header_doc保存了去掉数值的VTU结构。每写一个field就保存一次整个文件，最后一个field写完时文件完整
    template<typename T>
    void write_data_nektarpp(param_class<T> &params,const string &field)
    {
        auto &header=params.header;
        uint64_t element_id=0;
        string text;
        char buffer[64];
        for (auto *piece=nektarpp_first_piece(*header.header_doc);piece;piece=piece->NextSiblingElement("Piece"),element_id++)
        {
            auto *array=nektarpp_field_array(piece,field);
            bool is_float32=array->Attribute("type","Float32");
            text="\n";
            for (uint32_t point_id=0;point_id<header.element_size;point_id++)
            {
                T value=params.decompressed_data[element_id*header.element_size+point_id];
                auto [end,error]=is_float32?to_chars(buffer,buffer+64,static_cast<float>(value),chars_format::scientific):to_chars(buffer,buffer+64,static_cast<double>(value),chars_format::scientific);
                text.append(buffer,end);
                text+=' ';
            }
            array->SetText(text.c_str());
        }
        string path=decompressed_file_path(params);
        if (header.header_doc->SaveFile(path.c_str())!=tinyxml2::XML_SUCCESS)
            throw runtime_error("写入解压文件失败: "+path);
    }

    //////// 入口 ////////

    // 读取指定field中参与压缩的element到params.data，调用前需分配好params.data
    template<typename T>
    void read_data(param_class<T> &params,const string &field)
    {
        if (params.format=="nekrs")
            read_data_nekrs(params,field);
        else if (params.format=="mfem")
            read_data_mfem(params,field);
        else if (params.format=="nektar++")
            read_data_nektarpp(params,field);
        else
            throw runtime_error("不支持的格式");
    }

    // 把params.decompressed_data写进解压文件，调用前需确认writes_decompressed_file(params)
    template<typename T>
    void write_data(param_class<T> &params,const string &field)
    {
        if (params.format=="nekrs")
            write_data_nekrs(params,field);
        else if (params.format=="mfem")
            write_data_mfem(params,field);
        else if (params.format=="nektar++")
            write_data_nektarpp(params,field);
        else
            throw runtime_error("不支持的格式");
    }
}

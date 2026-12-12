#pragma once

#include <tinyxml2.h>
#include "io_common.tpp"

// Nektar++用FieldConvert导出的VTU文件。只在编译时开启MRCZ_WITH_NEKTARPP时包含
namespace mrcz
{
    // VTU文件中每个Piece是一个element，PointData里每个DataArray是一个field，值以文本形式保存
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
    void read_header_nektarpp(param_class<T> &params,const string &task)
    {
        auto &header=params.header;
        string header_path=header_input_path(params,task);
        header.header_doc=make_shared<tinyxml2::XMLDocument>();
        if (header.header_doc->LoadFile(header_path.c_str())!=tinyxml2::XML_SUCCESS)
            throw runtime_error("无法读取VTU文件: "+header_path);
        auto *Piece_node=nektarpp_first_piece(*header.header_doc);
        uint32_t num_cells=0;
        Piece_node->QueryUnsignedAttribute("NumberOfPoints",&header.element_size);
        Piece_node->QueryUnsignedAttribute("NumberOfCells",&num_cells);
        // 根据点数和cell数判断element是2D还是3D：每边a个点的element有(a-1)^2或(a-1)^3个cell
        double a_dim2=pow(static_cast<double>(header.element_size),1.0/2);
        double a_dim3=pow(static_cast<double>(header.element_size),1.0/3);
        double ratio_dim2=abs(log((a_dim2-1)*(a_dim2-1)/num_cells));
        double ratio_dim3=abs(log((a_dim3-1)*(a_dim3-1)*(a_dim3-1)/num_cells));
        if (ratio_dim2<ratio_dim3)
            header.file_element_shape={static_cast<uint32_t>(round(a_dim2)),static_cast<uint32_t>(round(a_dim2)),1};
        else
            header.file_element_shape={static_cast<uint32_t>(round(a_dim3)),static_cast<uint32_t>(round(a_dim3)),static_cast<uint32_t>(round(a_dim3))};
        header.c_element_shape={header.file_element_shape[2],header.file_element_shape[1],header.file_element_shape[0]};
        //////// 生成all_fields_in_file，word size取所有field中最大的 ////////
        header.word_size=0;
        auto *PointData_node=Piece_node->FirstChildElement("PointData");
        for (auto *DataArray_node=PointData_node->FirstChildElement("DataArray");DataArray_node;DataArray_node=DataArray_node->NextSiblingElement("DataArray"))
        {
            string data_type=DataArray_node->Attribute("type");
            if (data_type=="Float32")
                header.word_size=max<uint8_t>(header.word_size,4);
            else if (data_type=="Float64")
                header.word_size=max<uint8_t>(header.word_size,8);
            else
                throw runtime_error("不支持的VTU数据类型: "+data_type);
            string data_name=DataArray_node->Attribute("Name");
            if (find(params.all_fields_in_file.begin(),params.all_fields_in_file.end(),data_name)==params.all_fields_in_file.end())
                params.all_fields_in_file.push_back(data_name);
        }
        //////// 去掉数值，只保留VTU结构，解压时再把数值填回去 ////////
        header.file_element_num=0;
        for (;Piece_node;Piece_node=Piece_node->NextSiblingElement("Piece"))
        {
            PointData_node=Piece_node->FirstChildElement("PointData");
            for (auto *DataArray_node=PointData_node->FirstChildElement("DataArray");DataArray_node;DataArray_node=DataArray_node->NextSiblingElement("DataArray"))
                DataArray_node->DeleteChildren();
            header.file_element_num++;
        }
        if (params.all_fields_to_process)
            params.fields_to_process=params.all_fields_in_file;
        set_element_range(params,task);
    }

    template<typename T>
    void save_header_and_element_map_nektarpp(param_class<T> &params,const string &task)
    {
        auto &doc=*params.header.header_doc;
        if (task=="compress")
        {
            if (doc.SaveFile((compressed_path_prefix(params)+"_header.mrcz").c_str())!=tinyxml2::XML_SUCCESS)
                throw runtime_error("无法写入header: "+compressed_path_prefix(params)+"_header.mrcz");
            return;
        }
        // 解压文件只保留所选的element和field：删掉范围外的Piece，以及剩下的Piece中没选的DataArray
        unordered_set<string> selected(params.fields_to_process.begin(),params.fields_to_process.end());
        auto *piece=nektarpp_first_piece(doc);
        for (uint64_t element_id=0;piece;element_id++)
        {
            auto *next_piece=piece->NextSiblingElement("Piece");
            if (element_id<params.element_begin_index or element_id>=params.element_end_index)
                piece->Parent()->DeleteChild(piece);
            else if (auto *point_data=piece->FirstChildElement("PointData"))
                for (auto *array=point_data->FirstChildElement("DataArray");array;)
                {
                    auto *next_array=array->NextSiblingElement("DataArray");
                    const char *name=array->Attribute("Name");
                    if (!name or !selected.count(name))
                        point_data->DeleteChild(array);
                    array=next_array;
                }
            piece=next_piece;
        }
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
}

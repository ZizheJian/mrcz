#pragma once

#include <mfem.hpp>
#include "io_common.tpp"

// MFEM GridFunction文本文件（.gf），需要配合网格文件读取。只在编译时开启MRCZ_WITH_MFEM时包含
namespace mrcz
{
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

    // 用header和dof_num个0拼出gf文本。读进GridFunction后得到和原文件相同的finite element space，数据都是0，用在手头没有原始gf文件的时候
    inline string mfem_placeholder_gf(const string &original_header,uint64_t dof_num)
    {
        string text=original_header+"\n";
        text.reserve(text.size()+2*dof_num);
        for (uint64_t i=0;i<dof_num;i++)
            text+="0\n";
        return text;
    }

    template<typename T>
    void read_header_mfem(param_class<T> &params,const string &task)
    {
        auto &header=params.header;
        //////// 读取gf文件的开头，到第一个空行为止 ////////
        ifstream gf_file(header_input_path(params,task));
        header.original_header="";
        string line;
        while (getline(gf_file,line))
        {
            if (all_of(line.begin(),line.end(),[](char c){return isspace(c);}))
                break;
            header.original_header+=line+"\n";
        }
        gf_file.close();
        // 压缩时在header文件最后一行记录了dof数量，解压时去掉这一行
        if (task=="decompress")
        {
            uint32_t lastn=header.original_header.rfind('\n');
            uint32_t last2n=header.original_header.rfind('\n',lastn-1);
            string last_line=header.original_header.substr(last2n+1,lastn-last2n-1);
            if (last_line.rfind("DofNum=",0)==0)
                header.dof_num=stoll(last_line.substr(7));
            header.original_header=header.original_header.substr(0,last2n+1);
        }
        //////// 读取mfem的一些信息 ////////
        // 压缩时用原始gf文件构造GridFunction。解压时可以没有原始文件，用header和dof数量拼出的占位gf构造同样的finite element space
        ifstream mesh_f(params.mesh_path);
        mfem::Mesh mesh(mesh_f,1,1);
        ifstream solution_file;
        stringstream placeholder_gf;
        if (task=="compress")
            solution_file.open(params.data_path);
        else
            placeholder_gf<<mfem_placeholder_gf(header.original_header,header.dof_num);
        mfem::GridFunction gf(&mesh,task=="compress"?static_cast<istream&>(solution_file):static_cast<istream&>(placeholder_gf));
        mfem::FiniteElementSpace *fes=gf.FESpace();
        const mfem::FiniteElement *fe=fes->GetFE(0);
        header.word_size=sizeof(mfem::real_t);
        printf("header.word_size=sizeof(mfem::real_t)=%d\n",header.word_size);
        uint32_t order=fe->GetOrder();
        int geometry=mesh.GetElementBaseGeometry(0);
        if (geometry==mfem::Geometry::SEGMENT)
            header.c_element_shape={order+1,1,1};
        else if (geometry==mfem::Geometry::SQUARE)
            header.c_element_shape={order+1,order+1,1};
        else if (geometry==mfem::Geometry::CUBE)
            header.c_element_shape={order+1,order+1,order+1};
        else
            throw runtime_error("不支持的element形状");
        header.file_element_shape=header.c_element_shape;
        printf("header.c_element_shape: %d %d %d\n",header.c_element_shape[0],header.c_element_shape[1],header.c_element_shape[2]);
        header.element_size=fe->GetDof();
        printf("header.element_size=fe->GetDof()=%d\n",header.element_size);
        if (header.element_size!=header.c_element_shape[0]*header.c_element_shape[1]*header.c_element_shape[2])
            throw runtime_error("element_size与c_element_shape不匹配");
        header.file_element_num=mesh.GetNE();
        printf("header.file_element_num=mesh.GetNE()=%ld\n",header.file_element_num);
        header.variables="";
        header.passive_scalar_num=0;
        header.endian_mode=0;
        header.dof_num=fes->GetNDofs();
        printf("header.dof_num=fes->GetNDofs()=%ld\n",header.dof_num);
        //////// 生成all_fields_in_file,fields_to_process ////////
        params.all_fields_in_file.push_back("no_name_field");
        params.fields_to_process=params.all_fields_in_file;
        set_element_range(params,task);
    }

    // 只需要写header，没有element map
    template<typename T>
    void save_header_and_element_map_mfem(param_class<T> &params,const string &task)
    {
        if (task!="compress")
            return;
        ofstream header_file(compressed_path_prefix(params)+"_header.mrcz");
        header_file<<params.header.original_header<<"DofNum="<<params.header.dof_num<<"\n";
    }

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
        // 用占位gf构造GridFunction，只是为了得到和原文件相同的finite element space
        stringstream placeholder_gf(mfem_placeholder_gf(header.original_header,header.dof_num));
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
}

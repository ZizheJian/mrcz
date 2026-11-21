#pragma once

#include <marin_dlt_truncation.hpp>
#include "../mrcz_core/mrcz.hpp"

// Marin et al. 2016的DLT截断压缩器（见third_party/marin_dlt_truncation）。误差阈值epsilon取abs_eb，约束的是每个element按体积平均的L2误差，不保证单点误差
namespace mrcz
{
    template<typename T>
    marin_dlt_truncation::element_transform<T> make_marin_transform(const param_class<T> &params)
    {
        auto &shape=params.header.c_element_shape;
        return marin_dlt_truncation::element_transform<T>({shape[0],shape[1],shape[2]});
    }

    // 读取参与压缩的element的节点坐标，计算每个节点的Jacobian。文件里没有坐标时返回空数组，表示按Jacobian为常数处理
    template<typename T>
    vector<T> marin_jacobian(param_class<T> &params,const marin_dlt_truncation::element_transform<T> &transform)
    {
        vector<string> names={"X","Y","Z"};
        names.resize(transform.dimension());
        if (params.format!="nekrs")
            return {};
        for (auto &name:names)
            if (find(params.all_fields_in_file.begin(),params.all_fields_in_file.end(),name)==params.all_fields_in_file.end())
                return {};
        uint64_t element_size=params.header.element_size,value_num=params.element_num_to_process*element_size;
        // read_data把field读进params.data，先把正在压缩的field换出来，读完坐标再换回去
        double read_start_time=omp_get_wtime();
        vector<T> field_values;
        field_values.swap(params.data);
        vector<vector<T>> coordinates;
        for (auto &name:names)
        {
            params.data.resize(value_num);
            read_data(params,name);
            coordinates.push_back(move(params.data));
            params.data=vector<T>();
        }
        params.data.swap(field_values);
        double compute_start_time=omp_get_wtime();
        vector<T> jacobian(value_num);
        #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
        for (uint64_t element_id=0;element_id<params.element_num_to_process;element_id++)
        {
            vector<const T*> element_coordinates;
            for (auto &coordinate:coordinates)
                element_coordinates.push_back(coordinate.data()+element_id*element_size);
            transform.jacobian(element_coordinates,jacobian.data()+element_id*element_size);
        }
        double end_time=omp_get_wtime();
        printf("Marin Jacobian time (offline)= %f seconds, of which reading coordinates= %f seconds, computing Jacobian= %f seconds\n",end_time-read_start_time,compute_start_time-read_start_time,end_time-compute_start_time);
        return jacobian;
    }

    template<typename T>
    void marin_compress(param_class<T> &params,string field)
    {
        auto &header=params.header;
        auto &partitions=params.partitions;
        uint32_t element_size=header.element_size;
        // 变换矩阵和Jacobian只依赖element形状和网格，在Nek5000中是运行时已有的量，算作离线开销，不计入压缩时间
        auto transform=make_marin_transform(params);
        vector<T> jacobian=marin_jacobian(params,transform);
        if (jacobian.empty())
            printf("Marin: 文件中没有节点坐标，按Jacobian为常数处理\n");
        T epsilon=params.abs_eb[field];
        vector<uint64_t> zero_num_by_partition(partitions.size(),0);
        double start_time=omp_get_wtime();
        #pragma omp parallel for schedule(static) num_threads(params.max_cpus)
        for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            auto &partition=partitions[partition_id];
            vector<T> coefficients(element_size),temp(element_size);
            vector<uint32_t> order;
            partition.compressed_bs.clear();
            marin_dlt_truncation::bit_writer writer(partition.compressed_bs);
            for (uint64_t element_id=partition.begin_index;element_id<partition.end_index;element_id++)
            {
                uint64_t begin=element_id*element_size;
                transform.forward(params.data.data()+begin,coefficients.data(),temp.data());
                zero_num_by_partition[partition_id]+=marin_dlt_truncation::truncate(coefficients.data(),jacobian.empty()?nullptr:jacobian.data()+begin,transform,epsilon,order);
                // 系数按原始数据的精度存储
                if (header.word_size==4)
                    marin_dlt_truncation::encode<float>(coefficients.data(),element_size,writer);
                else
                    marin_dlt_truncation::encode<double>(coefficients.data(),element_size,writer);
            }
            writer.finish();
        }
        double end_time=omp_get_wtime();
        uint64_t zero_num=accumulate(zero_num_by_partition.begin(),zero_num_by_partition.end(),uint64_t(0));
        printf("Compression time= %f seconds\n",end_time-start_time);
        printf("Marin zeroed coefficients= %.4f%%\n",100.0*zero_num/(params.element_num_to_process*element_size));
        printf("\033[91mField= %s, compression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),params.element_num_to_process*element_size*header.word_size/((end_time-start_time)*1024*1024*params.max_cpus));
    }
}

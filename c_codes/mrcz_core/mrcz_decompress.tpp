#pragma once

#include <phase_timer.hpp>

namespace mrcz
{
    template<typename T>
    template<bool measure_phase_time,bool ablation>
    void param_class<T>::decompress_mrcz(string field)
    {
        uint32_t n0=header.c_element_shape[0];
        uint32_t n1=header.c_element_shape[1];
        uint32_t n2=header.c_element_shape[2];
        uint32_t n12=n1*n2;
        uint32_t n012=n0*n1*n2;
        // 变换矩阵只依赖element形状和transform，在计时区间之前构造
        build_mrcz_transform();
        auto &inv_L0=inv_L[0];
        auto &inv_L1=inv_L[1];
        auto &inv_L2=inv_L[2];
        T coeff_eb=this->abs_eb[field]*coeff_eb_scale;
        double abs_eb=quantization_eb(field); // 残差量化用的误差界，和压缩时相同
        decompressed_data.resize(partitions.back().end_index*n012); // 只解压一部分partition时，输出只包含这些partition
        enum {zstd_phase,coeff_huffman_phase,residual_huffman_phase,coeff_reconstruct_phase,inverse_phase,residual_reconstruct_phase};
        phase_timer<measure_phase_time,6> timer({"Zstd","coefficient Huffman","residual Huffman","coefficient reconstruction","inverse","residual reconstruction"},partitions.size());
        vector<int32_t*> coeff_qb_by_thread(max_cpus,nullptr),err_qb_by_thread(max_cpus,nullptr);
        vector<uint64_t> qb_capacity_by_thread(max_cpus,0);
        double start_time=omp_get_wtime();
        #pragma omp parallel for schedule(static) num_threads(max_cpus)
        for (uint64_t partition_id=0;partition_id<partitions.size();partition_id++)
        {
            int thread_id=omp_get_thread_num();
            int32_t *&coeff_qb=coeff_qb_by_thread[thread_id];
            int32_t *&err_qb=err_qb_by_thread[thread_id];
            uint64_t &qb_capacity=qb_capacity_by_thread[thread_id];
            auto &partition=partitions[partition_id];
            uint64_t begin_index=partition.begin_index;
            uint64_t end_index=partition.end_index;
            uint64_t partition_element_num=end_index-begin_index;
            uint64_t partition_value_num=partition_element_num*n012;
            if (partition_value_num>qb_capacity)
            {
                delete[] coeff_qb;
                delete[] err_qb;
                coeff_qb=new int32_t[partition_value_num];
                err_qb=new int32_t[partition_value_num];
                qb_capacity=partition_value_num;
            }
            // 无损解压
            uint64_t huffman_bs_len=ZSTD_getFrameContentSize(partition.compressed_bs.data(),partition.compressed_bs.size());
            if (huffman_bs_len==ZSTD_CONTENTSIZE_ERROR or huffman_bs_len==ZSTD_CONTENTSIZE_UNKNOWN)
                throw runtime_error("MRCZ partition的Zstd数据损坏");
            vector<unsigned char> huffman_bs_vec(huffman_bs_len);
            timer.start(partition_id);
            if (ZSTD_decompress(huffman_bs_vec.data(),huffman_bs_len,partition.compressed_bs.data(),partition.compressed_bs.size())!=huffman_bs_len)
                throw runtime_error("ZSTD_decompress error in decompress()");
            timer.end_phase(partition_id,zstd_phase);
            const unsigned char *huffman_bs=huffman_bs_vec.data();
            lossless_decompress_coeff_qb<ablation>(0,partition_element_num,coeff_qb,huffman_bs,n012);
            timer.end_phase(partition_id,coeff_huffman_phase);
            fast_huffman_encoder_class<int32_t> err_encoder;
            err_encoder.load(huffman_bs);
            err_encoder.decode(huffman_bs,err_qb,partition_value_num);
            timer.end_phase(partition_id,residual_huffman_phase);

            // 然后重构剩余的数据
            vector<T> temp_element1(n012,0),temp_element2(n012,0);
            for (uint64_t element_id=begin_index;element_id<end_index;element_id++)
            {
                T *element=decompressed_data.data()+element_id*n012;
                uint64_t local_element_id=element_id-begin_index;
                int32_t *element_coeff_qb=coeff_qb+local_element_id*n012;
                int32_t *element_err_qb=err_qb+local_element_id*n012;
                timer.start(partition_id);
                for (uint32_t i=0;i<n012;i++)
                    temp_element1[i]=element_coeff_qb[i]*2*coeff_eb;
                timer.end_phase(partition_id,coeff_reconstruct_phase);
                inverse_transform(temp_element1,temp_element2,n0,n1,n2,n12,n012,inv_L0,inv_L1,inv_L2);
                timer.end_phase(partition_id,inverse_phase);
                for (uint32_t j=0;j<n012;j++)
                    element[j]=T(double(temp_element2[j])-2*abs_eb*element_err_qb[j]); // 用double重建，只在存成T时舍入一次
                timer.end_phase(partition_id,residual_reconstruct_phase);
            }
        }
        for (int thread_id=0;thread_id<max_cpus;thread_id++)
        {
            delete[] coeff_qb_by_thread[thread_id];
            delete[] err_qb_by_thread[thread_id];
        }
        double end_time=omp_get_wtime();
        timer.print("MRCZ decompression");
        printf("Decompression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, decompression bandwidth per cpu= %f MB/s\033[0m\n",field.c_str(),partitions.back().end_index*n012*header.word_size/((end_time-start_time)*1024*1024*max_cpus));
    }
}

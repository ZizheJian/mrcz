#pragma once

#include <phase_timer.hpp>

namespace mrcz
{
    template<typename T>
    template<bool measure_phase_time,bool ablation>
    void param_class<T>::compress_mrcz(string field)
    {
        uint32_t n0=header.c_element_shape[0];
        uint32_t n1=header.c_element_shape[1];
        uint32_t n2=header.c_element_shape[2];
        uint32_t n12=n1*n2;
        uint32_t n012=n0*n1*n2;
        // 变换矩阵只依赖element形状和transform，在计时区间之前构造
        build_mrcz_transform();
        auto &L0=L[0];
        auto &L1=L[1];
        auto &L2=L[2];
        auto &inv_L0=inv_L[0];
        auto &inv_L1=inv_L[1];
        auto &inv_L2=inv_L[2];
        T coeff_eb=this->abs_eb[field]*coeff_eb_scale;
        double abs_eb=quantization_eb(field); // 残差量化用的误差界，留出了舍入的余量
        T inv_2_coeff_eb=1/(2*coeff_eb);
        double inv_2_eb=1/(2*abs_eb);
        enum {forward_phase,coeff_quant_phase,inverse_phase,residual_quant_phase,coeff_huffman_phase,residual_huffman_phase,zstd_phase};
        phase_timer<measure_phase_time,7> timer({"forward","coefficient quantization","inverse","residual quantization","coefficient Huffman","residual Huffman","Zstd"},partitions.size());
        vector<uint64_t> coeff_zstd_bytes_by_partition(if_analyze_mrcz_stream_sizes?partitions.size():0,0),residual_zstd_bytes_by_partition(if_analyze_mrcz_stream_sizes?partitions.size():0,0);
        // 每个线程复用自己的QB缓冲区，只在遇到更大的partition时重新分配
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
            timer.start(partition_id);
            vector<T> temp_element1(n012,0),temp_element2(n012,0);
            for (uint64_t element_id=begin_index;element_id<end_index;element_id++)
            {
                T *element=data.data()+element_id*n012;
                uint64_t local_element_id=element_id-begin_index;
                int32_t *element_coeff_qb=coeff_qb+local_element_id*n012;
                int32_t *element_err_qb=err_qb+local_element_id*n012;
                timer.start(partition_id);
                forward_transform(temp_element1,temp_element2,element,n0,n1,n2,n12,n012,L0,L1,L2);
                timer.end_phase(partition_id,forward_phase);
                quantize_and_overwrite_array(temp_element1.data(),element_coeff_qb,n012,coeff_eb,inv_2_coeff_eb);
                timer.end_phase(partition_id,coeff_quant_phase);
                inverse_transform(temp_element1,temp_element2,n0,n1,n2,n12,n012,inv_L0,inv_L1,inv_L2);
                timer.end_phase(partition_id,inverse_phase);
                quantize_array(temp_element2.data(),element,element_err_qb,n012,inv_2_eb);
                timer.end_phase(partition_id,residual_quant_phase);
            }
            // 无损压缩
            // Huffman编码器按顺序直接写字节，缓冲区不需要先清零。不清零也避免了操作系统为整块缓冲区分配内存页
            auto huffman_bs_buffer=make_unique_for_overwrite<unsigned char[]>(2*n012*(end_index-begin_index)*sizeof(int64_t));
            unsigned char *huffman_bs=huffman_bs_buffer.get();
            timer.start(partition_id);
            lossless_compress_coeff_qb<ablation>(0,partition_element_num,coeff_qb,huffman_bs,n012);
            timer.end_phase(partition_id,coeff_huffman_phase);
            uint64_t coeff_huffman_bs_len=huffman_bs-huffman_bs_buffer.get();
            fast_huffman_encoder_class<int32_t> err_encoder;
            err_encoder.preprocess_encode(err_qb,partition_value_num);
            err_encoder.save(huffman_bs);
            err_encoder.encode(err_qb,partition_value_num,huffman_bs);
            timer.end_phase(partition_id,residual_huffman_phase);
            uint64_t huffman_bs_len=huffman_bs-huffman_bs_buffer.get();
            if (if_analyze_mrcz_stream_sizes)
            {
                auto separately_compressed_size=[](const unsigned char *input,uint64_t input_size)
                {
                    vector<unsigned char> output(ZSTD_compressBound(input_size));
                    uint64_t output_size=ZSTD_compress(output.data(),output.size(),input,input_size,3);
                    if (ZSTD_isError(output_size))
                        throw runtime_error("ZSTD_compress error in MRCZ stream-size analysis");
                    return output_size;
                };
                coeff_zstd_bytes_by_partition[partition_id]=separately_compressed_size(huffman_bs_buffer.get(),coeff_huffman_bs_len);
                residual_zstd_bytes_by_partition[partition_id]=separately_compressed_size(huffman_bs_buffer.get()+coeff_huffman_bs_len,huffman_bs_len-coeff_huffman_bs_len);
            }
            uint64_t max_zstd_bs_len=ZSTD_compressBound(huffman_bs_len);
            partition.compressed_bs.resize(max_zstd_bs_len);
            timer.start(partition_id);
            uint64_t zstd_bs_len=ZSTD_compress(partition.compressed_bs.data(),max_zstd_bs_len,huffman_bs_buffer.get(),huffman_bs_len,3);
            timer.end_phase(partition_id,zstd_phase);
            if (ZSTD_isError(zstd_bs_len))
                throw runtime_error(string("ZSTD_compress error in MRCZ: ")+ZSTD_getErrorName(zstd_bs_len));
            partition.compressed_bs.resize(zstd_bs_len);
        }
        for (int thread_id=0;thread_id<max_cpus;thread_id++)
        {
            delete[] coeff_qb_by_thread[thread_id];
            delete[] err_qb_by_thread[thread_id];
        }
        double end_time=omp_get_wtime();
        if (if_analyze_mrcz_stream_sizes)
        {
            uint64_t coeff_zstd_bytes=accumulate(coeff_zstd_bytes_by_partition.begin(),coeff_zstd_bytes_by_partition.end(),uint64_t(0));
            uint64_t residual_zstd_bytes=accumulate(residual_zstd_bytes_by_partition.begin(),residual_zstd_bytes_by_partition.end(),uint64_t(0));
            double value_num=element_num_to_process*n012;
            double coeff_br=8*coeff_zstd_bytes/value_num;
            double residual_br=8*residual_zstd_bytes/value_num;
            printf("MRCZ stream bit rates: Field= %s, coefficient= %.15f, residual= %.15f, separately compressed total= %.15f bits/value\n",field.c_str(),coeff_br,residual_br,coeff_br+residual_br);
        }
        timer.print("MRCZ compression");
        printf("Compression time= %f seconds\n",end_time-start_time);
        printf("\033[91mField= %s, compression bandwidth per cpu= %f MB/s\n\033[0m",field.c_str(),element_num_to_process*n012*header.word_size/((end_time-start_time)*1024*1024*max_cpus));
    }

    // 正变换和逆变换都是依次沿三个维度做矩阵乘法。循环变量名是它代表的下标表达式，例如in12pjn2表示i*n12+j*n2，bn2pc表示b*n2+c
    template<typename T>
    inline void param_class<T>::forward_transform(vector<T> &temp_element1,vector<T> &temp_element2,T *element,uint32_t n0,uint32_t n1,uint32_t n2,uint32_t n12,uint32_t n012,
        vector<T> &L0,vector<T> &L1,vector<T> &L2)
    {
        T *temp1=temp_element1.data(),*temp2=temp_element2.data();
        T *l0=L0.data(),*l1=L1.data(),*l2=L2.data();
        memset(temp1,0,sizeof(T)*n012);
        for (uint32_t a=0;a<n0;a++)
        {
            T *input=element+a*n12;
            for (uint32_t i=0;i<n0;i++)
            {
                T *output=temp1+i*n12;
                T weight=l0[a*n0+i];
                for (uint32_t bn2pc=0;bn2pc<n1*n2;bn2pc++)
                    output[bn2pc]+=input[bn2pc]*weight;
            }
        }
        memset(temp2,0,sizeof(T)*n012);
        for (uint32_t in12=0;in12<n012;in12+=n12)
            for (uint32_t b=0;b<n1;b++)
            {
                T *input=temp1+in12+b*n2;
                for (uint32_t j=0;j<n1;j++)
                {
                    T *output=temp2+in12+j*n2;
                    T weight=l1[b*n1+j];
                    for (uint32_t c=0;c<n2;c++)
                        output[c]+=input[c]*weight;
                }
            }
        memset(temp1,0,sizeof(T)*n012);
        for (uint32_t in12pjn2=0;in12pjn2<n012;in12pjn2+=n2)
            for (uint32_t c=0;c<n2;c++)
            {
                T input=temp2[in12pjn2+c];
                T *output=temp1+in12pjn2;
                T *weights=l2+c*n2;
                for (uint32_t k=0;k<n2;k++)
                    output[k]+=input*weights[k];
            }
    }

    template<typename T>
    inline void param_class<T>::inverse_transform(vector<T> &temp_element1,vector<T> &temp_element2,uint32_t n0,uint32_t n1,uint32_t n2,uint32_t n12,uint32_t n012,
        vector<T> &inv_L0,vector<T> &inv_L1,vector<T> &inv_L2)
    {
        T *temp1=temp_element1.data(),*temp2=temp_element2.data();
        T *l0=inv_L0.data(),*l1=inv_L1.data(),*l2=inv_L2.data();
        memset(temp2,0,sizeof(T)*n012);
        for (uint32_t in12pjn2=0;in12pjn2<n012;in12pjn2+=n2)
            for (uint32_t k=0;k<n2;k++)
            {
                T input=temp1[in12pjn2+k];
                T *output=temp2+in12pjn2;
                T *weights=l2+k*n2;
                for (uint32_t c=0;c<n2;c++)
                    output[c]+=input*weights[c];
            }
        memset(temp1,0,sizeof(T)*n012);
        for (uint32_t in12=0;in12<n012;in12+=n12)
            for (uint32_t j=0;j<n1;j++)
            {
                T *input=temp2+in12+j*n2;
                for (uint32_t b=0;b<n1;b++)
                {
                    T *output=temp1+in12+b*n2;
                    T weight=l1[j*n1+b];
                    for (uint32_t c=0;c<n2;c++)
                        output[c]+=input[c]*weight;
                }
            }
        memset(temp2,0,sizeof(T)*n012);
        for (uint32_t i=0;i<n0;i++)
        {
            T *input=temp1+i*n12;
            for (uint32_t a=0;a<n0;a++)
            {
                T *output=temp2+a*n12;
                T weight=l0[i*n0+a];
                for (uint32_t bn2pc=0;bn2pc<n12;bn2pc++)
                    output[bn2pc]+=input[bn2pc]*weight;
            }
        }
    }
}

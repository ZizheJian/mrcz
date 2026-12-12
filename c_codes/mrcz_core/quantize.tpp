#pragma once

namespace mrcz
{
    // 量化系数：qb=round(data/(2*eb))，并把data替换成量化后的值qb*2*eb
    template<typename T>
    inline void param_class<T>::quantize_and_overwrite_array(T *data,int32_t *qb,uint32_t size,T eb,T inv_2_eb)
    {
        for (uint32_t i=0;i<size;i++)
        {
            qb[i]=static_cast<int32_t>(round(data[i]*inv_2_eb));
            data[i]=qb[i]*2*eb;
        }
    }

    // 量化残差：qb=round((pred-truth)/(2*eb))，用double算，见quantization_eb
    template<typename T>
    inline void param_class<T>::quantize_array(T *pred,T *truth,int32_t *qb,uint32_t size,double inv_2_eb)
    {
        for (uint32_t i=0;i<size;i++)
            qb[i]=static_cast<int32_t>(round((double(pred[i])-double(truth[i]))*inv_2_eb));
    }
}

#pragma once

#include <cstddef>
#include <vector>

// QoZ和SZ3的头文件有同名定义，不能放在同一个编译单元里。QoZ单独编译成这个桥接库，压缩程序只通过下面四个函数调用它
namespace mrcz
{
    void qoz_compress_nd(const float *data,const std::vector<size_t> &dims,double abs_eb,std::vector<unsigned char> &compressed);
    void qoz_compress_nd(const double *data,const std::vector<size_t> &dims,double abs_eb,std::vector<unsigned char> &compressed);

    void qoz_decompress_nd(const unsigned char *compressed,size_t compressed_size,float *data);
    void qoz_decompress_nd(const unsigned char *compressed,size_t compressed_size,double *data);
}

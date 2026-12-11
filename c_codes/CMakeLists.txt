cmake_minimum_required(VERSION 3.18)
project(mrcz LANGUAGES CXX)

find_package(OpenMP REQUIRED COMPONENTS CXX)

# 默认只支持NekRS格式。MFEM格式需要先编译MFEM本身（很慢），Nektar++格式需要tinyxml2，用到时再打开
option(MRCZ_WITH_MFEM "Support the MFEM GridFunction format" OFF)
option(MRCZ_WITH_NEKTARPP "Support the Nektar++ VTU format" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build shared libraries" FORCE)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(BUILD_TESTING OFF CACHE BOOL "Build third-party tests" FORCE)
set(BUILD_UTILITIES OFF CACHE BOOL "Build third-party utilities" FORCE)
set(ZSTD_BUILD_PROGRAMS OFF CACHE BOOL "Build Zstd command-line programs" FORCE)
set(ZSTD_BUILD_SHARED OFF CACHE BOOL "Build shared Zstd library" FORCE)
set(ZSTD_BUILD_STATIC ON CACHE BOOL "Build static Zstd library" FORCE)
set(tinyxml2_BUILD_TESTING OFF CACHE BOOL "Build tinyxml2 tests" FORCE)
set(BUILD_SZ3_BINARY OFF CACHE BOOL "Build SZ3 command-line and C API tools" FORCE)
set(SZ3_USE_BUNDLED_ZSTD OFF CACHE BOOL "Use SZ3 bundled Zstd" FORCE)
set(SZ_FIND_DEPS ON CACHE BOOL "Use system dependencies for SZ2" FORCE)
set(BUILD_SZ_EXAMPLES OFF CACHE BOOL "Build SZ2 examples" FORCE)
set(BUILD_TESTS OFF CACHE BOOL "Build SZ2 tests" FORCE)
set(BUILD_OPENMP OFF CACHE BOOL "Build SZ2 internal OpenMP" FORCE)

set(SPERR_INSTALL_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../install/sperr_install")
set(MFEM_INSTALL_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../install/mfem_install")
set(MGARD_INSTALL_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../install/mgard_install")
if(MRCZ_WITH_MFEM)
    find_package(MFEM CONFIG REQUIRED PATHS "${MFEM_INSTALL_PATH}/lib/cmake/mfem" NO_DEFAULT_PATH)
endif()

add_subdirectory(../third_party/parsers/c_codes ${CMAKE_BINARY_DIR}/parsers_build)
add_subdirectory(../third_party/get_max_cpus/c_codes ${CMAKE_BINARY_DIR}/get_max_cpus_build)
add_subdirectory(../third_party/phase_timer/c_codes ${CMAKE_BINARY_DIR}/phase_timer_build)
add_subdirectory(../third_party/marin_dlt_truncation/c_codes ${CMAKE_BINARY_DIR}/marin_dlt_truncation_build)
add_subdirectory(../third_party/zstd ${CMAKE_BINARY_DIR}/zstd_build)
add_library(PkgConfig::ZSTD ALIAS libzstd_static)
find_package(mgard CONFIG REQUIRED PATHS "${MGARD_INSTALL_PATH}/lib64/cmake/mgard" NO_DEFAULT_PATH)
if(MRCZ_WITH_NEKTARPP)
    add_subdirectory(../third_party/tinyxml2 ${CMAKE_BINARY_DIR}/tinyxml2_build)
endif()
add_subdirectory(mrcz_core)
add_subdirectory(../third_party/zfp ${CMAKE_BINARY_DIR}/zfp_build)
add_subdirectory(../third_party/SZ3 ${CMAKE_BINARY_DIR}/sz3_build EXCLUDE_FROM_ALL)
add_subdirectory(../third_party/SZ2 ${CMAKE_BINARY_DIR}/sz2_build EXCLUDE_FROM_ALL)

add_library(mrcz_qoz_bridge STATIC qoz_impl/qoz_bridge.cpp)
target_include_directories(mrcz_qoz_bridge SYSTEM PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../third_party/QoZ/include)
target_compile_definitions(mrcz_qoz_bridge PRIVATE QoZ_DEBUG_TIMINGS=0)
target_link_libraries(mrcz_qoz_bridge PRIVATE libzstd_static OpenMP::OpenMP_CXX)

function(add_mrcz_executable target source)
    add_executable(${target} ${source})
    target_include_directories(${target} SYSTEM PRIVATE ${SPERR_INSTALL_PATH}/include)
    target_include_directories(${target} SYSTEM PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../third_party/SZ3/include
        ${CMAKE_BINARY_DIR}/sz3_build/include
        ${CMAKE_CURRENT_SOURCE_DIR}/../third_party/SZ2/sz/include)
    # 浮点运算严格按源码顺序：-ffp-contract=off不把乘加合并成FMA，也不用-ffast-math重排运算，这样解压逐位重现压缩时的运算。
    # -fno-math-errno和-fno-trapping-math不改变计算结果，只让编译器能向量化，压缩速度和-Ofast相同
    target_compile_options(${target} PRIVATE -Wall -O3 -ffp-contract=off -fno-math-errno -fno-trapping-math -march=native -Wno-dangling-else)
    target_link_libraries(${target} PRIVATE mrcz::mrcz parsers zfp SZ3 SZ mrcz_qoz_bridge mgard::mgard marin_dlt_truncation ${SPERR_INSTALL_PATH}/lib64/libSPERR.a)
endfunction()

add_mrcz_executable(mrcz_compress compress.cpp)
add_mrcz_executable(mrcz_decompress decompress.cpp)

install(TARGETS mrcz_compress mrcz_decompress DESTINATION bin)

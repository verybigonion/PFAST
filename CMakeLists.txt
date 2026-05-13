CMAKE_MINIMUM_REQUIRED(VERSION 3.10)

PROJECT(PFAST_lib)

FIND_PACKAGE(CUDA REQUIRED)
FIND_PACKAGE(MPI REQUIRED)

# C++标准
SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++17")
SET(CUDA_NVCC_FLAGS ${CUDA_NVCC_FLAGS};-gencode arch=compute_86, code=sm_86;-std=c++17;)
#include路径
INCLUDE_DIRECTORIES(./include
    /usr/local/cuda/include
    /usr/local/cuda/samples/common/inc
)

# lib路径
LINK_DIRECTORIES(/usr/lib
    /usr/local/lib
    /usr/local/cuda/lib64
)
# libtorch路径
set(CMAKE_PREFIX_PATH /home/ubuntu/Softwares/libtorch)
find_package(Torch REQUIRED)

# source文件
set(SOURCE_FILES
    src/fftn.cpp
    src/RT_PFAST2D.cpp
    src/Net.cpp
)

# 可执行文件
CUDA_ADD_EXECUTABLE(PFAST_run ${SOURCE_FILES})

target_compile_definitions(PFAST_run PRIVATE
	#    NoInverse
   _FILE_OFFSET_BITS=64
)

# # 可执行文件
# CUDA_ADD_EXECUTABLE(PFAST_run_inv ${SOURCE_FILES})

# target_compile_definitions(PFAST_run_inv PRIVATE
	#    NoInverse
#    _FILE_OFFSET_BITS=64
# )

# 链接外部库 + libtorch
TARGET_LINK_LIBRARIES(PFAST_run 
    MPI::MPI_CXX 
    cudart 
    cufft
    "${TORCH_LIBRARIES}"
)

#pragma once
// Error handling and owned device allocations.
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <string>
#include <vector>
#include <stdexcept>
static thread_local std::string error_message;
static void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
static void bk(cublasStatus_t e){if(e!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS error "+std::to_string(e));}
static int blocks(int n){return (n+127)/128;}
struct Arena {
 std::vector<void*> allocations;
 template<class T>T* alloc(size_t n){T*p=nullptr;if(n){ck(cudaMalloc((void**)&p,n*sizeof(T)));allocations.push_back(p);ck(cudaMemset(p,0,n*sizeof(T)));}return p;}
 template<class T>T* upload(const std::vector<T>&h){T*p=alloc<T>(h.size());if(!h.empty())ck(cudaMemcpy(p,h.data(),h.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
 ~Arena(){for(void*p:allocations)cudaFree(p);}
};

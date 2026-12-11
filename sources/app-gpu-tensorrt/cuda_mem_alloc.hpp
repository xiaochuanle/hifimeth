#pragma once

#include <common/hbn_aux.hpp>
#include <cuda_runtime.h>
#include <sys/resource.h>

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cerrno>

BEGIN_NAME_SPACE(__ns_5mc_call)

void cuda_malloc_host_safe(void** ptr, size_t num_bytes);
void cuda_malloc_safe(void** ptr, size_t num_bytes);

void alloc_inference_mem(int cpg_kmer_size, int cpg_samples_per_batch,
    int chg_kmer_size, int chg_samples_per_batch,
    int chh_kmer_size, int chh_samples_per_batch,
    int features_per_base,
    void** p_host_features,
    void** p_host_logits,
    void** p_device_features,
    void** p_device_logits);

END_NAME_SPACE(__ns_5mc_call)
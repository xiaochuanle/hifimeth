#include "cuda_mem_alloc.hpp"

#include <cuda_fp16.h>
#include <algorithm>
#include <sstream>

BEGIN_NAME_SPACE(__ns_5mc_call)

void cuda_malloc_host_safe(void** ptr, size_t num_bytes)
{
    if (!ptr) {
        HBN_ERR("ptr is nullptr");
    }
    *ptr = nullptr;

    /// 1. 检查并尝试自动调整 RLIMIT_MEMLOCK
    struct rlimit limit{};
    if (getrlimit(RLIMIT_MEMLOCK, &limit) != 0) {
        HBN_ERR("Could not query RLIMIT_MEMLOCK: %s", std::strerror(errno));
    }

    // 检查当前软限制是否足够
    if (limit.rlim_cur != RLIM_INFINITY && static_cast<uint64_t>(limit.rlim_cur) < num_bytes) {
        
        // 检查硬限制是否允许调高：硬限制是无限大，或者硬限制大于所需字节数
        bool hard_limit_sufficient = (limit.rlim_max == RLIM_INFINITY) || 
                                     (static_cast<uint64_t>(limit.rlim_max) >= num_bytes);

        if (hard_limit_sufficient) {
            // 【核心优化】：尝试在程序内部自动将软限制提高到硬限制（免除用户手动操作）
            struct rlimit new_limit = limit;
            new_limit.rlim_cur = limit.rlim_max; // 调至允许的最大值

            if (setrlimit(RLIMIT_MEMLOCK, &new_limit) == 0) {
                // 提升成功，更新本地 limit 记录，继续执行分配
                limit = new_limit;
            } else {
                // 如果自动提升由于特殊权限失败，再提示用户手动修改
                std::ostringstream os;
                os << "[FATAL] Insufficient RLIMIT_MEMLOCK (failed to auto-increase).\n"
                   << "    Required: " << num_bytes << " bytes\n"
                   << "    Current Soft Limit: " << limit.rlim_cur << " bytes\n"
                   << "    Hard Limit: " << (limit.rlim_max == RLIM_INFINITY ? "unlimited" : std::to_string(limit.rlim_max)) << "\n"
                   << "    Please run:\n"
                   << "        ulimit -l unlimited\n\n";
                fprintf(stderr, "%s", os.str().c_str());
                abort();
            }
        } else {
            // 硬限制本身不足，必须由管理员修改系统配置
            std::ostringstream os;
            os << "[FATAL] Insufficient RLIMIT_MEMLOCK\n"
               << "    Required: " << num_bytes << " bytes\n"
               << "    Soft Limit (rlim_cur): " << limit.rlim_cur << " bytes\n"
               << "    Hard Limit (rlim_max): " << limit.rlim_max << " bytes\n"
               << "    The system hard limit is too small.\n"
               << "    Please ask system administrator to add to /etc/security/limits.conf:\n"
               << "        * soft memlock unlimited\n"
               << "        * hard memlock unlimited\n\n";
            fprintf(stderr, "%s", os.str().c_str());
            abort();
        }
    }

    /// 2. 分配锁页内存
    const cudaError_t err = cudaMallocHost(ptr, num_bytes);
    if (err != cudaSuccess) {
        std::ostringstream os;
        os << "[FATAL] cudaMallocHost() failed\n"
           << "    Requested memory: " << num_bytes << " bytes\n"
           << "    CUDA error: " << cudaGetErrorName(err) << "\n"
           << "    CUDA message: " << cudaGetErrorString(err) << "\n"
           << "    The program must terminate here because pinned host memory\n"
           << "    allocation is required by this application.\n\n";
        fprintf(stderr, "%s", os.str().c_str());
        abort();
    }
}

void cuda_malloc_safe(void** ptr, size_t num_bytes)
{
    if (!ptr) HBN_ERR("ptr is nullptr");
    *ptr = nullptr;
    const cudaError_t err = cudaMalloc(ptr, num_bytes);
    if (err != cudaSuccess) {
        size_t free_bytes = 0, total_bytes = 0;
        cudaMemGetInfo(&free_bytes, &total_bytes);
        std::ostringstream os;
        os << "[FATAL] cudaMalloc() failed.\n"
           << "    Requested memory: " << bytes_to_datasize(num_bytes) << "\n"
           << "    Free GPU memory: " << bytes_to_datasize(free_bytes) << "\n"
           << "    Total GPU memory: " << bytes_to_datasize(total_bytes) << "\n"
           << "    CUDA error: " << cudaGetErrorName(err) << "\n"
           << "    CUDA message: " << cudaGetErrorString(err) << "\n"
           << "    Untable to continue because device memory\n"
           << "    allocation is required by this application\n";
        fprintf(stderr, "%s", os.str().c_str());
        abort();
    }
}

void alloc_inference_mem(int cpg_kmer_size, int cpg_samples_per_batch,
    int chg_kmer_size, int chg_samples_per_batch,
    int chh_kmer_size, int chh_samples_per_batch,
    int features_per_base,
    void** p_host_features,
    void** p_host_logits,
    void** p_device_features,
    void** p_device_logits)
{
    // 指针合法性校验
    hbn_assert(p_host_features != nullptr);
    hbn_assert(p_host_logits != nullptr);
    hbn_assert(p_device_features != nullptr);
    hbn_assert(p_device_logits != nullptr);

    // 1. 获取三者中最大的 kmer 大小
    int max_kmer_size = std::max({cpg_kmer_size, chg_kmer_size, chh_kmer_size});
    int max_samples_per_batch = std::max({cpg_samples_per_batch, chg_samples_per_batch, chh_samples_per_batch});
    hbn_assert(max_kmer_size > 0);
    hbn_assert(max_samples_per_batch > 0);
    hbn_assert(features_per_base > 0);

    // 2. 计算最大输入 features 所需字节数 (FP16 / __half)
    size_t max_features_per_batch = static_cast<size_t>(max_samples_per_batch) 
                                  * static_cast<size_t>(max_kmer_size) 
                                  * static_cast<size_t>(features_per_base);
    size_t input_bytes = max_features_per_batch * sizeof(__half);

    // 3. 计算输出 logits 所需字节数（二分类模型输出固定为 2）
    size_t logits_per_batch = static_cast<size_t>(max_samples_per_batch) * 2;
    size_t output_bytes = logits_per_batch * sizeof(__half);

    // 4. 分配 Host 端锁页内存 (Pinned Memory，支持高效异步 DMA 拷贝)
    cuda_malloc_host_safe(p_host_features, input_bytes);
    cuda_malloc_host_safe(p_host_logits, output_bytes);

    // 5. 分配 Device 端显存
    cuda_malloc_safe(p_device_features, input_bytes);
    cuda_malloc_safe(p_device_logits, output_bytes);
}

END_NAME_SPACE(__ns_5mc_call)
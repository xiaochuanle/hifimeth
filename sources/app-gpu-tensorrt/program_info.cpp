#include "program_info.hpp"

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <sstream>
#include <thread>
#include <cuda_runtime.h>
#include <NvInfer.h>
#include <sys/utsname.h>
#include <sys/sysinfo.h>

// 引入相关的生物信息与底层依赖库头文件
#include <htslib/hts.h>
#include <common/get_core_count.hpp>
#include "program_info.hpp"

using namespace std;

extern "C"
size_t getMemorySizeBytes();
extern "C" size_t getPeakRSS();

static double hbn_time_diff(const struct timeval* begin, const struct timeval* end)
{
    double d = end->tv_sec - begin->tv_sec;
    d += 1.0 * (end->tv_usec - begin->tv_usec) / 1e6;
    return d;
}

HbnProgramInfo::~HbnProgramInfo() {
    gettimeofday(&M_end, NULL);
    double dur = hbn_time_diff(&M_begin, &M_end);
    size_t peak_ram = getPeakRSS();
    string size = bytes_to_datasize(peak_ram);
    fprintf(stderr, "\n\n");
    fprintf(stderr, "%s Wallclock time: %.2f seconds.\n", M_program.c_str(), dur);
    fprintf(stderr, "%s Peak RAM usage: %s\n", M_program.c_str(), size.c_str());
}

// 外部依赖声明
extern "C" size_t getMemorySizeBytes();
extern std::string bytes_to_datasize(size_t bytes);

namespace {

// 根据显卡计算能力计算单个 SM 包含的 CUDA 核心数
int get_cores_per_sm(int major, int minor) {
    switch ((major << 4) + minor) {
        case 0x70: case 0x72: return 64;   // Volta (V100 等)
        case 0x75: return 64;               // Turing (RTX 20xx, T4)
        case 0x80: return 64;               // Ampere (A100)
        case 0x86: case 0x87: return 128;  // Ampere (RTX 30xx)
        case 0x89: return 128;              // Ada Lovelace (RTX 40xx, L40)
        case 0x90: return 128;              // Hopper (H100)
        default:   return 128;
    }
}

// 获取 NVIDIA 驱动真实版本字符串
std::string get_nvidia_driver_version_1() {
    std::ifstream file("/proc/driver/nvidia/version");
    if (!file.is_open()) return "Unknown";
    std::string line;
    if (std::getline(file, line)) {
        size_t pos = line.find("Kernel Module");
        if (pos != std::string::npos) {
            std::istringstream iss(line.substr(pos + 13));
            std::string ver;
            if (iss >> ver) return ver;
        }
    }
    return "Unknown";
}

std::string get_nvidia_driver_version()
{
    std::ifstream file("/proc/driver/nvidia/version");

    if (!file.is_open())
        return "Unknown";

    std::string line;

    if (!std::getline(file, line))
        return "Unknown";

    const size_t pos = line.find("NVRM version:");

    if (pos == std::string::npos)
        return "Unknown";

    // 从 "NVRM version:" 后面开始寻找第一个
    // 形如 x.y.z 的版本号。
    for (size_t i = pos + std::string("NVRM version:").size();
         i < line.size();
         ++i)
    {
        if (!std::isdigit(static_cast<unsigned char>(line[i])))
            continue;

        size_t j = i;

        // 第一段数字
        while (j < line.size() &&
               std::isdigit(static_cast<unsigned char>(line[j])))
        {
            ++j;
        }

        if (j >= line.size() || line[j] != '.')
            continue;

        ++j;

        // 第二段数字
        size_t second_begin = j;

        while (j < line.size() &&
               std::isdigit(static_cast<unsigned char>(line[j])))
        {
            ++j;
        }

        if (j == second_begin ||
            j >= line.size() ||
            line[j] != '.')
        {
            continue;
        }

        ++j;

        // 第三段数字
        size_t third_begin = j;

        while (j < line.size() &&
               std::isdigit(static_cast<unsigned char>(line[j])))
        {
            ++j;
        }

        if (j == third_begin)
            continue;

        return line.substr(i, j - i);
    }

    return "Unknown";
}

// 获取 CPU 具体的型号名称
std::string get_cpu_model_name() {
    std::ifstream file("/proc/cpuinfo");
    std::string line;
    while (std::getline(file, line)) {
        if (line.substr(0, 10) == "model name") {
            size_t colon = line.find(':');
            if (colon != std::string::npos) {
                std::string name = line.substr(colon + 2);
                size_t first = name.find_first_not_of(" \t");
                if (first != std::string::npos) return name.substr(first);
                return name;
            }
        }
    }
    return "Generic CPU";
}

// 从 /etc/os-release 获取如 "Ubuntu 22.04.4 LTS" 的具体发行版名称
std::string get_os_distribution_name() {
    std::ifstream file("/etc/os-release");
    if (!file.is_open()) return "Linux";
    std::string line;
    while (std::getline(file, line)) {
        // PRETTY_NAME 包含了最规范友好的全称，如 PRETTY_NAME="Ubuntu 22.04.4 LTS"
        if (line.rfind("PRETTY_NAME=", 0) == 0) {
            std::string name = line.substr(12);
            // 去掉可能包含的双引号
            if (name.front() == '"') name.erase(0, 1);
            if (!name.empty() && name.back() == '"') name.pop_back();
            return name;
        }
    }
    return "Linux";
}

} // namespace

void dump_system_info() {
    const std::string line_sep(78, '=');
    const std::string sub_sep(78, '-');
    const int key_width = 24;

    std::cerr << "\n" << line_sep << "\n";
    std::cerr << "               SYSTEM & ACCELERATOR & PROGRAM INFO\n";
    std::cerr << line_sep << "\n";

    // -------------------------------------------------------------
    // 1. 宿主机与硬件平台 (HOST PLATFORM)
    // -------------------------------------------------------------
    struct utsname os_info;
    std::string node_name = "Unknown";
    std::string os_str = "Linux";
    if (uname(&os_info) == 0) {
        node_name = os_info.nodename;
        os_str = std::string(os_info.sysname) + " " + os_info.release + " (" + os_info.machine + ")";
    }

    size_t sys_mem_bytes = getMemorySizeBytes();
    std::string sys_mem_str = bytes_to_datasize(sys_mem_bytes);
    int physical_threads = get_physical_core_count();
    int logical_threads  = std::thread::hardware_concurrency();

    std::cerr << "[HOST PLATFORM]\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Computer Node" 
              << ": " << node_name << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "OS Distribution" 
              << ": " << get_os_distribution_name() << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "OS & Kernel" 
              << ": " << os_str << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "CPU Model" 
              << ": " << get_cpu_model_name() << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Physical CPU Threads" 
              << ": " << physical_threads << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Logical CPU Threads" 
              << ": " << logical_threads << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Total System RAM" 
              << ": " << sys_mem_str << "\n";

    std::cerr << sub_sep << "\n";

    // -------------------------------------------------------------
    // 2. 软件驱动与加速库运行时 (SOFTWARE & RUNTIME)
    // -------------------------------------------------------------
    int driver_version = 0;
    int runtime_version = 0;
    cudaDriverGetVersion(&driver_version);
    cudaRuntimeGetVersion(&runtime_version);

    std::cerr << "[SOFTWARE & RUNTIME]\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "NVIDIA Driver" 
              << ": " << get_nvidia_driver_version() << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "CUDA Driver API" 
              << ": " << (driver_version / 1000) << "." << ((driver_version % 100) / 10) 
              << " (Code: " << driver_version << ")\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "CUDA Runtime" 
              << ": " << (runtime_version / 1000) << "." << ((runtime_version % 100) / 10) 
              << " (Code: " << runtime_version << ")\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "TensorRT Compile" 
              << ": " << NV_TENSORRT_MAJOR << "." << NV_TENSORRT_MINOR << "." 
              << NV_TENSORRT_PATCH << "." << NV_TENSORRT_BUILD << "\n";
    
    int trt_runtime_ver = getInferLibVersion();
    std::cerr << "  " << std::left << std::setw(key_width) << "TensorRT Runtime" 
              << ": " << (trt_runtime_ver / 1000) << "." << ((trt_runtime_ver % 1000) / 100) 
              << "." << (trt_runtime_ver % 100) << "\n";

    std::cerr << sub_sep << "\n";

    // -------------------------------------------------------------
    // 3. GPU 硬件拓扑与状态 (ACCELERATOR DEVICE)
    // -------------------------------------------------------------
    int device_count = 0;
    cudaError_t err = cudaGetDeviceCount(&device_count);

    if (err != cudaSuccess || device_count == 0) {
        std::cerr << "[ERROR] No CUDA-capable device detected! (Error: " 
                  << cudaGetErrorString(err) << ")\n";
    } else {
        int current_device = 0;
        cudaGetDevice(&current_device);

        for (int dev = 0; dev < device_count; ++dev) {
            cudaDeviceProp prop;
            cudaGetDeviceProperties(&prop, dev);

            cudaSetDevice(dev);
            size_t free_bytes = 0, total_bytes = 0;
            cudaMemGetInfo(&free_bytes, &total_bytes);

            double total_gib = (double)total_bytes / (1024 * 1024 * 1024);
            double free_gib  = (double)free_bytes / (1024 * 1024 * 1024);
            size_t total_mib = total_bytes / (1024 * 1024);
            
            int cores_per_sm = get_cores_per_sm(prop.major, prop.minor);
            int total_cores  = prop.multiProcessorCount * cores_per_sm;

            std::cerr << "[GPU DEVICE " << dev << (dev == current_device ? " (ACTIVE)]\n" : "]\n");
            std::cerr << "  " << std::left << std::setw(key_width) << "GPU Model" 
                      << ": " << prop.name << "\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "Compute Capability" 
                      << ": " << prop.major << "." << prop.minor << "\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "SM Count & Cores" 
                      << ": " << prop.multiProcessorCount << " SMs (~" << total_cores << " CUDA Cores)\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "GPU Memory (VRAM)" 
                      << ": " << total_mib << " MiB (" << std::fixed << std::setprecision(2) 
                      << free_gib << " GiB Free / " << total_gib << " GiB Total)\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "Memory Bus Width" 
                      << ": " << prop.memoryBusWidth << "-bit\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "L2 Cache Size" 
                      << ": " << (prop.l2CacheSize / (1024 * 1024)) << " MiB\n";
            std::cerr << "  " << std::left << std::setw(key_width) << "PCIe Address" 
                      << ": " << std::hex << std::setfill('0')
                      << std::setw(4) << prop.pciDomainID << ":"
                      << std::setw(2) << prop.pciBusID << ":"
                      << std::setw(2) << prop.pciDeviceID << std::dec << std::setfill(' ') << "\n";

            if (dev + 1 < device_count) {
                std::cerr << "  " << std::string(30, '.') << "\n";
            }
        }
        cudaSetDevice(current_device); // 恢复当前主卡绑定
    }

    std::cerr << sub_sep << "\n";

    // -------------------------------------------------------------
    // 4. 程序与依赖库信息 (PROGRAM INFO)
    // -------------------------------------------------------------

    std::cerr << "[PROGRAM INFO]\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Program Name" 
              << ": " << HBN_PACKAGE_NAME << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Program Version" 
              << ": " << HBN_PACKAGE_VERSION << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "htslib Version" 
              << ": " << hts_version() << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Description" 
              << ": Methylation states detection toolkit for HiFi reads\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "Contact" 
              << ": chenying2016@gmail.com\n";

    std::cerr << line_sep << "\n" << std::endl;
}
#include "program_info.hpp"

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <sstream>
#include <thread>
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
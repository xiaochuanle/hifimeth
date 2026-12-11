#include "mod_options.hpp"

#include <common/arg_parse.hpp>
#include <common/get_core_count.hpp>
#include "program_info.hpp"

#include <limits>
#include <iomanip>
#include <iostream>
#include <thread>
#include <iostream>
#include <string>
#include <sstream>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <sys/stat.h>
#include <unistd.h>

BEGIN_NAME_SPACE(__ns_5mc_call)

static constexpr int kMinReadSize = 1000;
static constexpr int kSampleBatchSize = 32;
static constexpr int kReadBatchSize = 10000;
static constexpr bool kKeepKinetics = false;
static constexpr int kNumThreads = 0;
static constexpr int kMaxNumThreads = std::numeric_limits<int>::max();

void parse_context_list(const char* ctx_list,
                        bool& enable_cpg,
                        bool& enable_chg,
                        bool& enable_chh)
{
    // Disable all methylation contexts by default.
    enable_cpg = false;
    enable_chg = false;
    enable_chh = false;

    if (ctx_list == nullptr || ctx_list[0] == '\0') {
        return;
    }

    std::string input(ctx_list);

    // Whitespace characters are not allowed.
    for (unsigned char c : input) {
        if (std::isspace(c)) {
            fprintf(stderr,
                    "[ERROR] Invalid context list: '%s'. "
                    "Whitespace characters are not allowed.\n",
                    ctx_list);
            std::exit(EXIT_FAILURE);
        }
    }

    // Empty context names are not allowed.
    if (input.front() == ':' ||
        input.back() == ':' ||
        input.find("::") != std::string::npos) {
        fprintf(stderr,
                "[ERROR] Invalid context list: '%s'. "
                "Empty context names are not allowed.\n",
                ctx_list);
        std::exit(EXIT_FAILURE);
    }

    std::stringstream ss(input);
    std::string token;

    while (std::getline(ss, token, ':')) {
        // Convert context name to uppercase.
        std::transform(token.begin(), token.end(), token.begin(),
            [](unsigned char c) {
                return std::toupper(c);
            });

        // Enable the corresponding methylation context.
        if (token == "CPG") {
            enable_cpg = true;
        } else if (token == "CHG") {
            enable_chg = true;
        } else if (token == "CHH") {
            enable_chh = true;
        } else {
            fprintf(stderr,
                    "[ERROR] Unknown methylation context: '%s'. "
                    "Only CpG, CHG, and CHH are supported.\n",
                    token.c_str());
            std::exit(EXIT_FAILURE);
        }
    }
}

// 辅助打印单条 Context 信息的函数
static void print_single_context_model(const char* model_dir, const char* context) {
    std::cout << "  " << std::left << std::setw(24) << (std::string(context) + " Model") << ": ";
    {
        std::string dir(model_dir ? model_dir : ".");
        // 处理结尾斜杠，保证拼接干净
        if (!dir.empty() && dir.back() != '/') {
            dir += '/';
        }
        std::string full_path = dir + context + "." + ".onnx";
        std::cout << full_path << std::endl;
    }
}

void print_model_paths(const char* model_dir,
                        bool& enable_cpg,
                        bool& enable_chg,
                        bool& enable_chh)
{
    if (enable_cpg) print_single_context_model(model_dir, "CpG");
    if (enable_chg) print_single_context_model(model_dir, "CHG");
    if (enable_chh) print_single_context_model(model_dir, "CHH");
}

std::string assemble_context_list(bool enable_cpg,
                        bool enable_chg,
                        bool enable_chh) 
{
    std::vector<std::string> tokens;

    if (enable_cpg) {
        tokens.push_back("CpG");
    }
    if (enable_chg) {
        tokens.push_back("CHG");
    }
    if (enable_chh) {
        tokens.push_back("CHH");
    }

    std::string result = "";
    for (size_t i = 0; i < tokens.size(); ++i) {
        result += tokens[i];
        if (i + 1 < tokens.size()) {
            result += ":";
        }
    }

    return result;
}

ModOptions::ModOptions()
{
    min_read_size = kMinReadSize;
    read_batch_size = kReadBatchSize;
    keep_kinetics = kKeepKinetics;
    cpg_sample_batch_size = kSampleBatchSize;
    chg_sample_batch_size = kSampleBatchSize;
    chh_sample_batch_size = kSampleBatchSize;
    enable_cpg = true;
    enable_chg = true;
    enable_chh = true;
    num_threads = kNumThreads;
}

static void
s_validate_model_path(const char* model_dir, const char* context)
{
    if (model_dir == nullptr || model_dir[0] == '\0') {
        std::cerr << "Error: Model directory path is empty or NULL." << std::endl;
        exit(1);
    }
    struct stat dir_stat;
    if (stat(model_dir, &dir_stat) != 0) {
        std::cerr << "Error: Model directory does not exist: " << model_dir << std::endl;
        exit(1);
    }
    if (!S_ISDIR(dir_stat.st_mode)) {
        std::cerr << "Error: Model path is not a directory: " << model_dir << std::endl;
        exit(1);
    }

    char path[HBN_MAX_PATH_LEN];
    snprintf(path, HBN_MAX_PATH_LEN, "%s/%s.onnx", model_dir, context);
    if (access(path, F_OK) != 0) {
        fprintf(stderr, "ERROR: model file %s does not exist.\n", path);
        abort();
    }
}

bool ModOptions::parse(int argc, char* argv[]) {
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "-v") == 0) {
            fprintf(stderr, "%s\n", HBN_PACKAGE_VERSION);
            exit (0);
        }
        if (strcmp(argv[i], "-h") == 0) {
            dump_usage(argc, argv);
            exit (0);
        }
    }

    //int default_cpu_threads = std::thread::hardware_concurrency();
    int default_cpu_threads = get_physical_core_count();
    std::string default_model_dir = get_executable_dir();
    if (default_model_dir.size() && default_model_dir.back() != '/') {
        default_model_dir += '/';
    }
    default_model_dir += "models";

    int i = 2;
    const char* cstr = nullptr;
    while (i < argc) {
        if (argv[i][0] != '-') break;
        if (argv[i][0] == '-' && strlen(argv[i]) == 1) break;

        if (parse_string_arg_value(argc, argv, i, "-m", cstr)) {
            model_dir = cstr;
            continue;
        }
        if (parse_int_arg_value(argc, argv, i, "-l", min_read_size)) continue;
        if (parse_int_arg_value(argc, argv, i, "-cpg_s", cpg_sample_batch_size)) continue;
        if (parse_int_arg_value(argc, argv, i, "-chg_s", chg_sample_batch_size)) continue;
        if (parse_int_arg_value(argc, argv, i, "-chh_s", chh_sample_batch_size)) continue;
        if (parse_int_arg_value(argc, argv, i, "-b", read_batch_size)) continue;
        if (parse_bool_arg_value_x(argc, argv, i, "-k", keep_kinetics, true)) continue;
        if (parse_int_arg_value(argc, argv, i, "-t", num_threads)) continue;
        
        if (strcmp(argv[i], "-c") == 0) {
            if (i + 1 == argc) {
                fprintf(stderr, "ERROR: Argument to option '-c' is missing\n");
                abort();
            }
            parse_context_list(argv[i+1], enable_cpg, enable_chg, enable_chh);
            i += 2;
            continue;
        }

        fprintf(stderr, "ERROR: unrecognised option %s", argv[i]);
        return false;
    }

    if (i >= argc) return false;
    bam_path = argv[i];
    ++i;

    if (i >= argc) return false;
    mod_bam_path = argv[i];
    ++i;

    if (i != argc) return false;

    if (model_dir.empty()) {
        if (!path_exists(default_model_dir)) {
            fprintf(stderr, "ERROR: the default model directory does not exist: %s\n", default_model_dir.c_str());
            fprintf(stderr, "Please specified the model directory via '-m' option\n");
            return false;
        }
        model_dir = default_model_dir;
    }
    if (enable_cpg) {
        s_validate_model_path(model_dir.c_str(), "CpG");
    }
    if (enable_chg) {
        s_validate_model_path(model_dir.c_str(), "CHG");
    }
    if (enable_chh) {
        s_validate_model_path(model_dir.c_str(), "CHH");
    }

    if (num_threads == 0) {
        num_threads = std::min<int>(kMaxNumThreads, default_cpu_threads);
    }

    return true;
}

void ModOptions::dump_usage(int argc, char* argv[]) {
    //int default_cpu_threads = std::thread::hardware_concurrency();
    int default_cpu_threads = get_physical_core_count();
    default_cpu_threads = std::min<int>(kMaxNumThreads, default_cpu_threads);
    std::string default_model_dir = get_executable_dir();
    if (default_model_dir.size() && default_model_dir.back() != '/') {
        default_model_dir += '/';
    }
    default_model_dir += "models";
    std::string default_ctx_list = assemble_context_list(true, true, true);

    fprintf(stderr, "USAGE:\n");
    fprintf(stderr, "  %s %s [OPTIONS] BAM MOD-BAM\n", argv[0], argv[1]);

    fprintf(stderr, "\n\n");
    fprintf(stderr, "DESCRIPTION:\n");
    fprintf(stderr, "  Compute single molecular cytosine methylation states in BAM file reads\n");

    fprintf(stderr, "\n\n");
    fprintf(stderr, "VERSION:\n");
    fprintf(stderr, "  %s\n", HBN_PACKAGE_VERSION);

    fprintf(stderr, "\n\n");
    fprintf(stderr, "OPTIONAL ARGUMENTS:\n");
    fprintf(stderr, "  -v\n");
    fprintf(stderr, "    Print version info and exit\n");
    fprintf(stderr, "  -h\n");
    fprintf(stderr, "    Print this help info and exit\n");
    fprintf(stderr, "  -m <Model directory>\n");
    fprintf(stderr, "    Path to the model directory\n");
    fprintf(stderr, "    Default: %s\n", default_model_dir.c_str());
    fprintf(stderr, "  -l <Integer>\n");
    fprintf(stderr, "    Minumum read length consider for 5mC calling\n");
    fprintf(stderr, "    Default = %d\n", kMinReadSize);
    fprintf(stderr, "  -cpg_s <Integer>\n");
    fprintf(stderr, "    Number of samples in one batch for CpG calling\n");
    fprintf(stderr, "    Default = %d\n", kSampleBatchSize);
    fprintf(stderr, "  -chg_s <Integer>\n");
    fprintf(stderr, "    Number of samples in one batch for CHG calling\n");
    fprintf(stderr, "    Default = %d\n", kSampleBatchSize);
    fprintf(stderr, "  -chh_s <Integer>\n");
    fprintf(stderr, "    Number of samples in one batch for CHH calling\n");
    fprintf(stderr, "    Default = %d\n", kSampleBatchSize);
    fprintf(stderr, "  -b <Integer>\n");
    fprintf(stderr, "    Number of reads in one batch\n");
    fprintf(stderr, "    Default = %d\n", kReadBatchSize);
    fprintf(stderr, "  -k\n");
    fprintf(stderr, "    Keep kinetic values (fi, ri, fp, rp) in modified BAM output\n");
    fprintf(stderr, "  -c <string>\n");
    fprintf(stderr, "    5mC contexts to detect; comma separated\n");
    fprintf(stderr, "    Default = %s\n", default_ctx_list.c_str());
    fprintf(stderr, "  -t <Integer>\n");
    fprintf(stderr, "    Number of CPU threads used\n");
    fprintf(stderr, "    Default = %d\n", default_cpu_threads);
}

void ModOptions::dump_parameters() 
{
    const std::string line_sep(78, '=');
    const int key_width = 24;

    std::cerr << "\n" << line_sep << "\n";
    std::cerr << "                               PARAMETERS\n";
    std::cerr << line_sep << "\n";

    std::cerr << "  " << std::left << std::setw(key_width) << "BAM-path" 
              << ": " << bam_path << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "MOD-bam-path" 
              << ": " << mod_bam_path << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "min-read-length" 
              << ": " << min_read_size << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "cpg-sample-batch-size" 
              << ": " << cpg_sample_batch_size << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "chg-sample-batch-size" 
              << ": " << chg_sample_batch_size << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "chh-sample-batch-size" 
              << ": " << chh_sample_batch_size << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "read-batch-size" 
              << ": " << read_batch_size << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "CPU-threads" 
              << ": " << num_threads << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "keep-kinetics" 
              << ": " << (keep_kinetics ? "yes" : "no") << "\n";
    std::cerr << "  " << std::left << std::setw(key_width) << "model-dir" 
              << ": " << model_dir << "\n";
    print_model_paths(model_dir.c_str(), enable_cpg, enable_chg, enable_chh);

    std::cerr << line_sep << "\n" << std::endl;
}

END_NAME_SPACE(__ns_5mc_call)
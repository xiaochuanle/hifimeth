#include "build_engine.hpp"

#include <common/eval_kmer_features.hpp>

BEGIN_NAME_SPACE(__ns_5mc_call)

nvinfer1::ICudaEngine* get_engine(InferenceLogger* logger,
    nvinfer1::IRuntime* runtime, const char* onnx_path, 
    const int num_threads, const int samples_per_batch, int& kmer_size)
{
    HBN_LOG("Building engine from ONNX on-the-fly: %s", onnx_path);
    HBN_LOG("This might take 1-3 minutes. TensorRT is benchmarking kernels for your specific GPU...");

    nvinfer1::IBuilder* builder = nvinfer1::createInferBuilder(*logger);
    nvinfer1::INetworkDefinition* network = builder->createNetworkV2(0);
    nvonnxparser::IParser* parser = nvonnxparser::createParser(*network, *logger);
    if (!parser->parseFromFile(onnx_path, static_cast<int32_t>(nvinfer1::ILogger::Severity::kWARNING))) {
        for (int i = 0; i < parser->getNbErrors(); ++i) {
            std::cerr << parser->getError(i)->desc() << std::endl;
        }
        HBN_ERR("Failed to parse ONNX file");
    }

    nvinfer1::ITensor* input_tensor = network->getInput(0);
    nvinfer1::Dims dims = input_tensor->getDimensions();
    std::cout << "ONNX Raw Input Name: " << input_tensor->getName() << std::endl;
    std::cout << "ONNX Raw Input Shape: [";
    for (int i = 0; i < dims.nbDims; ++i) {
        std::cout << dims.d[i] << (i == dims.nbDims - 1 ? "" : ", ");
    }
    std::cout << ']' << std::endl;
    kmer_size = dims.d[1];
    const int features_per_base = EvalKmerFeaturesGenerator::EVAL_BASE_FEATURES;
    hbn_assert(dims.d[2] == features_per_base);

    nvinfer1::IBuilderConfig* config = builder->createBuilderConfig();
    const char* input_name = input_tensor->getName();
    if (dims.d[0] == -1) {
        for (int i = 0; i < num_threads; ++i) {
            nvinfer1::IOptimizationProfile* profile = builder->createOptimizationProfile();
            profile->setDimensions(input_name, nvinfer1::OptProfileSelector::kMIN, 
                nvinfer1::Dims3{1, dims.d[1], dims.d[2]});
            profile->setDimensions(input_name, nvinfer1::OptProfileSelector::kOPT, 
                nvinfer1::Dims3{samples_per_batch, dims.d[1], dims.d[2]});
            profile->setDimensions(input_name, nvinfer1::OptProfileSelector::kMAX, 
                nvinfer1::Dims3{samples_per_batch, dims.d[1], dims.d[2]});
            config->addOptimizationProfile(profile);
        }
    }
    config->setMemoryPoolLimit(nvinfer1::MemoryPoolType::kWORKSPACE, 100 * (1ULL << 20));
    auto plan = builder->buildSerializedNetwork(*network, *config);
    if (!plan) {
        HBN_ERR("Failed to build serialized network!");
    }
    nvinfer1::ICudaEngine* engine = runtime->deserializeCudaEngine(plan->data(), plan->size());
    if (!engine) HBN_ERR("Failed to deserialize TensorRT engine: %s", onnx_path);

    delete plan;
    delete config;
    delete parser;
    delete network;
    delete builder;

    HBN_LOG("Engine built successfully!");
    return engine;
}

END_NAME_SPACE(__ns_5mc_call)

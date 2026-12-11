#pragma once

#include <common/hbn_aux.hpp>
#include <cuda_runtime.h>
#include <NvInfer.h>
#include <NvOnnxParser.h>

#include <iostream>

BEGIN_NAME_SPACE(__ns_5mc_call)

class InferenceLogger : public nvinfer1::ILogger 
{
    void log(nvinfer1::ILogger::Severity severity, const char* msg) noexcept override {
        if (severity <= nvinfer1::ILogger::Severity::kWARNING) {
            std::cout << "[TensorRT] " << msg << std::endl;
        }
    }
};

nvinfer1::ICudaEngine* get_engine(InferenceLogger* logger, 
    nvinfer1::IRuntime* runtime, const char* onnx_path, 
    const int num_threads, const int samples_per_batch, int& kmer_size);

END_NAME_SPACE(__ns_5mc_call)
# ==========================================
# 5. OpenVINO Clone, Build, and Packaging
# ==========================================
# Enable immediate exit upon any command failure
set -e

# Configuration parameters
OV_BRANCH="2026.4.1"
SRC_DIR="openvino-${OV_BRANCH}-git"
BUILD_DIR="${SRC_DIR}/build"
NUM_JOBS=12

# Step 5.1: Clone repository
echo "==> [1/5] Cloning OpenVINO repository (branch: ${OV_BRANCH})..."
if [ ! -d "${SRC_DIR}" ]; then
    git clone --branch "${OV_BRANCH}" --depth 1 --recurse-submodules \
        https://github.com/openvinotoolkit/openvino.git \
        "${SRC_DIR}"
else
    echo "Directory '${SRC_DIR}' already exists. Skipping clone step."
fi

# Step 5.2: Configure build via modern CMake
echo "==> [2/5] Configuring project with CMake..."
cmake -B "${BUILD_DIR}" -S "${SRC_DIR}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    \
    -DENABLE_INTEL_CPU=ON \
    -DENABLE_INTEL_GPU=OFF \
    -DENABLE_INTEL_NPU=OFF \
    \
    -DENABLE_TEMPLATE=OFF \
    -DENABLE_HETERO=OFF \
    -DENABLE_MULTI=OFF \
    -DENABLE_AUTO=OFF \
    -DENABLE_AUTO_BATCH=OFF \
    -DENABLE_PROXY=OFF \
    \
    -DENABLE_OV_ONNX_FRONTEND=ON \
    -DENABLE_OV_IR_FRONTEND=ON \
    -DENABLE_OV_PADDLE_FRONTEND=OFF \
    -DENABLE_OV_TF_FRONTEND=OFF \
    -DENABLE_OV_TF_LITE_FRONTEND=OFF \
    -DENABLE_OV_PYTORCH_FRONTEND=OFF \
    -DENABLE_OV_JAX_FRONTEND=OFF \
    -DENABLE_OV_GGUF_FRONTEND=OFF \
    \
    -DENABLE_PYTHON=OFF \
    -DENABLE_WHEEL=OFF \
    -DENABLE_JS=OFF \
    \
    -DENABLE_TESTS=OFF \
    -DENABLE_SAMPLES=OFF \
    -DENABLE_DOCS=OFF \
    -DENABLE_CLANG_FORMAT=OFF \
    \
    -DTHREADING=TBB_ADAPTIVE \
    -DENABLE_TBBBIND_2_5=ON \
    \
    -DENABLE_SYSTEM_TBB=OFF \
    -DENABLE_SYSTEM_PROTOBUF=OFF \
    -DENABLE_SYSTEM_PUGIXML=OFF \
    \
    -DENABLE_SSE42=ON \
    -DENABLE_AVX2=ON \
    -DENABLE_AVX512F=ON \
    \
    -DENABLE_LTO=ON

# Step 5.3: Build OpenVINO
echo "==> [3/5] Building targets with ${NUM_JOBS} parallel threads..."
cmake --build "${BUILD_DIR}" --parallel "${NUM_JOBS}"

# Step 5.4: Install/stage artifacts locally to populate ${BUILD_DIR}/runtime
echo "==> [4/5] Staging build artifacts locally via cmake install..."
cmake --install "${BUILD_DIR}" --prefix "${BUILD_DIR}"

# Step 5.5: Collect built libraries
echo "==> [5/5] Packaging output binaries and libraries..."
mkdir -p tbb openvino

cp -rf "${BUILD_DIR}/runtime/3rdparty/tbb/lib/"* tbb/
cp -rf "${BUILD_DIR}/runtime/lib/intel64/"* openvino/

echo -e "\n\033[32m[SUCCESS]\033[0m OpenVINO compilation and library packaging finished successfully!"

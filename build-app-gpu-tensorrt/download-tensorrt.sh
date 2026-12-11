#!/bin/bash
set -e

# ==========================================
# 1. Configuration Parameters
# ==========================================
ARCHIVE_NAME="TensorRT-Enterprise-11.3.0.99-Linux-x86_64-cuda-12.9-Release-external.tar.zst"
TARGET_DIR="TensorRT"
DOWNLOAD_URL="https://developer.nvidia.com/downloads/compute/machine-learning/tensorrt/11.3.0/tars/TensorRT-Enterprise-11.3.0.99-Linux-x86_64-cuda-12.9-Release-external.tar.zst"

# ==========================================
# 2. Dependency Checks
# ==========================================
for cmd in zstd tar wget; do
    if ! command -v "$cmd" &>/dev/null; then
        echo -e "\033[31m[ERROR]\033[0m Command '$cmd' not found. Please install it first (e.g., sudo apt install $cmd)."
        exit 1
    fi
done

# ==========================================
# 3. Integrity Check and Download Logic
# ==========================================
# Verifies whether the .tar.zst archive exists and is intact
check_integrity() {
    local file="$1"
    if [ -f "$file" ] && zstd -t "$file" >/dev/null 2>&1; then
        return 0  # File exists and passed integrity test
    fi
    return 1      # Missing, truncated, or corrupted
}

echo "==== Step 1: Checking Archive Integrity ===="

if check_integrity "$ARCHIVE_NAME"; then
    echo -e "\033[32m[OK]\033[0m '${ARCHIVE_NAME}' exists and passed integrity verification. Skipping download."
else
    if [ -f "$ARCHIVE_NAME" ]; then
        echo -e "\033[33m[WARN]\033[0m Existing file '${ARCHIVE_NAME}' is incomplete or corrupted. Removing..."
        rm -f "$ARCHIVE_NAME"
    else
        echo -e "[INFO] File '${ARCHIVE_NAME}' not found."
    fi

    echo "==> Downloading from: ${DOWNLOAD_URL}..."
    TMP_FILE="${ARCHIVE_NAME}.tmp"
    rm -f "$TMP_FILE"

    # Download to a temporary file to avoid leaving partial artifacts on interruption
    wget --no-check-certificate -O "$TMP_FILE" "$DOWNLOAD_URL"

    echo "==> Verifying downloaded archive..."
    if check_integrity "$TMP_FILE"; then
        mv "$TMP_FILE" "$ARCHIVE_NAME"
        echo -e "\033[32m[OK]\033[0m Download and verification succeeded!"
    else
        echo -e "\033[31m[ERROR]\033[0m Downloaded file is corrupted or incomplete!"
        rm -f "$TMP_FILE"
        exit 1
    fi
fi

# ==========================================
# 4. Extract Archive to Target Directory
# ==========================================
echo -e "\n==== Step 2: Extracting to ./${TARGET_DIR} ===="
mkdir -p "$TARGET_DIR"

echo "==> Extracting '${ARCHIVE_NAME}' into '${TARGET_DIR}'..."
# --strip-components=1 strips the leading top-level folder inside the tarball
tar -I zstd -xf "$ARCHIVE_NAME" -C "$TARGET_DIR" --strip-components=1

echo -e "\033[32m[SUCCESS]\033[0m TensorRT extracted successfully into './${TARGET_DIR}'!"

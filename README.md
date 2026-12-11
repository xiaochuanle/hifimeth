# Noted: Future versions will be released at https://github.com/Chuanle-Xiao-s-Lab/HiFiMeth

# HiFiMeth (v1.2.0)

![alt text](https://img.shields.io/github/v/release/xiaochuanle/hifimeth) ![alt text](https://img.shields.io/badge/Bioinformatics-PacBio%20HiFi-green) ![alt text](https://img.shields.io/badge/License-MIT-yellow.svg)

- [HiFiMeth (v1.2.0)](#hifimeth-v120)
- [⚠️ Important: Required PacBio Revio Sequencing Settings for Methylation Detection](#️-important-required-pacbio-revio-sequencing-settings-for-methylation-detection)
  - [Required BAM Tags](#required-bam-tags)
- [Introduction](#introduction)
- [Installation](#installation)
  - [1. GPU Implementation (Recommended)](#1-gpu-implementation-recommended)
    - [Option 1: Precompiled Binary (Recommended)](#option-1-precompiled-binary-recommended)
    - [Option 2: Build from Source](#option-2-build-from-source)
  - [2. CPU Implementation](#2-cpu-implementation)
    - [Option 1: Precompiled Binary (Recommended)](#option-1-precompiled-binary-recommended-1)
    - [Option 2: Build from Source](#option-2-build-from-source-1)
- [Usage](#usage)
- [Usage](#usage-1)
- [Model evaluation](#model-evaluation)

# ⚠️ Important: Required PacBio Revio Sequencing Settings for Methylation Detection

HiFiMeth relies on base kinetic signals, specifically interpulse duration (IPD) and pulse width (PW), to detect DNA methylation. These signals must be retained in the output HiFi BAM files as specific auxiliary tags.

By default, PacBio Revio omits base kinetic information from HiFi BAM files to reduce storage requirements. To retain this information, enable the following option during sequencing run configuration:

* **Software:** [SMRT Link](https://www.pacb.com/smrt-link/) v13.0 or later.
* **Setting:** Navigate to **Data Options** and set **Include Base Kinetics** to **Yes**.

## Required BAM Tags

The input HiFi BAM files must contain the following four auxiliary tags for each read to be processed:

| BAM tag | Description                              |
| ------- | ---------------------------------------- |
| `fi`    | Forward-strand interpulse duration (IPD) |
| `ri`    | Reverse-strand interpulse duration (IPD) |
| `fp`    | Forward-strand pulse width (PW)          |
| `rp`    | Reverse-strand pulse width (PW)          |

These kinetic signals are essential inputs to the HiFiMeth methylation detection model.

# Introduction

HiFiMeth is a deep-learning-based tool specifically designed for 5mC (CpG/CHG/CHH) methylation detection using PacBio HiFi sequencing data.

🌟 Key Highlights
* The First & Only All-Context Detector: HiFiMeth is the first and currently the only tool capable of detecting 5mC in all sequence contexts (CpG, CHG, and CHH) specifically from PacBio HiFi data.
* Superior Accuracy & Reliability:
  * Extensively Validated: Benchmarked across 11 diverse datasets to ensure robust performance.
  * High Correlation with BS-seq: Demonstrates exceptional consistency with Bisulfite Sequencing (the gold standard):
    * CHG: Genome-wide Pearson correlation reaches 0.900 – 0.973.
    * CHH: Genome-wide Pearson correlation reaches 0.755 – 0.800, setting a new benchmark for non-CpG detection.

* Zero Dependency & Out-of-the-box:
  * Provided as a single pre-compiled binary executable.
  * Zero Python dependency: The inference engine is written entirely in C/C++, eliminating complex environment configurations (no more conda or pip issues).
* CPU-Only High Efficiency:
  * No GPU required: Runs efficiently on standard CPU threads.
  * Lightning-Fast Inference: Processing a 30x Arabidopsis genome (all contexts) takes only ~2 hours using 48 CPU threads.
* Plant-Genome Friendly: Optimized for the complex methylation patterns found in plant genomes, providing high-resolution epigenetic insights where other tools fall short.

HiFiMeth is designed for high performance, computational efficiency, and reliability across both CPU and GPU platforms. It leverages the following high-performance libraries and deep learning inference frameworks:

* [HTSlib (v1.19.1)](https://github.com/samtools/htslib/releases/download/1.19.1/htslib-1.19.1.tar.bz2): A widely used bioinformatics library for efficient and robust processing of genomic data in SAM, BAM, CRAM, VCF, and BCF formats.
* [zlib (v1.3.1)](https://zlib.net/fossils/zlib-1.3.1.tar.gz): A lightweight and efficient compression library used for reading and processing compressed genomic data streams.
* [OpenVINO™ Toolkit (v2026.4.1)](https://github.com/openvinotoolkit/openvino/tree/2026.4.1) **(CPU implementation)**: A high-performance deep learning inference toolkit developed by Intel. HiFiMeth utilizes OpenVINO to optimize neural network inference on CPUs, leveraging hardware-specific optimizations and efficient parallel execution to deliver high-throughput methylation calling on both Intel and AMD processors without requiring a dedicated GPU.
* [NVIDIA TensorRT™ (v11.3.0)](https://developer.nvidia.com/tensorrt/download/11x) **(GPU implementation)**: A high-performance deep learning inference SDK developed by NVIDIA. TensorRT accelerates neural network inference on NVIDIA GPUs through advanced computational graph optimization, layer and tensor fusion, hardware-specific kernel selection, and optimized memory management, enabling high-throughput, low-latency methylation calling for large-scale genomic datasets.

**Note for Users:** HiFiMeth provides precompiled distributions to simplify installation. Required third-party libraries are either statically linked, bundled with the executables, or obtained through the provided setup scripts. Users do not need to manually build or configure these libraries when using the precompiled distributions. The GPU implementation additionally requires a compatible NVIDIA GPU and driver.

# Installation

HiFiMeth provides two implementations to accommodate different hardware
configurations: a GPU-accelerated implementation powered by NVIDIA TensorRT
and a multi-threaded CPU implementation powered by OpenVINO.

**We strongly recommend using the GPU implementation whenever a compatible
NVIDIA GPU is available, as it offers substantially higher deep learning
inference throughput than the CPU implementation, particularly when
processing large-scale genomic datasets.**

The GPU implementation has been successfully tested on the following
NVIDIA graphics cards:

* NVIDIA GeForce RTX 2080 Ti (11 GB VRAM)
* NVIDIA GeForce RTX 3090 (24 GB VRAM)

For users without access to a compatible NVIDIA GPU, the CPU implementation
provides an efficient and reliable alternative without requiring GPU hardware.

Both implementations can be installed using precompiled binaries or built
from source.

## 1. GPU Implementation (Recommended)

The GPU implementation of HiFiMeth leverages
[NVIDIA TensorRT](https://developer.nvidia.com/tensorrt) to accelerate
deep learning inference on NVIDIA GPUs, delivering significantly higher
inference throughput for large-scale DNA methylation calling.

A compatible NVIDIA GPU and NVIDIA driver version 525.78.01 or later
are required to run this implementation.

### Option 1: Precompiled Binary (Recommended)

The precompiled binary provides the easiest and most convenient way
to get started with the GPU implementation of HiFiMeth.

```shell
wget https://github.com/xiaochuanle/hifimeth/releases/download/v1.2.0/hifimeth-v1.2.0-GPU-Linux-amd64.tar.bz2
tar xjvf hifimeth-v1.2.0-GPU-Linux-amd64.tar.bz2
cd hifimeth-v1.2.0-GPU-Linux-amd64
./download-tensorrt.sh
./hifimeth
```

### Option 2: Build from Source

To build the GPU implementation from source, ensure that a compatible
CUDA Toolkit and NVIDIA driver are installed on your system.

```shell
git clone https://github.com/xiaochuanle/hifimeth.git
cd hifimeth/build-app-gpu-tensorrt
./download-tensorrt.sh
export LibCUDA=/usr/local/cuda
export LibTensorRT="$(pwd)/TensorRT"
make
```

The `download-tensorrt.sh` script downloads the required NVIDIA TensorRT
library. The environment variables `LibCUDA` and `LibTensorRT` specify
the installation directories of the CUDA Toolkit and TensorRT, respectively.

If the CUDA Toolkit is installed in a different location on your system,
adjust `LibCUDA` accordingly before building HiFiMeth.

## 2. CPU Implementation

The CPU implementation of HiFiMeth leverages the
[OpenVINO Toolkit](https://github.com/openvinotoolkit/openvino)
for optimized multi-threaded deep learning inference on CPUs.
It provides an efficient alternative for users without access to
compatible NVIDIA GPUs.

### Option 1: Precompiled Binary (Recommended)

```shell
wget https://github.com/xiaochuanle/hifimeth/releases/download/v1.2.0/hifimeth-v1.2.0-CPU-Linux-amd64.tar.bz2
tar xjvf hifimeth-v1.2.0-CPU-Linux-amd64.tar.bz2
cd hifimeth-v1.2.0-CPU-Linux-amd64/
./hifimeth
```

### Option 2: Build from Source

```shell
git clone https://github.com/xiaochuanle/hifimeth.git
cd hifimeth/build-app-cpu-openvino/
./build-openvino-2026.4.1.sh
make
```

The `build-openvino-2026.4.1.sh` script builds the required version
of OpenVINO. The subsequent `make` command compiles the CPU
implementation of HiFiMeth.

# Usage

# Usage

To help users get started with HiFiMeth, we provide a small tutorial dataset, [*P. patens*](https://github.com/xiaochuanle/hifimeth/releases/download/v1.2.0/P.patens.tar.bz2), derived from a 5.3 Mbp chromosome of *Physcomitrella patens*. The archive contains all input files required to reproduce the command-line examples and evaluation workflows described below.

Download and extract the tutorial dataset:

```shell
wget https://github.com/xiaochuanle/hifimeth/releases/download/v1.2.0/P.patens.tar.bz2
tar -xjvf P.patens.tar.bz2
```

The extracted directory, `P.patens`, contains a shell script, `run.sh`, that includes all commands used in the following usage examples and model evaluation workflows:

```shell
cd P.patens
./run.sh
```

The following sections describe these commands in detail.

HiFiMeth provides two core modules: read-level 5mC detection and genome-wide methylation quantification. These modules are typically executed sequentially in a standard epigenomic workflow. Read-level prediction is performed via the `hifimeth call` subcommand:
```shell
$ hifimeth call m84070_250716_151350_s2.bam mod.bam
```
HiFiMeth automatically identifies and loads the requisite model files from its local directory by default, precluding the need for manual path specification. By default, HiFiMeth concurrently detects three 5mC contexts (CpG, CHG, and CHH) in one single run. The resulting 5mC modification probabilities are integrated into the output BAM file (`mod.bam` in this example) using standard MM and ML tags. The “Base Modifications” section of the official SAM tags specification (https://samtools.github.io/hts-specs/SAMtags.pdf) provides a detailed description of how modifications are encoded within these two tags, ensuing full compatibility with downstream analysis tools.

To perform genome-wide quantification, the BAM file annotated with MM/ML tags is first mapped back to the reference genome with [pbmm2](https://github.com/PacificBiosciences/pbmm2). This is achieved by first indexing the reference genome and subsequently aligning the modified BAM using the index. This step ensures that the modification probabilities are mapped to specific genomic coordinates, allowing the quantification module to aggregate single-molecule modifications into genomic methylation profiles.
```shell
pbmm2 index --preset CCS \
    GCA_000002425.3_Phypa_V5_genomic.fasta \
    GCA_000002425.3_Phypa_V5_genomic.fasta.mmi
pbmm2 align --preset CCS --sort -j 48 \
    GCA_000002425.3_Phypa_V5_genomic.fasta.mmi \
    mod.bam mod.pbmm2.bam
```

BAM files annotated with standard MM and ML tags, along with detailed alignment information (the CIGAR field), are then fed into the quantification module via the `hifimeth pileup` command:
```shell
hifimeth pileup \
    GCA_000002425.3_Phypa_V5_genomic.fasta \
    mod.pbmm2.bam P.patens
```

This command executes two primary tasks. First, it determines an adaptive probability threshold for each methylation context (CpG, CHG, or CHH) by analyzing the global distribution of modification probabilities within the input BAM file (`mod.pbmm2.bam` in this case). This threshold is used to assign a binary methylation state to each HiFi read. Second, the module calculates the site-specific methylation frequency across the genome. Specifically, for each read overlapping a target genomic locus, it is classified as methylated (M) if its modification probability exceeds the adaptive threshold, and unmethylated (U) otherwise. The methylation frequency of that locus is then determined by the formula 100.0×M/(M+U). Finally, the results are exported into three standardized BED-formatted files, categorized by sequence context (CpG, CHG, and CHH). Each BED file contains six columns, detailing the chromosome name, 0-based inclusive start position, exclusive end position, methylation frequency (%), and the respective counts of methylated and unmethylated HiFi reads overlapping the site. Here is a snapshot of `P.patens.CHH.cov.bed` (the prefix `P.patens` is specified by the above command):
```shell
CM009342.2      14986   14987   69.2308 9       4
CM009342.2      14989   14990   7.69231 1       12
CM009342.2      14993   14994   15.3846 2       11
CM009342.2      15006   15007   7.69231 1       12
CM009342.2      15010   15011   0       0       13
```

# Model evaluation

We assess the performance of HiFiMeth across three distinct dimensions using the eleven datasets. Each 5mC context is evaluated independently to facilitate a granular and exhaustive assessment of the model’s performance. In this section, we use the CHH context as a representative example to demonstrate the evaluation workflow. 

First, to assess genome-wide quantification performance, we calculate the Pearson correlation coefficient (r) between the HiFiMeth-generated `P.patens.CHH.cov.bed` and the corresponding frequency results derived from BS-seq data. Since the `.cov` files output by Bismark utilize a 1-based coordinate system, we first convert them to the standard 0-based BED format:
```shell
hifimeth cpg-cov2bed GCA_000002425.3_Phypa_V5_genomic.fasta P.patens.CpG.gz.bismark.cov cpg.bed
hifimeth chg-cov2bed GCA_000002425.3_Phypa_V5_genomic.fasta P.patens.CHG.gz.bismark.cov chg.bed
hifimeth chh-cov2bed GCA_000002425.3_Phypa_V5_genomic.fasta P.patens.CHH.gz.bismark.cov chh.bed
```
We then compute the Pearson correlation (r) between the two BED files as follows:
```shell
hifimeth corr P.patens.CpG.cov.bed cpg.bed
hifimeth corr P.patens.CHG.cov.bed chg.bed
hifimeth corr P.patens.CHH.cov.bed chh.bed
```

Finally, we evaluate the performance of HiFiMeth at the single-molecule level. Ground-truth labels are established based on methylation frequencies derived from BS-seq data, where genomic loci with a read depth of at least 5x are selected. Specifically, sites with a methylation frequency of 0% are assigned a binary label of 0 (unmethylated), while those with 100% frequency are assigned a label of 1 (methylated). Using the BAM files containing modification probabilities (MM and ML tags) and alignment metadata (CIGAR), we calculate an adaptive probability threshold as previously described. Read-level sites mapping to the labeled genomic positions are predicted as methylated if their predicted probability is greater than or equal to this threshold, and unmethylated otherwise. To ensure a robust and balanced evaluation, we randomly sample 100,000 instances for each ground-truth label, repeating this process five times to generate five independent evaluation subsets:
```shell
$ hifimeth eval \
    GCA_000002425.3_Phypa_V5_genomic.fasta \
    chh.bed mod.pbmm2.bam chh read-level.eval
$ python read_level_eval.py read-level.eval 5
```
  
The python script read_level_eval.py is provided in the tutorial data.

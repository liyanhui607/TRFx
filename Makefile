# TRFx Smart Cross-Platform Makefile
# Automatic GPU detection, with fallback to a CPU-only build.
# GCC only (no g++).

CC = gcc

# ---------------------------------------------------------------------------
# Optimisation level
# ---------------------------------------------------------------------------
#   make          -> -O2                 (the level used for EVERY figure in
#                                         the manuscript; this is the default
#                                         so that `make` reproduces the paper)
#   make opt      -> -O3 -march=native   (faster, NOT the paper configuration)
#
# IMPORTANT: TRF and TRFx must be built at the SAME level, otherwise the
# speed-up ratios are meaningless. The published ratios are -O2 vs -O2.
#
# Do not change the default without re-measuring every runtime in the paper.
# ---------------------------------------------------------------------------
OPTFLAGS ?= -O2

CFLAGS  = -Wall $(OPTFLAGS) -Wno-unused-function
# Diagnostics - KEEP OFF for any timing run (they print to stderr and slow
# the program down):
#   -DPMAP_MIN         prints scan period -> consensus period
#   -DNBW_SPAN_DEBUG   prints every alignment evaluation
# CFLAGS += -DPMAP_MIN

LDFLAGS = -lm -lz -lpthread

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S), Darwin)
    CFLAGS += -mmacosx-version-min=10.9
endif

# ============================================================================
# GPU detection
# ============================================================================

# 1. CUDA path: an explicit CUDA_PATH wins; otherwise probe known locations.
ifeq ($(origin CUDA_PATH), environment)
    CUDA_PATH := $(CUDA_PATH)
else ifeq ($(origin CUDA_PATH), command line)
    CUDA_PATH := $(CUDA_PATH)
else
    CUDA_CANDIDATES := /usr/local/cuda /usr/lib/cuda /opt/cuda /usr
    CUDA_PATH := $(firstword $(foreach p,$(CUDA_CANDIDATES),$(if $(wildcard $(p)/include/cuda.h),$(p))))

    ifeq ($(CUDA_PATH),)
        # Infer from nvcc's location
        NVCC_PATH := $(shell which nvcc 2>/dev/null)
        ifneq ($(NVCC_PATH),)
            NVCC_REALPATH := $(shell readlink -f $(NVCC_PATH) 2>/dev/null || echo $(NVCC_PATH))
            INFERRED := $(shell dirname "$(shell dirname "$(NVCC_REALPATH)")")
            ifneq ($(wildcard $(INFERRED)/include/cuda.h),)
                CUDA_PATH := $(INFERRED)
            endif
        endif
    endif

    ifeq ($(CUDA_PATH),)
        CUDA_PATH := /usr/local/cuda
    endif
endif

# 2. Component detection
GPU_DRIVER_PRESENT := $(shell which nvidia-smi > /dev/null 2>&1 && nvidia-smi > /dev/null 2>&1 && echo 1 || echo 0)
NVCC_AVAILABLE     := $(shell which nvcc > /dev/null 2>&1 && echo 1 || echo 0)

CUDA_HEADERS_PRESENT := $(shell \
    if [ -f "$(CUDA_PATH)/include/cuda.h" ] || \
       [ -f "$(CUDA_PATH)/include/cuda/cuda.h" ] || \
       [ -f "/usr/include/cuda.h" ] || \
       [ -f "/usr/local/cuda/include/cuda.h" ]; then \
        echo 1; else echo 0; fi)

CUDA_LIBS_PRESENT := $(shell \
    if [ -f "$(CUDA_PATH)/lib64/libcudart.so" ] || \
       [ -f "$(CUDA_PATH)/lib/libcudart.so" ] || \
       [ -f "$(CUDA_PATH)/lib64/libcudart.dylib" ] || \
       [ -f "$(CUDA_PATH)/lib/libcudart.dylib" ] || \
       [ -f "/usr/lib/x86_64-linux-gnu/libcudart.so" ] || \
       [ -f "/usr/lib64/libcudart.so" ] || \
       [ -f "/usr/lib/libcudart.so" ]; then \
        echo 1; else echo 0; fi)

HAS_CUDA_DEV := $(shell \
    if [ "$(NVCC_AVAILABLE)" = "1" ] && \
       [ "$(CUDA_HEADERS_PRESENT)" = "1" ] && \
       [ "$(CUDA_LIBS_PRESENT)" = "1" ]; then \
        echo 1; else echo 0; fi)

# The .cu source must exist too, otherwise the GPU build cannot link.
CUDA_SRC := $(firstword $(wildcard trf_gpu.cu GetTopPeriods_cuda.cu))

GPU_OK := $(shell \
    if [ "$(GPU_DRIVER_PRESENT)" = "1" ] && \
       [ "$(HAS_CUDA_DEV)" = "1" ] && \
       [ -n "$(CUDA_SRC)" ]; then \
        echo 1; else echo 0; fi)

# 3. GPU architecture, guarded against empty / malformed nvidia-smi output
GPU_ARCH_RAW   := $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d ' ')
GPU_ARCH_MAJOR := $(shell echo "$(GPU_ARCH_RAW)" | cut -d. -f1 | grep -E '^[0-9]+$$' || echo 7)
GPU_ARCH_MINOR := $(shell echo "$(GPU_ARCH_RAW)" | cut -d. -f2 | grep -E '^[0-9]+$$' || echo 5)

ifeq ($(shell [ "$(GPU_ARCH_MAJOR)" -ge 8 ] 2>/dev/null && echo y),y)
    GPU_SM = sm_80
else ifeq ($(shell [ "$(GPU_ARCH_MAJOR)" -ge 7 ] 2>/dev/null && echo y),y)
    ifeq ($(GPU_ARCH_MINOR),5)
        GPU_SM = sm_75
    else
        GPU_SM = sm_70
    endif
else ifeq ($(shell [ "$(GPU_ARCH_MAJOR)" -ge 6 ] 2>/dev/null && echo y),y)
    GPU_SM = sm_60
else
    GPU_SM = sm_50
endif

# -O3 MUST be passed to nvcc: unlike gcc, nvcc performs no optimisation by
# default, so omitting it compiles the kernel at -O0.
NVCC_FLAGS = -arch=$(GPU_SM) -O3

# ============================================================================
# Explicit overrides: make cpu / make gpu
# ============================================================================
USER_WANTS_CPU := $(if $(findstring cpu,$(MAKECMDGOALS)),1,0)
USER_WANTS_GPU := $(if $(findstring gpu,$(MAKECMDGOALS)),1,0)

ifeq ($(USER_WANTS_CPU),1)
    ENABLE_CUDA = 0
else ifeq ($(USER_WANTS_GPU),1)
    ifeq ($(GPU_OK),1)
        ENABLE_CUDA = 1
    else
        ENABLE_CUDA = 0
        $(warning No usable GPU or CUDA toolkit detected on this machine; falling back to a CPU-only build)
    endif
else
    ENABLE_CUDA = $(GPU_OK)
endif

# ============================================================================
# Detection report
# ============================================================================
ifndef RECURSIVE_MAKE
ifneq ($(MAKECMDGOALS),clean)
ifneq ($(MAKECMDGOALS),info)
ifneq ($(MAKECMDGOALS),help)
ifneq ($(MAKECMDGOALS),gpu-info)
$(info ===========================================)
$(info OS             : $(UNAME_S))
$(info Optimisation   : $(OPTFLAGS))
$(info GPU Detection Report)
$(info ===========================================)
$(info NVIDIA driver  : $(if $(filter 1,$(GPU_DRIVER_PRESENT)),yes,no))
$(info nvcc           : $(if $(filter 1,$(NVCC_AVAILABLE)),yes,no))
$(info CUDA headers   : $(if $(filter 1,$(CUDA_HEADERS_PRESENT)),yes,no))
$(info CUDA libraries : $(if $(filter 1,$(CUDA_LIBS_PRESENT)),yes,no))
$(info CUDA source    : $(if $(CUDA_SRC),found,missing))
$(info -------------------------------------------)
ifeq ($(ENABLE_CUDA),1)
$(info Build          : GPU-accelerated, $(GPU_SM), nvcc -O3)
else
$(info Build          : CPU only)
endif
$(info -------------------------------------------)
$(info make           : auto-detect at $(OPTFLAGS) (this build))
$(info make opt       : -O3 -march=native (NOT the paper configuration))
$(info make cpu       : force CPU-only)
$(info make gpu       : force GPU build, fall back if unavailable)
$(info ===========================================)
endif
endif
endif
endif
endif

# ============================================================================
# Build configuration
# ============================================================================
ifeq ($(ENABLE_CUDA),1)
    OBJS      = kthread.o bseq.o map.o trfx.o misc.o tr30dat.o trfrun.o $(CUDA_SRC:.cu=.o)
    INCLUDES  = -I$(CUDA_PATH)/include
    CFLAGS   += -DHAVE_GPU
    NVCC      = nvcc
    ifeq ($(UNAME_S), Darwin)
        CUDA_LIB_PATH = $(CUDA_PATH)/lib
    else
        ifneq ($(wildcard $(CUDA_PATH)/lib64),)
            CUDA_LIB_PATH = $(CUDA_PATH)/lib64
        else
            CUDA_LIB_PATH = $(CUDA_PATH)/lib
        endif
    endif
    # -lstdc++ is needed only when CUDA objects are linked
    LDFLAGS   += -L$(CUDA_LIB_PATH) -lcudart -lstdc++
    ifneq ($(wildcard $(CUDA_PATH)/lib64/stubs),)
        LDFLAGS += -L$(CUDA_PATH)/lib64/stubs
    endif
    RPATH_FLAG = -Wl,-rpath,$(CUDA_LIB_PATH)
else
    OBJS      = kthread.o bseq.o map.o trfx.o misc.o tr30dat.o trfrun.o
    INCLUDES  =
    RPATH_FLAG =
endif

PROG = trfx

# ============================================================================
# Rules
# ============================================================================
all: $(PROG)

%.o: %.c
	$(CC) -c $(CFLAGS) $(INCLUDES) $< -o $@

# A .cu rule is defined only when CUDA is enabled, so -DHAVE_GPU is never
# set without its corresponding CUDA object in the link.
ifeq ($(ENABLE_CUDA),1)
%.o: %.cu
	$(NVCC) -c $(NVCC_FLAGS) $(INCLUDES) $< -o $@
endif

$(PROG): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS) $(RPATH_FLAG)
	@echo "Built $(PROG) ($(if $(filter 1,$(ENABLE_CUDA)),GPU,CPU) version, $(OPTFLAGS))"

.PHONY: cpu
cpu:
	@$(MAKE) -s $(PROG) RECURSIVE_MAKE=1 ENABLE_CUDA=0

.PHONY: gpu
gpu:
	@$(MAKE) -s $(PROG) RECURSIVE_MAKE=1 ENABLE_CUDA=$(GPU_OK)
ifeq ($(GPU_OK),0)
	@echo "No GPU detected: a CPU-only build of $(PROG) has been provided instead (GPU acceleration is unavailable)."
endif

# Opt-in faster build. NOT the configuration used for the published figures.
.PHONY: opt
opt:
	@$(MAKE) -s $(PROG) RECURSIVE_MAKE=1 OPTFLAGS="-O3 -march=native"

libtrfx.a: $(OBJS)
	$(AR) rcs $@ $(OBJS)

.PHONY: clean
clean:
	rm -f *.o *.a $(PROG) *~ *.dSYM core.*
	@echo "cleaned"

.PHONY: install
install: $(PROG)
	cp $(PROG) /usr/local/bin/

.PHONY: info
info:
	@echo "=== TRFx Build Configuration ==="
	@echo "OS             : $(UNAME_S)"
	@echo "CC             : $(CC)"
	@echo "Optimisation   : $(OPTFLAGS)"
	@echo "CUDA support   : $(if $(filter 1,$(ENABLE_CUDA)),enabled,disabled)"
	@echo "CUDA path      : $(CUDA_PATH)"
	@echo "GPU arch       : $(GPU_SM) / nvcc $(NVCC_FLAGS)"
	@echo "Objects        : $(OBJS)"
	@echo "CFLAGS         : $(CFLAGS)"
	@echo "LDFLAGS        : $(LDFLAGS)"
	@echo "--- detection ---"
	@echo "driver         : $(GPU_DRIVER_PRESENT)   nvcc: $(NVCC_AVAILABLE)"
	@echo "headers        : $(CUDA_HEADERS_PRESENT)   libs: $(CUDA_LIBS_PRESENT)"

.PHONY: test
test: $(PROG)
	@echo ">test_seq" > test.fasta
	@echo "ACGTACGTACGTACGTACGTACGTACGTACGT" >> test.fasta
	@./$(PROG) test.fasta 2>&1 | head -5
	@rm -f test.fasta

.PHONY: benchmark
benchmark: $(PROG)
	@time ./$(PROG) test/input.fasta 2>&1 | tail -5

.PHONY: gpu-info
gpu-info:
	@echo "=== GPU diagnosis ==="
	@which nvidia-smi > /dev/null 2>&1 && nvidia-smi --query-gpu=name,compute_cap --format=csv,noheader || echo "nvidia-smi: not available"
	@which nvcc > /dev/null 2>&1 && nvcc --version | tail -2 || echo "nvcc: not available"
	@echo "CUDA_PATH      : $(CUDA_PATH)"
	@echo "headers/libs   : $(CUDA_HEADERS_PRESENT)/$(CUDA_LIBS_PRESENT)"

.PHONY: help
help:
	@echo "make            build at -O2 (the level used in the manuscript)"
	@echo "make opt        build at -O3 -march=native (NOT the paper figures)"
	@echo "make cpu        force CPU-only build"
	@echo "make gpu        force GPU build, fall back if unavailable"
	@echo "make clean      remove build artefacts"
	@echo "make info       show configuration"
	@echo "make gpu-info   GPU diagnosis"
	@echo "make test       smoke test"
	@echo "make install    install to /usr/local/bin"
	@echo ""
	@echo "Note: TRF and TRFx must be built at the same optimisation level."

.PHONY: all clean install info test benchmark help gpu-info cpu gpu opt

# Compile-only build of the module sources with the flags of the real CUDA build (sm_80).
# make -C build [-j N] compiles every source to build/obj/; the toolchain roots come from the environment (below).
ROOT := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))/..)
.DEFAULT_GOAL := all

# Toolchain roots come from the environment: PIC_CUDA_HOME (CUDA 12.6; not CUDA_HOME, which GPU nodes may set to
# another release), GCC_ROOT (host g++ 12), MPI_ROOT, BOOST_ROOT and IO_ROOT (prefix of openPMD-api and ADIOS2).
$(foreach v,PIC_CUDA_HOME GCC_ROOT MPI_ROOT BOOST_ROOT IO_ROOT,$(if $($(v)),,$(error $(v) is not set)))
override CUDA_HOME := $(PIC_CUDA_HOME)
override NVCC := $(CUDA_HOME)/bin/nvcc
OBJ := $(ROOT)/build/obj
SYS_INCLUDES ?= -isystem $(MPI_ROOT)/include -isystem $(BOOST_ROOT)/include

$(OBJ)/include_plasmasim_simulation_stage_ParticleAdvance.x.cpp.o: $(ROOT)/include/plasmasim/simulation/stage/ParticleAdvance.x.cpp FORCE
	@mkdir -p $(OBJ)
	$(NVCC) -forward-unknown-to-host-compiler '-ccbin=$(GCC_ROOT)/bin/g++' -DACCLIB_USE_ASYNC_QUEUES=1 -DACCLIB_VERBOSE_LVL=0 -DADIOS2_USE_MPI -DADIOS2_VERSION_MAJOR=2 -DADIOS2_VERSION_MINOR=10 -DADIOS2_VERSION_PATCH=2 -DALPAKA_ACC_GPU_CUDA_ENABLED -DALPAKA_ACC_GPU_CUDA_ONLY_MODE -DALPAKA_BLOCK_SHARED_DYN_MEMBER_ALLOC_KIB=47 -DALPAKA_DEBUG=0 -DBOOST_CONTAINER_DYN_LINK -DBOOST_CONTAINER_NO_LIB -DBOOST_NO_AUTO_PTR -DBOOST_PROGRAM_OPTIONS_DYN_LINK -DBOOST_PROGRAM_OPTIONS_NO_LIB -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_ID=GNU -DCMAKE_CXX_COMPILER_VERSION=12.5.0 -DCMAKE_SYSTEM=Linux-5.14.0-570.58.1.el9_6.x86_64 -DCMAKE_SYSTEM_PROCESSOR=x86_64 -DCMAKE_VERSION=4.4.1 -DCODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES=0 -DCODE_VERBOSE_LVL=1 -DENABLE_PARTICLE_MESH_DATA=1 -DJSON_HAS_RANGES=0 -DJSON_USE_IMPLICIT_CONVERSIONS=0 -DPARAM_ENABLE_IONIZERS=1 -DPARAM_PULSE_ENVELOPE_TIME_SI=1.5e-15 -DPARAM_SPATIAL_DIM=AXES2 -DPARAM_WITH_IONS=1 '-DPLASMASIM_GIT_COMMIT="unknown"' -DTOML11_DISABLE_SOURCE_LOCATION '-I$(ROOT)/share/plasmasim/examples/PlasmaWakeAcceleration/include' '-I$(ROOT)/include' '-I$(ROOT)/include' '-I$(ROOT)/thirdParty/mallocMC/include' -isystem $(ROOT)/thirdParty/nlohmann_json/single_include -isystem $(IO_ROOT)/include -isystem $(ROOT)/thirdParty/alpaka/include -isystem $(CUDA_HOME)/targets/x86_64-linux/include -O3 -DNDEBUG -std=c++20 '--generate-code=arch=compute_80,code=[compute_80,sm_80]' --extended-lambda --expt-relaxed-constexpr --display-error-number -x cu $(SYS_INCLUDES) -c $< -o $@

$(OBJ)/include_plasmasim_simulation_stage_ParticleEdgeOptions.x.cpp.o: $(ROOT)/include/plasmasim/simulation/stage/ParticleEdgeOptions.x.cpp FORCE
	@mkdir -p $(OBJ)
	$(NVCC) -forward-unknown-to-host-compiler '-ccbin=$(GCC_ROOT)/bin/g++' -DACCLIB_USE_ASYNC_QUEUES=1 -DACCLIB_VERBOSE_LVL=0 -DADIOS2_USE_MPI -DADIOS2_VERSION_MAJOR=2 -DADIOS2_VERSION_MINOR=10 -DADIOS2_VERSION_PATCH=2 -DALPAKA_ACC_GPU_CUDA_ENABLED -DALPAKA_ACC_GPU_CUDA_ONLY_MODE -DALPAKA_BLOCK_SHARED_DYN_MEMBER_ALLOC_KIB=47 -DALPAKA_DEBUG=0 -DBOOST_CONTAINER_DYN_LINK -DBOOST_CONTAINER_NO_LIB -DBOOST_NO_AUTO_PTR -DBOOST_PROGRAM_OPTIONS_DYN_LINK -DBOOST_PROGRAM_OPTIONS_NO_LIB -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_ID=GNU -DCMAKE_CXX_COMPILER_VERSION=12.5.0 -DCMAKE_SYSTEM=Linux-5.14.0-570.58.1.el9_6.x86_64 -DCMAKE_SYSTEM_PROCESSOR=x86_64 -DCMAKE_VERSION=4.4.1 -DCODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES=0 -DCODE_VERBOSE_LVL=1 -DENABLE_PARTICLE_MESH_DATA=1 -DJSON_HAS_RANGES=0 -DJSON_USE_IMPLICIT_CONVERSIONS=0 -DPARAM_ENABLE_IONIZERS=1 -DPARAM_PULSE_ENVELOPE_TIME_SI=1.5e-15 -DPARAM_SPATIAL_DIM=AXES2 -DPARAM_WITH_IONS=1 '-DPLASMASIM_GIT_COMMIT="unknown"' -DTOML11_DISABLE_SOURCE_LOCATION '-I$(ROOT)/share/plasmasim/examples/PlasmaWakeAcceleration/include' '-I$(ROOT)/include' '-I$(ROOT)/include' '-I$(ROOT)/thirdParty/mallocMC/include' -isystem $(ROOT)/thirdParty/nlohmann_json/single_include -isystem $(IO_ROOT)/include -isystem $(ROOT)/thirdParty/alpaka/include -isystem $(CUDA_HOME)/targets/x86_64-linux/include -O3 -DNDEBUG -std=c++20 '--generate-code=arch=compute_80,code=[compute_80,sm_80]' --extended-lambda --expt-relaxed-constexpr --display-error-number -x cu $(SYS_INCLUDES) -c $< -o $@

$(OBJ)/build_devcheck_StorageDevcheck.x.cpp.o: $(ROOT)/build/devcheck/StorageDevcheck.x.cpp FORCE
	@mkdir -p $(OBJ)
	$(NVCC) -forward-unknown-to-host-compiler '-ccbin=$(GCC_ROOT)/bin/g++' -DACCLIB_USE_ASYNC_QUEUES=1 -DACCLIB_VERBOSE_LVL=0 -DADIOS2_USE_MPI -DADIOS2_VERSION_MAJOR=2 -DADIOS2_VERSION_MINOR=10 -DADIOS2_VERSION_PATCH=2 -DALPAKA_ACC_GPU_CUDA_ENABLED -DALPAKA_ACC_GPU_CUDA_ONLY_MODE -DALPAKA_BLOCK_SHARED_DYN_MEMBER_ALLOC_KIB=47 -DALPAKA_DEBUG=0 -DBOOST_CONTAINER_DYN_LINK -DBOOST_CONTAINER_NO_LIB -DBOOST_NO_AUTO_PTR -DBOOST_PROGRAM_OPTIONS_DYN_LINK -DBOOST_PROGRAM_OPTIONS_NO_LIB -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_ID=GNU -DCMAKE_CXX_COMPILER_VERSION=12.5.0 -DCMAKE_SYSTEM=Linux-5.14.0-570.58.1.el9_6.x86_64 -DCMAKE_SYSTEM_PROCESSOR=x86_64 -DCMAKE_VERSION=4.4.1 -DCODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES=0 -DCODE_VERBOSE_LVL=1 -DENABLE_PARTICLE_MESH_DATA=1 -DJSON_HAS_RANGES=0 -DJSON_USE_IMPLICIT_CONVERSIONS=0 -DPARAM_ENABLE_IONIZERS=1 -DPARAM_PULSE_ENVELOPE_TIME_SI=1.5e-15 -DPARAM_SPATIAL_DIM=AXES2 -DPARAM_WITH_IONS=1 '-DPLASMASIM_GIT_COMMIT="unknown"' -DTOML11_DISABLE_SOURCE_LOCATION '-I$(ROOT)/share/plasmasim/examples/PlasmaWakeAcceleration/include' '-I$(ROOT)/include' '-I$(ROOT)/include' '-I$(ROOT)/thirdParty/mallocMC/include' -isystem $(ROOT)/thirdParty/nlohmann_json/single_include -isystem $(IO_ROOT)/include -isystem $(ROOT)/thirdParty/alpaka/include -isystem $(CUDA_HOME)/targets/x86_64-linux/include -O3 -DNDEBUG -std=c++20 '--generate-code=arch=compute_80,code=[compute_80,sm_80]' --extended-lambda --expt-relaxed-constexpr --display-error-number -x cu $(SYS_INCLUDES) -c $< -o $@

all: $(OBJ)/include_plasmasim_simulation_stage_ParticleAdvance.x.cpp.o $(OBJ)/include_plasmasim_simulation_stage_ParticleEdgeOptions.x.cpp.o $(OBJ)/build_devcheck_StorageDevcheck.x.cpp.o

clean:
	rm -rf $(OBJ)
# objects depend on FORCE: header edits are always recompiled (no dependency scan)
FORCE:
.PHONY: all clean FORCE

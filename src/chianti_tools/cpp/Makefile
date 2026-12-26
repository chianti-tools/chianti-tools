# Native C++ CEL and PIE shared libraries. GNU Make + GCC/Clang/MinGW.
# Platform conventions adapted from XSTAR-tools; explicit command-line PLATFORM
# wins over host detection. An unrelated environment PLATFORM is ignored.
HOST_UNAME_S := $(shell uname -s 2>/dev/null || echo Unknown)
HOST_UNAME_M := $(shell uname -m 2>/dev/null || echo Unknown)
ifeq ($(origin PLATFORM),command line)
  DETECTED_PLATFORM := $(PLATFORM)
else ifeq ($(OS),Windows_NT)
  DETECTED_PLATFORM := windows
else ifneq ($(filter MINGW% MSYS% CYGWIN%,$(HOST_UNAME_S)),)
  DETECTED_PLATFORM := windows
else ifeq ($(HOST_UNAME_S),Darwin)
  DETECTED_PLATFORM := macos
else
  DETECTED_PLATFORM := linux
endif
override PLATFORM := $(DETECTED_PLATFORM)

ifeq ($(PLATFORM),linux)
  SHLIB_EXT := .so
  SHLIB_PREFIX := lib
  PIC_FLAGS ?= -fPIC
  SHLIB_LDFLAGS ?= -shared
else ifeq ($(PLATFORM),macos)
  SHLIB_EXT := .dylib
  SHLIB_PREFIX := lib
  PIC_FLAGS ?= -fPIC
  SHLIB_LDFLAGS ?= -dynamiclib
else ifeq ($(PLATFORM),windows)
  SHLIB_EXT := .dll
  # The existing CEL loaders expect ctcel.dll and ctcel_f90.dll.
  SHLIB_PREFIX :=
  PIC_FLAGS ?=
  SHLIB_LDFLAGS ?= -shared -Wl,--export-all-symbols
else
  $(error unsupported PLATFORM=$(PLATFORM); expected linux, macos, or windows)
endif

# Extra caller linker flags are additive, not a replacement for shared linking.
LDFLAGS ?=
ifeq ($(PLATFORM),macos)
  SHLIB_TARGET_LDFLAGS = $(SHLIB_LDFLAGS) -Wl,-install_name,@rpath/$(@F)
else
  SHLIB_TARGET_LDFLAGS = $(SHLIB_LDFLAGS)
endif

# Avoid races for the legacy "make -j clean all" invocation. Normal all/cel/pie
# builds are parallel; clean and all combined are deliberately serial.
ifneq ($(filter clean,$(MAKECMDGOALS)),)
  .NOTPARALLEL:
endif
.DELETE_ON_ERROR:
.DEFAULT_GOAL := all

ifeq ($(PLATFORM),macos)
  ifneq ($(filter default undefined,$(origin CXX)),)
    CXX := clang++
  endif
endif
CXX ?= g++
# Preserve the v0.3.122 separate multiply/add rounding on macOS, Windows and Linux ARM64.
# External compiler flags remain fully supported; custom builds must qualify separately.
ifneq ($(filter macos windows,$(PLATFORM)),)
  SCIENCE_FP_FLAGS := -ffp-contract=off
else ifeq ($(PLATFORM),linux)
  ifneq ($(filter aarch64 arm64,$(HOST_UNAME_M)),)
    SCIENCE_FP_FLAGS := -ffp-contract=off
  endif
endif
CXXFLAGS ?= -O3 -std=c++17 $(PIC_FLAGS) -Wall -Wextra $(SCIENCE_FP_FLAGS)

CEL_TARGET := $(SHLIB_PREFIX)ctcel$(SHLIB_EXT)
PIE_TARGET := $(SHLIB_PREFIX)ctpie$(SHLIB_EXT)
CEL_SRC := ct_cel_backend.cpp
PIE_SRC := ct_pie_backend.cpp

.PHONY: all clean cel pie print-config
all: $(CEL_TARGET) $(PIE_TARGET)
cel: $(CEL_TARGET)
pie: $(PIE_TARGET)

$(CEL_TARGET): $(CEL_SRC) Makefile
	$(CXX) $(CXXFLAGS) $(SHLIB_TARGET_LDFLAGS) -o $@ $< $(LDFLAGS)

$(PIE_TARGET): $(PIE_SRC) Makefile
	$(CXX) $(CXXFLAGS) $(SHLIB_TARGET_LDFLAGS) -o $@ $< $(LDFLAGS)

print-config:
	@printf '%s\n' "PLATFORM=$(PLATFORM)" "HOST_UNAME_S=$(HOST_UNAME_S)" "HOST_UNAME_M=$(HOST_UNAME_M)" "CXX=$(CXX)" "CXXFLAGS=$(CXXFLAGS)" "LDFLAGS=$(LDFLAGS)" "SHLIB_EXT=$(SHLIB_EXT)" "SHLIB_PREFIX=$(SHLIB_PREFIX)" "PIC_FLAGS=$(PIC_FLAGS)" "SHLIB_LDFLAGS=$(SHLIB_LDFLAGS)" "CEL_TARGET=$(CEL_TARGET)" "PIE_TARGET=$(PIE_TARGET)"

# Remove generated artifacts for all platforms, including legacy library names.
clean:
	rm -f libctrt.so libctrt.dylib ctrt.dll libctrt.a ct_rt_backend.o ct_rt_spectral.o ct_rt_equilibrium.o ct_rt_cooling.o ct_rt_cooling_total.o ct_rt_thermal.o
	rm -f libctsynth.so libctsynth.dylib ctsynth.dll
	rm -f libctcel.so libctpie.so libctcel.dylib libctpie.dylib ctcel.dll ctpie.dll libctcel.dll libctpie.dll \
	      libctpop.so libctpop.dylib ctpop.dll libctpop.dll libpieicf_hheo*.so libpieicf_hheo*.dylib libpieicf_hheo*.dll \
	      libctcel.dll.a libctpie.dll.a ctcel.dll.a ctpie.dll.a ct_cel_backend.o ct_pie_backend.o

# Optional synthesis library; serial by default for portable builds.
# Use make synth OPENMP=1 (or supply OMP_FLAGS for non-GNU toolchains).
# synth is deliberately phony: every invocation recompiles, including a
# switch of OPENMP/OMP_FLAGS. No stale serial library or -B needed.
SYNTH_TARGET := $(SHLIB_PREFIX)ctsynth$(SHLIB_EXT)
OPENMP ?= 0
ifneq ($(OPENMP),0)
  ifneq ($(OPENMP),1)
    $(error OPENMP must be 0 or 1)
  endif
endif
ifeq ($(OPENMP),1)
OMP_FLAGS ?= -fopenmp
else
OMP_FLAGS ?=
endif
.PHONY: synth
synth:
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) $(SHLIB_LDFLAGS) -o $(SYNTH_TARGET) ct_synth_backend.cpp $(LDFLAGS) $(OMP_FLAGS)

# M12.1 standalone ABI foundation. Explicit opt-in; existing default wheels
# and CEL/PIE builds are unchanged. No Python or hydro framework dependency.
RT_TARGET := $(SHLIB_PREFIX)ctrt$(SHLIB_EXT)
AR ?= ar
.PHONY: rt rt-static
rt:
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) $(SHLIB_TARGET_LDFLAGS) -o $(RT_TARGET) ct_rt_backend.cpp ct_rt_spectral.cpp ct_rt_equilibrium.cpp ct_rt_cooling.cpp ct_rt_cooling_total.cpp ct_rt_thermal.cpp $(LDFLAGS) $(OMP_FLAGS)
rt-static:
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_backend.cpp -o ct_rt_backend.o
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_spectral.cpp -o ct_rt_spectral.o
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_equilibrium.cpp -o ct_rt_equilibrium.o
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_cooling.cpp -o ct_rt_cooling.o
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_cooling_total.cpp -o ct_rt_cooling_total.o
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(OMP_FLAGS) -c ct_rt_thermal.cpp -o ct_rt_thermal.o
	# Recreate archive: ar rcs alone retains obsolete extension members.
	rm -f libctrt.a
	$(AR) rcs libctrt.a ct_rt_backend.o ct_rt_spectral.o ct_rt_equilibrium.o ct_rt_cooling.o ct_rt_cooling_total.o ct_rt_thermal.o

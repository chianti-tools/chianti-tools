# Native Fortran CEL shared library. GNU Make + GNU Fortran.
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

# GNU Make's built-in FC=f77 is not the desired default. Honor environment
# and command-line FC, including compiler wrappers or explicit versioned names.
ifneq ($(filter default undefined,$(origin FC)),)
  FC := gfortran
endif
# Preserve the v0.3.122 separate multiply/add rounding on macOS, Windows and Linux ARM64.
# External compiler flags remain fully supported; custom builds must qualify separately.
ifneq ($(filter macos windows,$(PLATFORM)),)
  SCIENCE_FP_FLAGS := -ffp-contract=off
else ifeq ($(PLATFORM),linux)
  ifneq ($(filter aarch64 arm64,$(HOST_UNAME_M)),)
    SCIENCE_FP_FLAGS := -ffp-contract=off
  endif
endif
FFLAGS ?= -O3 $(PIC_FLAGS) -ffree-line-length-none $(SCIENCE_FP_FLAGS)

LIB := $(SHLIB_PREFIX)ctcel_f90$(SHLIB_EXT)
SRC := ct_cel_backend.f90

.PHONY: all clean print-config
all: $(LIB)

$(LIB): $(SRC) Makefile
	$(FC) $(FFLAGS) $(SHLIB_TARGET_LDFLAGS) -o $@ $< $(LDFLAGS)

print-config:
	@printf '%s\n' "PLATFORM=$(PLATFORM)" "HOST_UNAME_S=$(HOST_UNAME_S)" "HOST_UNAME_M=$(HOST_UNAME_M)" "FC=$(FC)" "FFLAGS=$(FFLAGS)" "LDFLAGS=$(LDFLAGS)" "SHLIB_EXT=$(SHLIB_EXT)" "SHLIB_PREFIX=$(SHLIB_PREFIX)" "PIC_FLAGS=$(PIC_FLAGS)" "SHLIB_LDFLAGS=$(SHLIB_LDFLAGS)" "LIB=$(LIB)"

clean:
	rm -f libctcel_f90.so libctcel_f90.dylib ctcel_f90.dll libctcel_f90.dll \
	      libctpop_f90.so libctpop_f90.dylib ctpop_f90.dll libctpop_f90.dll \
	      libctcel_f90.dll.a ctcel_f90.dll.a ct_cel_backend.o ct_cel_backend_f90_mod.mod

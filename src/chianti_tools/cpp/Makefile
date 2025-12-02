CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fPIC -Wall -Wextra
LDFLAGS ?= -shared

CEL_TARGET := libctcel.so
CEL_SRC := ct_cel_backend.cpp
PIE_TARGET := libctpie.so
PIE_SRC := ct_pie_backend.cpp

.PHONY: all clean cel pie

all: $(CEL_TARGET) $(PIE_TARGET)

cel: $(CEL_TARGET)

pie: $(PIE_TARGET)

$(CEL_TARGET): $(CEL_SRC)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $<

$(PIE_TARGET): $(PIE_SRC)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $<

clean:
	rm -f $(CEL_TARGET) $(PIE_TARGET) libctpop.so libpieicf_hheo*.so

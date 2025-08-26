FC = gfortran
FFLAGS ?= -O3 -fPIC
LIB = libctpop_f90.so
SRC = ct_populations_f90.f90

all: $(LIB)

$(LIB): $(SRC)
	$(FC) $(FFLAGS) -shared -o $(LIB) $(SRC)

clean:
	rm -f $(LIB) *.o *.mod

.PHONY: all clean

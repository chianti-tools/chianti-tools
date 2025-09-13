FC = gfortran
FFLAGS ?= -O3 -fPIC -ffree-line-length-none
LIB = libctpop_f90.so
SRC = ct_populations.f90

all: $(LIB)

$(LIB): $(SRC)
	$(FC) $(FFLAGS) -shared -o $(LIB) $(SRC)

clean:
	rm -f $(LIB) *.o *.mod

.PHONY: all clean

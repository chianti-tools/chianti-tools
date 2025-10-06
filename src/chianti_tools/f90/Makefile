FC ?= gfortran
FFLAGS ?= -O3 -fPIC -ffree-line-length-none
LIB = libctcel_f90.so
SRC = ct_cel_backend.f90

all: $(LIB)

$(LIB): $(SRC)
	$(FC) $(FFLAGS) -shared -o $(LIB) $(SRC)

clean:
	rm -f $(LIB) libctcel_f90.so *.o *.mod

.PHONY: all clean

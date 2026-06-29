CXX_FLAGS=-std=c++17 -O3

.PHONY : clean
ROOT_DIR := $(dir $(realpath $(lastword $(MAKEFILE_LIST))))
HTSLIB_INCLUDE=$(ROOT_DIR)ext/htslib
HTSLIB_LIB=$(ROOT_DIR)ext/htslib
HTSLIB_FLAGS=-L $(HTSLIB_LIB) -lhts -Wl,-rpath $(HTSLIB_LIB)
OTHER_INCLUDE=ext/

columnar: src/columnar.cpp src/msa_chunker.hpp 
	${CXX} ${CXX_FLAGS} -o columnar src/columnar.cpp -I $(HTSLIB_INCLUDE) -I $(OTHER_INCLUDE) $(HTSLIB_FLAGS)

clean:
	rm -f columnar

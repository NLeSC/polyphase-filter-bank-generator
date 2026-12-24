# A quick build for working in this directory. To build, install and use the
# library from other projects, use CMake (see README.md).

CC		= g++
CC_FLAGS	= -std=c++20 -g -O2 -Wall -pthread -Iinclude
CC_LINK_FLAGS	= -lfftw3f -pthread

# The library: public headers in include/pfb, sources and private headers in src.
LIB		= src/libpfb.a
LIB_OBJECTS	= src/FilterBank.o src/FIR.o src/PPF.o src/OversampledPPF.o src/InversePPF.o src/FFT.o src/FFTWPlannerLock.o
HEADERS		= $(wildcard include/pfb/*.h) src/FFT.h

# The demo programs, in demo/.
GENERATOR	= demo/polyphase-filter-bank-generator
RECONSTRUCTION	= demo/reconstruction-demo

# The web demo, in web/. Not part of `all`: httplib.h takes a while to compile.
WEB_DEMO	= web/pfb-web-demo

all:	$(LIB) $(GENERATOR) $(RECONSTRUCTION)

src/%.o:	src/%.cc $(HEADERS)
		$(CC) $(CC_FLAGS) -c $< -o $@

$(LIB):		$(LIB_OBJECTS)
		rm -f $@
		ar rcs $@ $(LIB_OBJECTS)

$(GENERATOR):	demo/Main.cc $(LIB) $(HEADERS)
		$(CC) $(CC_FLAGS) demo/Main.cc $(LIB) -o $@ $(CC_LINK_FLAGS)

$(RECONSTRUCTION):	demo/ReconstructionDemo.cc $(LIB) $(HEADERS)
		$(CC) $(CC_FLAGS) demo/ReconstructionDemo.cc $(LIB) -o $@ $(CC_LINK_FLAGS)

demo:	$(RECONSTRUCTION)
		./$(RECONSTRUCTION)

demo/reconstruction.pdf:	$(RECONSTRUCTION) demo/reconstruction.gnuplot
		cd demo && ./reconstruction-demo reconstruction.data && gnuplot reconstruction.gnuplot > reconstruction.pdf

$(WEB_DEMO):	web/server.cc third_party/httplib/httplib.h $(LIB) $(HEADERS)
		$(CC) $(CC_FLAGS) -isystem third_party/httplib -DPFB_WEB_ROOT='"$(CURDIR)/web/static"' web/server.cc $(LIB) -o $@ $(CC_LINK_FLAGS)

web-demo:	$(WEB_DEMO)
		./$(WEB_DEMO)

tests/run_tests:	tests/run_tests.cc $(LIB) $(HEADERS)
		$(CC) $(CC_FLAGS) tests/run_tests.cc $(LIB) -o $@ $(CC_LINK_FLAGS)

test:	tests/run_tests
		./tests/run_tests tests/data

plot:	$(GENERATOR)
	cd demo && ./polyphase-filter-bank-generator 32 16 HAMMING > HAMMING-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 BLACKMAN > BLACKMAN-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 GAUSSIAN > GAUSSIAN-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 KAISER > KAISER-example.data
	cd demo && gnuplot example.gnuplot > example.pdf

clean:
	rm -f src/*.o $(LIB) *~ $(GENERATOR) $(RECONSTRUCTION) $(WEB_DEMO) tests/run_tests demo/reconstruction.data demo/reconstruction.pdf demo/*-example.data demo/example.pdf

.PHONY: all demo web-demo test plot clean

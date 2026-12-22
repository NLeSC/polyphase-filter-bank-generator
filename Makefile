CC		= g++
CC_FLAGS	= -std=c++20 -g -O2 -Wall -pthread
CC_LINK_FLAGS	= -lfftw3f -pthread

# The reusable filter bank code, in the main directory.
LIB_OBJECTS	= FilterBank.o FIR.o PPF.o OversampledPPF.o InversePPF.o FFT.o
HEADERS		= Types.h FilterBank.h FIR.h PPF.h OversampledPPF.h InversePPF.h FFT.h FFTWPlannerLock.h

# The demo programs, in demo/.
GENERATOR	= demo/polyphase-filter-bank-generator
RECONSTRUCTION	= demo/reconstruction-demo

all:	$(GENERATOR) $(RECONSTRUCTION)

%.o:		%.cc
		$(CC) $(CC_FLAGS) -c $< -o $@

$(LIB_OBJECTS):	$(HEADERS)

$(GENERATOR):	demo/Main.cc $(LIB_OBJECTS) $(HEADERS)
		$(CC) $(CC_FLAGS) -I. demo/Main.cc $(LIB_OBJECTS) -o $@ $(CC_LINK_FLAGS)

$(RECONSTRUCTION):	demo/ReconstructionDemo.cc $(LIB_OBJECTS) $(HEADERS)
		$(CC) $(CC_FLAGS) -I. demo/ReconstructionDemo.cc $(LIB_OBJECTS) -o $@ $(CC_LINK_FLAGS)

demo:	$(RECONSTRUCTION)
		./$(RECONSTRUCTION)

demo/reconstruction.pdf:	$(RECONSTRUCTION) demo/reconstruction.gnuplot
		cd demo && ./reconstruction-demo reconstruction.data && gnuplot reconstruction.gnuplot > reconstruction.pdf

tests/run_tests:	tests/run_tests.cc $(LIB_OBJECTS) $(HEADERS)
		$(CC) $(CC_FLAGS) -I. tests/run_tests.cc $(LIB_OBJECTS) -o $@ $(CC_LINK_FLAGS)

test:	tests/run_tests
		./tests/run_tests tests/data

plot:	$(GENERATOR)
	cd demo && ./polyphase-filter-bank-generator 32 16 HAMMING > HAMMING-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 BLACKMAN > BLACKMAN-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 GAUSSIAN > GAUSSIAN-example.data
	cd demo && ./polyphase-filter-bank-generator 32 16 KAISER > KAISER-example.data
	cd demo && gnuplot example.gnuplot > example.pdf

clean:
	rm -f *.o *~ $(GENERATOR) $(RECONSTRUCTION) tests/run_tests demo/reconstruction.data demo/reconstruction.pdf demo/*-example.data demo/example.pdf

.PHONY: all demo test plot clean

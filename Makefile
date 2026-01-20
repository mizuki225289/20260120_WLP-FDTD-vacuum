OBJS = main.o 2dMemory.o calcH.o calcWLPcoef.o composeMatA.o index.o Jr.o Jr_test.o \
Laguerre.o output_Et.o PECboundary.o r_theta.o toTimeDomain.o update_beta.o update_sum.o \
makePMLarray.o PMLparameter.o calc_eh.o

main: $(OBJS)
	g++ -o $@ $(OBJS)

%.o: %.cpp const.h head.h
	g++ -c -Wall $<
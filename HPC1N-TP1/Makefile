CC= gcc

#CFLAGS= -O0
CFLAGS= -O3 -funroll-loops -Wvector-operation-performance
#CFLAGS= -Ofast -funroll-loops -Wvector-operation-performance

CFLAGS+= -fopenmp `pkg-config --cflags openblas`
# Extra flags, e.g.: make EXTRA=-DNOWAIT EXECNAME=MatrixProduct_nowait
CFLAGS+= $(EXTRA)
LDFLAGS= `pkg-config --libs openblas`

SOURCES= init.c kernel.c main.c 

EXECNAME= MatrixProduct


all:
	$(CC) $(CFLAGS) $(LDFLAGS) -o $(EXECNAME) $(SOURCES) -lm -lopenblas

clean:
	rm -f *.o core $(EXECNAME)




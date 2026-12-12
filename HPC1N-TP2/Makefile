CC     = gcc
CFLAGS = -O3 -Wall -fopenmp

all: hqs hqs_numa

hqs: hyperquicksort.c
	$(CC) $(CFLAGS) -o $@ $<

hqs_numa: hyperquicksort_numa.c
	$(CC) $(CFLAGS) -o $@ $<

clean:
	rm -f hqs hqs_numa

.PHONY: all clean

CC     = gcc
CFLAGS = -O3 -Wall -fopenmp

all: hqs

hqs: hyperquicksort.c
	$(CC) $(CFLAGS) -o $@ $<

clean:
	rm -f hqs

.PHONY: all clean

#!/bin/bash
# TP2-3 - Verification and measurement campaign of the hyper-quicksort (2.6 and 3)
# Usage (on a reserved Kyle node, in the HPC1N-TP2 folder):
#   bash run_campagne.sh          -> verification + all measurements
#   bash run_campagne.sh verif    -> verification only
# Results:
#   resultats_campagne.txt : full output of the programs
#   resultats_campagne.csv : one line per run, read by analyse.py

THREADS="1 2 4 8 16 32"
SIZES="100000 1000000 10000000 100000000"
RUNS=3                       # Runs of the parallel sort for each configuration

OUT=resultats_campagne.txt
CSV=resultats_campagne.csv

# One thread per physical core, threads 0..7 on the 1st processor and 8..15 on
# the 2nd one. With 32 threads, 2 threads per physical core (hyperthreading).
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_DYNAMIC=false

echo "### Compilation"
make clean > /dev/null
make || exit 1

{
  echo "### Measurement conditions"
  echo "Date: $(date '+%Y-%m-%d %H:%M')"
  echo "Host: $(hostname)"
  echo "OS: $(uname -sr)"
  lscpu | grep -E "Model name|^CPU\(s\)|Thread|Core|Socket|NUMA|L1d|L2|L3|MHz"
  free -g | head -2
  echo "Compiler: $(gcc --version | head -1)"
  echo "Options: $(grep '^CFLAGS' Makefile)"
  echo "OMP_PLACES=$OMP_PLACES OMP_PROC_BIND=$OMP_PROC_BIND"
  echo "Other users on the node:"; who | awk '{print $1}' | sort -u
  echo "Sizes: $SIZES / threads: $THREADS / runs per configuration: $RUNS"
} | tee $OUT

echo
echo "### Thread placement (16 threads)" | tee -a $OUT
OMP_DISPLAY_AFFINITY=TRUE ./hqs -t 16 2>&1 | grep -i -E "thread|affinity" | tee -a $OUT

echo
echo "### Verification: 16 threads x 32 values, lists printed" | tee -a $OUT
./hqs -t 16 -v | tee -a $OUT
./hqs_numa -t 16 -v | tee -a $OUT
for exe in hqs hqs_numa; do
  for p in 0 1; do
    for t in 1 2 4 8 16 32; do
      ./$exe -t $t -n 1000003 -p $p | grep -q "Verification: OK" \
        || { echo "ERREUR: $exe -t $t -p $p" | tee -a $OUT; exit 1; }
    done
  done
done
echo "Verification OK for 1 to 32 threads (1000003 values, pivots 0 and 1)" | tee -a $OUT

[ "$1" = "verif" ] && exit 0

echo
echo "### Measurements" | tee -a $OUT
echo "version;pivot;n;threads;run;t_qsort;t_local;t_hqs;imbalance;ok;realloc" > $CSV
for n in $SIZES; do
  for exe in hqs hqs_numa; do
    for p in 0 1; do
      for t in $THREADS; do
        echo "=== $exe -n $n -t $t -p $p ===" | tee -a $OUT
        ./$exe -n $n -t $t -p $p -r $RUNS > tmp_run.txt
        cat tmp_run.txt >> $OUT
        grep "^CSV;" tmp_run.txt | sed 's/^CSV;//' >> $CSV
        grep -E "^Run|^Best" tmp_run.txt
      done
    done
  done
done
rm -f tmp_run.txt
echo "Done: $CSV"

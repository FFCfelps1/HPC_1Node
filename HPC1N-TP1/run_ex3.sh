#!/bin/bash
# EX3 - kernel 3 (ikj) parallelized on the i, k and j loops, 4096x4096, -O3.
# Usage (on the Kyle node, in the HPC1N-TP1 folder):
#   bash run_ex3.sh            -> verification + all measurements
#   bash run_ex3.sh verif      -> verification only
# Results are written to resultados_ex3.txt

OUT=resultados_ex3.txt

# Thread counts = columns of the first table of the "One-node-Kyle" sheet
NT_I="1 2 4 8 12 15 16 17 24 31 32 33 64"
NT_K="1 2 4 8 12 15 16 17 24 31 32 33"
NT_J="1 2 4 8 12 15 16"

module load openblas/0.3.34/gcc-15.3.0-openmp 2>/dev/null
export OPENBLAS_NUM_THREADS=1

grep -q "^#define SIZE *4096" kernel.h || { echo "ERREUR: SIZE doit etre 4096 dans kernel.h"; exit 1; }

echo "### Compilation"
make clean > /dev/null
make || exit 1
make EXTRA=-DNOWAIT EXECNAME=MatrixProduct_nowait || exit 1

echo
echo "### Verification: the 3 values of C must be identical for 1 and 4 threads"
for exe in MatrixProduct MatrixProduct_nowait; do
  for loop in i k j; do
    [ "$exe" = "MatrixProduct_nowait" ] && [ "$loop" = "i" ] && continue
    for nt in 1 4; do
      echo "=== $exe -l $loop -nt $nt ==="
      ./$exe -k 3 -l $loop -nt $nt | grep -E "C\[|Gigaflops"
    done
  done
done

[ "$1" = "verif" ] && exit 0

measure () {   # $1 = executable, $2 = loop, $3 = label, $4 = thread list
  for nt in $4; do
    for rep in 1 2; do
      g=$(./$1 -k 3 -l $2 -nt $nt | grep "Total Gigaflops" | awk '{print $NF}')
      echo "$3 nt=$nt rep=$rep : $g" | tee -a $OUT
    done
  done
}

echo
echo "### Measurements (2 runs per test) -> $OUT"
: > $OUT
measure MatrixProduct        i "i"         "$NT_I"
measure MatrixProduct        k "k"         "$NT_K"
measure MatrixProduct_nowait k "k-nowait"  "$NT_K"
measure MatrixProduct        j "j"         "$NT_J"
measure MatrixProduct_nowait j "j-nowait"  "$NT_J"
echo "### Fini"

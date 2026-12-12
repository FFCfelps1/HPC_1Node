#!/bin/bash
# Kernel 5 (ikj, sections + tasks), 4096x4096, -O3.
# Usage (on the Kyle node, in the HPC1N-TP1 folder):
#   bash run_tasks.sh verif    -> verification only
#   bash run_tasks.sh          -> verification + all measurements
#   bash run_tasks.sh mesures  -> measurements only
# Measurements already in the results file are kept and skipped, so an
# interrupted run can be resumed (on the same node only).
# Results are written to resultados_tasks.txt

OUT=resultados_tasks.txt
NT="1 2 4 8 16 24 31 32 64"
LPTS="1 4 16 64 256"

module load openblas/0.3.34/gcc-15.3.0-openmp 2>/dev/null

grep -q "^#define SIZE *4096" kernel.h || { echo "ERREUR: SIZE doit etre 4096 dans kernel.h"; exit 1; }

echo "### Compilation"
make || exit 1

# The 3 control values of C, on one line
values () { ./MatrixProduct "$@" | grep "C\[" | awk '{print $NF}' | tr '\n' ' '; }

if [ "$1" != "mesures" ]; then
echo
echo "### Verification: same 3 values as the sequential kernel 3"
REF=$(values -k 3 -l i -nt 1)
echo "reference: $REF"
[ -n "$REF" ] || { echo "ERREUR: pas de reference"; exit 1; }
for lpt in 1 7 16; do
  for nt in 1 4 5; do
    export LPT=$lpt
    V=$(values -k 5 -nt $nt)
    if [ "$V" = "$REF" ]; then echo "LPT=$lpt nt=$nt : OK"
    else echo "LPT=$lpt nt=$nt : DIFFERENT -> $V"; exit 1; fi
  done
done
fi

[ "$1" = "verif" ] && exit 0

echo
echo "### Measurements (2 runs per test) -> $OUT"
if [ -s "$OUT" ]; then
  OLD=$(head -1 "$OUT" | awk '{print $2}')
  if [ "$OLD" != "$(hostname)" ]; then
    echo "ERREUR: $OUT vient de $OLD, pas de $(hostname). Renommer ce fichier pour tout remesurer."
    exit 1
  fi
else
  echo "# $(hostname) $(date)" > "$OUT"
fi

# $1 = label, other args = program options
measure () {
  local label="$1"; shift
  if grep -q "^$label : [0-9]" "$OUT"; then echo "$label : deja mesure"; return; fi
  local g
  g=$(./MatrixProduct "$@" | grep "Total Gigaflops" | awk '{print $NF}')
  if [ -n "$g" ]; then echo "$label : $g" | tee -a "$OUT"
  else echo "$label : ECHEC"; fi
}

for nt in $NT; do
  for rep in 1 2; do
    measure "k3-i nt=$nt rep=$rep" -k 3 -l i -nt $nt
  done
  for lpt in $LPTS; do
    export LPT=$lpt
    for rep in 1 2; do
      measure "k5 LPT=$lpt nt=$nt rep=$rep" -k 5 -nt $nt
    done
  done
done
echo "### Fini"

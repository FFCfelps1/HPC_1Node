/*********************************************************************************/
/* HPC-1N TP2-3 - Hyper-quicksort on a hypercube of 2^d OpenMP threads           */
/* 1st approach: 2 shared data tables allocated by the main thread (2.2) and     */
/*               2 shared metadata tables (2.3)                                  */
/*                                                                               */
/* Compile: gcc -O3 -Wall -fopenmp -o hqs hyperquicksort.c                       */
/* Run:     ./hqs [-t nbThreads] [-n nbValues] [-p pivot] [-r nbRuns]            */
/*                [-s seed] [-v]                                                 */
/*   -t : nb of threads, power of 2 between 1 and 64 (default 16)                */
/*   -n : total nb of values (default 32 x nbThreads)                            */
/*   -p : pivot choice, 0 = median of the 1st non-empty list of the sub-cube     */
/*        (course version, default), 1 = median of the medians of all the lists  */
/*        of the sub-cube                                                        */
/*   -r : nb of runs of the parallel sort on the same data (default 1)           */
/*   -s : seed of the random generator (default 42)                              */
/*   -v : print the lists of each thread (use it with small lists only)          */
/*********************************************************************************/ 

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <omp.h>

/*-------------------------------------------------------------------------------*/
/* Constants                                                                     */
/*-------------------------------------------------------------------------------*/
#define MAX_TH       64          // Max nb of threads (hypercube of dimension 6)
#define DEFAULT_TH   16          // 16 physical cores of a Kyle node
#define NB_VALS_TH   32          // Default nb of values per thread (2.1)
#define DEFAULT_SEED 42

/*-------------------------------------------------------------------------------*/
/* Metadata describing one data table (2.3)                                      */
/*-------------------------------------------------------------------------------*/
typedef struct {
  int start[MAX_TH];   // Index of the first value of the list of each thread
  int size[MAX_TH];    // Nb of values of the list of each thread
  int split[MAX_TH];   // Nb of values < pivot (= division point of the list)
} Meta_t;

/*-------------------------------------------------------------------------------*/
/* Shared data (declared outside the parallel region)                            */
/*-------------------------------------------------------------------------------*/
double *Tab[2];        // Data tables: Tab[s] is read, Tab[1-s] is written (2.2)
Meta_t  Meta[2];       // Meta[s]: start of the step, Meta[1-s]: end of the step
double  Pivot[MAX_TH]; // Pivot of each sub-hypercube, stored at its leader index

int NbTh      = DEFAULT_TH;  // Nb of threads = nb of nodes of the hypercube
int Dim       = 4;           // Dimension of the hypercube: NbTh = 2^Dim
int PivotMode = 0;           // See ChoosePivot()
int ThreadsOk = 1;           // 0 if OpenMP did not give us NbTh threads

double TimeStart, TimeLocal, TimeEnd;   // Measured by thread 0


/*-------------------------------------------------------------------------------*/
/* Tools                                                                         */
/*-------------------------------------------------------------------------------*/
static int CompareDoubles(const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

// Nb of values < pivot in the sorted list v[0..n-1] (binary search)
static int SplitPoint(const double *v, int n, double pivot)
{
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] < pivot) lo = mid + 1;
    else                hi = mid;
  }
  return lo;
}

// Merge 2 sorted lists a[0..na-1] and b[0..nb-1] into out (sorted)
static void Merge(const double *a, int na, const double *b, int nb, double *out)
{
  int i = 0, j = 0, k = 0;
  while (i < na && j < nb) out[k++] = (a[i] <= b[j]) ? a[i++] : b[j++];
  while (i < na) out[k++] = a[i++];
  while (j < nb) out[k++] = b[j++];
}

// Pivot of the sub-hypercube made of threads leader .. leader+cubeSize-1.
// Every list is sorted, so its median is simply its middle value.
//  - mode 0: median of the first non-empty list (the course takes the list of
//            the leader, we skip it when it is empty)
//  - mode 1: median of the medians of all the non-empty lists
static double ChoosePivot(const double *in, const Meta_t *cur, int leader,
                          int cubeSize)
{
  double med[MAX_TH];
  int nb = 0;
  for (int th = leader; th < leader + cubeSize; th++) {
    if (cur->size[th] == 0) continue;
    double m = in[cur->start[th] + cur->size[th] / 2];
    if (PivotMode == 0) return m;
    int k = nb++;                               // Insertion sort of the medians
    while (k > 0 && med[k - 1] > m) { med[k] = med[k - 1]; k--; }
    med[k] = m;
  }
  return (nb > 0) ? med[nb / 2] : 0.0;          // All lists empty: any value
}

static void PrintLists(const char *title, const double *t, const Meta_t *m)
{
  printf("%s\n", title);
  for (int th = 0; th < NbTh; th++) {
    printf("  Thread %2d (start %3d, size %3d):", th, m->start[th], m->size[th]);
    for (int v = 0; v < m->size[th]; v++)
      printf(" %.3f", t[m->start[th] + v]);
    printf("\n");
  }
}


/*-------------------------------------------------------------------------------*/
/* Hyper-quicksort (2.4), executed by each thread of the parallel region         */
/*-------------------------------------------------------------------------------*/
static void HyperQuicksort(void)
{
  int me = omp_get_thread_num();

  // The algorithm needs exactly one thread per hypercube node. All threads see
  // the same value, so they all leave here or none of them does.
  if (omp_get_num_threads() != NbTh) {
    if (me == 0) ThreadsOk = 0;
    return;
  }

  #pragma omp barrier                 // All threads are ready: start the clock
  if (me == 0) TimeStart = omp_get_wtime();

  // Local sort of the initial list of each thread
  qsort(&Tab[0][Meta[0].start[me]], Meta[0].size[me], sizeof(double),
        CompareDoubles);
  #pragma omp barrier
  if (me == 0) TimeLocal = omp_get_wtime();

  int s = 0;   // Current table (local to each thread, swapped without sync)

  for (int step = 0; step < Dim; step++) {
    double *in  = Tab[s];         // Read here
    double *out = Tab[1 - s];     // Write here
    Meta_t *cur = &Meta[s];       // Description of 'in'
    Meta_t *nxt = &Meta[1 - s];   // Description of 'out'

    int d       = Dim - 1 - step;             // Dimension of this step
    int mask    = 1 << d;
    int partner = me ^ mask;                  // Neighbour in dimension d
    int leader  = me & ~((mask << 1) - 1);    // 1st thread of my sub-cube
    int keepLow = ((me & mask) == 0);         // Bit d = 0: keep values < pivot

    // 1 - The leader of each sub-hypercube chooses its pivot
    if (me == leader)
      Pivot[leader] = ChoosePivot(in, cur, leader, 2 * mask);
    #pragma omp barrier           // Everybody needs the pivot of its sub-cube

    // 2 - Division point of my (sorted) list
    cur->split[me] = SplitPoint(&in[cur->start[me]], cur->size[me],
                                Pivot[leader]);
    #pragma omp barrier           // My partner needs my split

    // 3 - New size of my list
    int lowMe  = cur->split[me],      highMe = cur->size[me] - lowMe;
    int lowP   = cur->split[partner], highP  = cur->size[partner] - lowP;
    nxt->size[me] = keepLow ? lowMe + lowP : highMe + highP;
    #pragma omp barrier           // Everybody needs all the new sizes

    // 4 - New start of my list: sum of the new sizes of threads 0..me-1
    int newStart = 0;
    for (int th = 0; th < me; th++) newStart += nxt->size[th];
    nxt->start[me] = newStart;

    // 5 - Merge my kept part and the part of my partner (read in place)
    if (keepLow)
      Merge(&in[cur->start[me]],      lowMe,
            &in[cur->start[partner]], lowP,  &out[newStart]);
    else
      Merge(&in[cur->start[me] + lowMe],      highMe,
            &in[cur->start[partner] + lowP],  highP, &out[newStart]);
    #pragma omp barrier           // 'out' and 'nxt' are complete

    // 6 - Swap the tables (data and metadata)
    s = 1 - s;
  }

  if (me == 0) TimeEnd = omp_get_wtime();
}


/*-------------------------------------------------------------------------------*/
/* Toplevel function                                                             */
/*-------------------------------------------------------------------------------*/
static void Usage(const char *exe)
{
  fprintf(stderr, "Usage: %s [-t nbThreads] [-n nbValues] [-p 0|1] [-r nbRuns]"
                  " [-s seed] [-v]\n", exe);
  exit(EXIT_FAILURE);
}

int main(int argc, char *argv[])
{
  unsigned seed = DEFAULT_SEED;
  long nbVals = -1;
  int nbRuns = 1, verbose = 0;

  for (int a = 1; a < argc; a++) {
    if      (strcmp(argv[a], "-v") == 0)                 verbose = 1;
    else if (strcmp(argv[a], "-t") == 0 && a + 1 < argc) NbTh = atoi(argv[++a]);
    else if (strcmp(argv[a], "-n") == 0 && a + 1 < argc) nbVals = atol(argv[++a]);
    else if (strcmp(argv[a], "-p") == 0 && a + 1 < argc) PivotMode = atoi(argv[++a]);
    else if (strcmp(argv[a], "-r") == 0 && a + 1 < argc) nbRuns = atoi(argv[++a]);
    else if (strcmp(argv[a], "-s") == 0 && a + 1 < argc) seed = (unsigned) atol(argv[++a]);
    else Usage(argv[0]);
  }
  for (Dim = 0; (1 << Dim) < NbTh; Dim++) ;
  if (NbTh < 1 || NbTh > MAX_TH || (1 << Dim) != NbTh) {
    fprintf(stderr, "Error: the nb of threads must be a power of 2 <= %d\n", MAX_TH);
    return EXIT_FAILURE;
  }
  if (nbVals < 0) nbVals = (long) NB_VALS_TH * NbTh;
  if (nbVals < 1 || nbVals > INT_MAX / 2 || PivotMode < 0 || PivotMode > 1 ||
      nbRuns < 1)
    Usage(argv[0]);
  int n = (int) nbVals;

  // 2.2 - Two dynamic tables allocated by the main thread, plus the initial
  //       values (to restart each run from the same list) and a reference copy
  double *Init = malloc(n * sizeof(double));
  double *Ref  = malloc(n * sizeof(double));
  Tab[0] = malloc(n * sizeof(double));
  Tab[1] = malloc(n * sizeof(double));
  if (Init == NULL || Ref == NULL || Tab[0] == NULL || Tab[1] == NULL) {
    fprintf(stderr, "Error: memory allocation failed\n");
    return EXIT_FAILURE;
  }

  // 2.1 - Sequential generation with a fixed seed
  srand(seed);
  for (int i = 0; i < n; i++)
    Init[i] = rand() / (double)RAND_MAX;

  // 2.5 - Sequential reference: qsort of the C library on the whole list
  memcpy(Ref, Init, n * sizeof(double));
  double t0 = omp_get_wtime();
  qsort(Ref, n, sizeof(double), CompareDoubles);
  double tQsort = omp_get_wtime() - t0;

  printf("Hyper-quicksort (shared tables): %d threads, %d values, pivot %d, seed %u\n",
         NbTh, n, PivotMode, seed);
  printf("qsort (sequential): %f s\n", tQsort);

  double best = -1.0;
  int allOk = 1;
  for (int run = 1; run <= nbRuns; run++) {
    // Both tables are filled by the main thread, as asked in 2.2: with the
    // first-touch policy of Linux their pages are on the NUMA node of thread 0
    memcpy(Tab[0], Init, n * sizeof(double));
    memcpy(Tab[1], Init, n * sizeof(double));

    // 2.3 - Initial metadata: n/NbTh values per thread, the first n%NbTh
    //       threads get one more value
    int q = n / NbTh, r = n % NbTh;
    for (int th = 0; th < NbTh; th++) {
      Meta[0].start[th] = th * q + (th < r ? th : r);
      Meta[0].size[th]  = q + (th < r ? 1 : 0);
    }
    if (verbose && run == 1) PrintLists("Initial lists:", Tab[0], &Meta[0]);

    #pragma omp parallel num_threads(NbTh)
    HyperQuicksort();

    if (!ThreadsOk) {
      fprintf(stderr, "Error: could not create %d threads\n", NbTh);
      return EXIT_FAILURE;
    }

    // Results are in Tab[Dim % 2], described by Meta[Dim % 2]
    double *res = Tab[Dim % 2];
    Meta_t *m   = &Meta[Dim % 2];
    if (verbose && run == 1) PrintLists("Final lists:", res, m);

    // 2.5 - Comparison with the list sorted by qsort
    long total = 0;
    int maxSize = 0;
    for (int th = 0; th < NbTh; th++) {
      total += m->size[th];
      if (m->size[th] > maxSize) maxSize = m->size[th];
    }
    int nbErrors = 0;
    for (int i = 0; i < n; i++)
      if (res[i] != Ref[i]) nbErrors++;
    int ok = (total == n && nbErrors == 0);
    allOk = allOk && ok;

    double tHqs   = TimeEnd - TimeStart;
    double tLocal = TimeLocal - TimeStart;
    double imbal  = maxSize / ((double) n / NbTh);  // 1.0 = perfect balance
    if (best < 0.0 || tHqs < best) best = tHqs;

    if (run == 1) {
      printf("Final sizes:");
      for (int th = 0; th < NbTh; th++) printf(" %d", m->size[th]);
      printf("  (total %ld)\n", total);
    }
    printf("Run %d: hyper-quicksort %f s (initial local sorts %f s), "
           "imbalance %.3f, verification %s\n",
           run, tHqs, tLocal, imbal, ok ? "OK" : "ERROR");
    // Line read by the analysis script
    printf("CSV;shared;%d;%d;%d;%d;%.6e;%.6e;%.6e;%.4f;%d;0\n",
           PivotMode, n, NbTh, run, tQsort, tLocal, tHqs, imbal, ok);
  }

  // 2.5 - Speedup and efficiency against the sequential qsort (best run)
  double speedup = tQsort / best;
  printf("Best time: %f s, speedup vs qsort: %.2f, efficiency: %.1f %%\n",
         best, speedup, 100.0 * speedup / NbTh);
  printf("Verification: %s\n", allOk ? "OK (identical to qsort)" : "ERROR");

  free(Tab[0]);
  free(Tab[1]);
  free(Init);
  free(Ref);
  return allOk ? EXIT_SUCCESS : EXIT_FAILURE;
}

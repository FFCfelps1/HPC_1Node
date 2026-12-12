/*********************************************************************************/
/* HPC-1N TP2-3 - Hyper-quicksort on a hypercube of 2^d OpenMP threads           */
/* 2nd approach (part 3): each thread allocates its own lists, to place them in  */
/* the RAM of its NUMA node. Shared tables only hold pointers and metadata.      */
/*                                                                               */
/* Compile: gcc -O3 -Wall -fopenmp -o hqs_numa hyperquicksort_numa.c             */
/* Run:     ./hqs_numa [-t nbThreads] [-n nbValues] [-p pivot] [-r nbRuns]       */
/*                     [-s seed] [-v]                     (same as hqs)          */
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
#define NB_VALS_TH   32          // Default nb of values per thread
#define DEFAULT_SEED 42
#define MARGIN       4           // Capacity of a list = size + size/MARGIN + 16

/*-------------------------------------------------------------------------------*/
/* Shared data: tables of pointers and metadata, allocated by the main thread.   */
/* Index [s][th]: list of thread th in the tables of parity s (s = 0 or 1).      */
/*-------------------------------------------------------------------------------*/
double **Loc[2];      // Loc[s][th]: address of the list, allocated by thread th
int     *Size[2];     // Size[s][th]: nb of values of the list
int     *Cap[2];      // Cap[s][th]: nb of values the allocated list can hold
int     *Split;       // Split[th]: nb of values < pivot in the current list
int     *NbRealloc;   // NbRealloc[th]: nb of lists reallocated by thread th
double  *Pivot;       // Pivot of each sub-hypercube, stored at its leader index
double  *Init;        // Initial values, generated sequentially

int NbTh      = DEFAULT_TH;  // Nb of threads = nb of nodes of the hypercube
int Dim       = 4;           // Dimension of the hypercube: NbTh = 2^Dim
int NbVals    = 0;           // Total nb of values
int PivotMode = 0;           // See ChoosePivot()
int ThreadsOk = 1;           // 0 if OpenMP did not give us NbTh threads

double TimeStart, TimeLocal, TimeEnd;   // Measured by thread 0


/*-------------------------------------------------------------------------------*/
/* Tools (same as in hyperquicksort.c)                                           */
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

// Pivot of the sub-hypercube leader .. leader+cubeSize-1 (lists of parity s)
//  - mode 0: median of the first non-empty list
//  - mode 1: median of the medians of all the non-empty lists
static double ChoosePivot(int s, int leader, int cubeSize)
{
  double med[MAX_TH];
  int nb = 0;
  for (int th = leader; th < leader + cubeSize; th++) {
    if (Size[s][th] == 0) continue;
    double m = Loc[s][th][Size[s][th] / 2];
    if (PivotMode == 0) return m;
    int k = nb++;                               // Insertion sort of the medians
    while (k > 0 && med[k - 1] > m) { med[k] = med[k - 1]; k--; }
    med[k] = m;
  }
  return (nb > 0) ? med[nb / 2] : 0.0;
}

// Allocation of a list by the calling thread
static double *AllocList(int capacity)
{
  double *p = malloc((size_t) capacity * sizeof(double));
  if (p == NULL) {
    fprintf(stderr, "Error: memory allocation failed in thread %d\n",
            omp_get_thread_num());
    exit(EXIT_FAILURE);
  }
  return p;
}

static void PrintLists(const char *title, int s)
{
  printf("%s\n", title);
  for (int th = 0; th < NbTh; th++) {
    printf("  Thread %2d (size %3d, capacity %3d):", th, Size[s][th], Cap[s][th]);
    for (int v = 0; v < Size[s][th]; v++)
      printf(" %.3f", Loc[s][th][v]);
    printf("\n");
  }
}


/*-------------------------------------------------------------------------------*/
/* Hyper-quicksort executed by each thread of the parallel region                */
/*-------------------------------------------------------------------------------*/
static void HyperQuicksortNuma(void)
{
  int me = omp_get_thread_num();

  if (omp_get_num_threads() != NbTh) {
    if (me == 0) ThreadsOk = 0;
    return;
  }

  // Each thread allocates its 2 lists and writes them first. With the
  // first-touch policy of Linux the pages go to the NUMA node of the thread.
  int q = NbVals / NbTh, r = NbVals % NbTh;
  int mySize  = q + (me < r ? 1 : 0);
  int myStart = me * q + (me < r ? me : r);
  int cap     = mySize + mySize / MARGIN + 16;
  for (int s = 0; s < 2; s++) {
    Loc[s][me] = AllocList(cap);
    Cap[s][me] = cap;
  }
  memcpy(Loc[0][me], &Init[myStart], mySize * sizeof(double));
  memset(Loc[1][me], 0, cap * sizeof(double));
  Size[0][me] = mySize;
  NbRealloc[me] = 0;

  #pragma omp barrier                 // Lists and metadata are ready
  if (me == 0) TimeStart = omp_get_wtime();

  // Local sort of the initial list of each thread
  qsort(Loc[0][me], Size[0][me], sizeof(double), CompareDoubles);
  #pragma omp barrier
  if (me == 0) TimeLocal = omp_get_wtime();

  int s = 0;   // Parity of the current lists

  for (int step = 0; step < Dim; step++) {
    int d       = Dim - 1 - step;             // Dimension of this step
    int mask    = 1 << d;
    int partner = me ^ mask;                  // Neighbour in dimension d
    int leader  = me & ~((mask << 1) - 1);    // 1st thread of my sub-cube
    int keepLow = ((me & mask) == 0);         // Bit d = 0: keep values < pivot

    // 1 - The leader of each sub-hypercube chooses its pivot
    if (me == leader)
      Pivot[leader] = ChoosePivot(s, leader, 2 * mask);
    #pragma omp barrier           // Everybody needs the pivot of its sub-cube

    // 2 - Division point of my (sorted) list
    Split[me] = SplitPoint(Loc[s][me], Size[s][me], Pivot[leader]);
    #pragma omp barrier           // My partner needs my split

    // 3 - Size of my next list. No prefix sum here: each list has its own table.
    const double *mine = Loc[s][me], *his = Loc[s][partner];
    int lowMe = Split[me],      highMe = Size[s][me] - lowMe;
    int lowP  = Split[partner], highP  = Size[s][partner] - lowP;
    int newSize = keepLow ? lowMe + lowP : highMe + highP;

    // 4 - The next list does not fit: replace it by a bigger one. Nobody reads
    //     my lists of parity 1-s during this step, so no synchronization.
    if (newSize > Cap[1 - s][me]) {
      free(Loc[1 - s][me]);
      Cap[1 - s][me] = newSize + newSize / MARGIN + 16;
      Loc[1 - s][me] = AllocList(Cap[1 - s][me]);
      NbRealloc[me]++;
    }

    // 5 - Merge my kept part and the part of my partner (read in his list)
    if (keepLow)
      Merge(mine, lowMe, his, lowP, Loc[1 - s][me]);
    else
      Merge(mine + lowMe, highMe, his + lowP, highP, Loc[1 - s][me]);
    Size[1 - s][me] = newSize;
    #pragma omp barrier           // All the new lists are complete

    // 6 - Swap the parity of the lists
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
  NbVals = (int) nbVals;
  int n = NbVals;

  // Sequential allocation of the shared tables of pointers and metadata
  for (int s = 0; s < 2; s++) {
    Loc[s]  = calloc(NbTh, sizeof(double *));
    Size[s] = calloc(NbTh, sizeof(int));
    Cap[s]  = calloc(NbTh, sizeof(int));
  }
  Split     = calloc(NbTh, sizeof(int));
  NbRealloc = calloc(NbTh, sizeof(int));
  Pivot     = calloc(NbTh, sizeof(double));
  Init      = malloc(n * sizeof(double));
  double *Ref = malloc(n * sizeof(double));
  double *Res = malloc(n * sizeof(double));
  if (Loc[0] == NULL || Loc[1] == NULL || Size[0] == NULL || Size[1] == NULL ||
      Cap[0] == NULL || Cap[1] == NULL || Split == NULL || NbRealloc == NULL ||
      Pivot == NULL || Init == NULL || Ref == NULL || Res == NULL) {
    fprintf(stderr, "Error: memory allocation failed\n");
    return EXIT_FAILURE;
  }

  // Sequential generation with a fixed seed (same values as hyperquicksort.c)
  srand(seed);
  for (int i = 0; i < n; i++)
    Init[i] = rand() / (double)RAND_MAX;

  // Sequential reference: qsort of the C library on the whole list
  memcpy(Ref, Init, n * sizeof(double));
  double t0 = omp_get_wtime();
  qsort(Ref, n, sizeof(double), CompareDoubles);
  double tQsort = omp_get_wtime() - t0;

  printf("Hyper-quicksort (local lists): %d threads, %d values, pivot %d, seed %u\n",
         NbTh, n, PivotMode, seed);
  printf("qsort (sequential): %f s\n", tQsort);

  double best = -1.0;
  int allOk = 1;
  for (int run = 1; run <= nbRuns; run++) {
    #pragma omp parallel num_threads(NbTh)
    HyperQuicksortNuma();

    if (!ThreadsOk) {
      fprintf(stderr, "Error: could not create %d threads\n", NbTh);
      return EXIT_FAILURE;
    }

    // Results: lists of parity Dim % 2, to concatenate in the order of threads
    int sf = Dim % 2;
    if (verbose && run == 1) PrintLists("Final lists:", sf);
    long total = 0;
    int maxSize = 0, nbRealloc = 0;
    for (int th = 0; th < NbTh; th++) {
      if (total + Size[sf][th] <= n)
        memcpy(&Res[total], Loc[sf][th], Size[sf][th] * sizeof(double));
      total += Size[sf][th];
      if (Size[sf][th] > maxSize) maxSize = Size[sf][th];
      nbRealloc += NbRealloc[th];
    }
    int nbErrors = 0;
    if (total == n)
      for (int i = 0; i < n; i++)
        if (Res[i] != Ref[i]) nbErrors++;
    int ok = (total == n && nbErrors == 0);
    allOk = allOk && ok;

    double tHqs   = TimeEnd - TimeStart;
    double tLocal = TimeLocal - TimeStart;
    double imbal  = maxSize / ((double) n / NbTh);
    if (best < 0.0 || tHqs < best) best = tHqs;

    if (run == 1) {
      printf("Final sizes:");
      for (int th = 0; th < NbTh; th++) printf(" %d", Size[sf][th]);
      printf("  (total %ld)\n", total);
    }
    printf("Run %d: hyper-quicksort %f s (initial local sorts %f s), "
           "imbalance %.3f, %d reallocations, verification %s\n",
           run, tHqs, tLocal, imbal, nbRealloc, ok ? "OK" : "ERROR");
    printf("CSV;numa;%d;%d;%d;%d;%.6e;%.6e;%.6e;%.4f;%d;%d\n",
           PivotMode, n, NbTh, run, tQsort, tLocal, tHqs, imbal, ok, nbRealloc);

    for (int s = 0; s < 2; s++)
      for (int th = 0; th < NbTh; th++) {
        free(Loc[s][th]);
        Loc[s][th] = NULL;
      }
  }

  double speedup = tQsort / best;
  printf("Best time: %f s, speedup vs qsort: %.2f, efficiency: %.1f %%\n",
         best, speedup, 100.0 * speedup / NbTh);
  printf("Verification: %s\n", allOk ? "OK (identical to qsort)" : "ERROR");

  for (int s = 0; s < 2; s++) { free(Loc[s]); free(Size[s]); free(Cap[s]); }
  free(Split); free(NbRealloc); free(Pivot); free(Init); free(Ref); free(Res);
  return allOk ? EXIT_SUCCESS : EXIT_FAILURE;
}

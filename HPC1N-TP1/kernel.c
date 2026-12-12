/*********************************************************************************/
/* Optimized and multithreaded matrix product                                    */
/* S. Vialle - December 2023                                                     */
/*********************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include <cblas.h>

#include "kernel.h"
#include "main.h"


/*-------------------------------------------------------------------------------*/
/* Global variable definitions.                                                  */
/*-------------------------------------------------------------------------------*/

/* Matrixes: C = A.B                                                             */
/* We use the Transposed B matrix, in place of B, to improve cache memory usage. */
double A[SIZE][SIZE];                            /* A Matrix.                    */
double B[SIZE][SIZE];                            /* B Matrix.                    */
double TB[SIZE][SIZE];                           /* Transposed B Matrix.         */
double C[SIZE][SIZE];                            /* C matrix (result matrix).    */

/* Global variables to control computations.                                     */
int NbThreads;
int KernelId;
char ParLoopId;


/*-------------------------------------------------------------------------------*/
/* Kernel 5: tasks creation.                                                     */
/* Section s (among NB_SECTIONS) is in charge of SIZE/NB_SECTIONS lines of C.    */
/* It creates 1 task per pack of linesPerTask lines (the last can be smaller).   */
/*-------------------------------------------------------------------------------*/
#define NB_SECTIONS            4
#define DEFAULT_LINES_PER_TASK 8

static void CreateTasks(int s, int linesPerTask)
{
  int first = (SIZE * s) / NB_SECTIONS;          // First line of the section
  int last  = (SIZE * (s + 1)) / NB_SECTIONS;    // Last line (excluded)

  for (int l = first; l < last; l += linesPerTask) {
    int end = (l + linesPerTask < last) ? l + linesPerTask : last;
    // Each task owns its lines of C: no race condition, no reduction needed
    #pragma omp task firstprivate(l, end)
    for (int i = l; i < end; i++) {
      for (int k = 0; k < SIZE; k++) {
        for (int j = 0; j < SIZE; j++) {
          C[i][j] += A[i][k] * B[k][j];
        }
      }
    }
  }
}


/*-------------------------------------------------------------------------------*/
/* Matrix products (different kernels)                                           */
/*-------------------------------------------------------------------------------*/
void LocalMatrixProduct()
{
  // Set the number of OpenMP threads in the parallel regions
  omp_set_num_threads(NbThreads);

  switch (KernelId) {

  // Kernel 0: Naive code ----------------------------------------------------
  case 0 :
    for (int i = 0; i < SIZE; i++) {
      for (int j = 0; j < SIZE; j++) {
        for (int k = 0; k < SIZE; k++) {
           C[i][j] += A[i][k] * B[k][j];
        }
      }
    }
    break;
    
  // Kernel 1: kernel based on A, C, and B transposed matrixes ---------------
  case 1:
    for (int i = 0; i < SIZE; i++) {
      for (int j = 0; j < SIZE; j++) {
        for (int k = 0; k < SIZE; k++) {
           C[i][j] += A[i][k] * TB[j][k];
        }
      }
    }
    break;

  // Kernel 2: kernel based on A, C, TB and on an accumulator array ----------
  case 2:
    for (int i = 0; i < SIZE; i++) {
      for (int j = 0; j < SIZE; j++) {
        double accu[8] = {0.0};
        for (int k = 0; k < (SIZE/8)*8; k += 8) {
           accu[0] += A[i][k+0] * TB[j][k+0];
           accu[1] += A[i][k+1] * TB[j][k+1];
           accu[2] += A[i][k+2] * TB[j][k+2];
           accu[3] += A[i][k+3] * TB[j][k+3];
           accu[4] += A[i][k+4] * TB[j][k+4];
           accu[5] += A[i][k+5] * TB[j][k+5];
           accu[6] += A[i][k+6] * TB[j][k+6];
           accu[7] += A[i][k+7] * TB[j][k+7];
        }
        for (int k = (SIZE/8)*8; k < SIZE; k++) {
           accu[0] += A[i][k] * TB[j][k];
        } 
        C[i][j] = accu[0] + accu[1] + accu[2] + accu[3] + 
                  accu[4] + accu[5] + accu[6] + accu[7];
      }
    }
    break;
 
  // Kernel 3: kernel based on ikj nested loops ------------------------------
  case 3:
    switch (ParLoopId) {
    case 'i':
      // Parallelization of the i loop: each thread computes whole lines of C.
      // Lines of C are independent: no race condition, no reduction needed.
      #pragma omp parallel for schedule(static)
      for (int i = 0; i < SIZE; i++) {
        for (int k = 0; k < SIZE; k++) {
          for (int j = 0; j < SIZE; j++) {
             C[i][j] += A[i][k] * B[k][j];
          }
        }
      }
      break;

    case 'k':
      // Parallelization of the k loop: threads are created only ONCE (outside
      // the i loop). For each line i, the k iterations are shared among the
      // threads, and they all update the same line C[i][*]: a reduction on
      // this 1D array (line i of C) is required.
      #pragma omp parallel
      {
        for (int i = 0; i < SIZE; i++) {
#ifdef NOWAIT
          // nowait: line i+1 is a different array than line i, so a thread
          // can start line i+1 without waiting for the others. The partial
          // sums of line i are combined before the final barrier of the region.
          #pragma omp for schedule(static) reduction(+:C[i][0:SIZE]) nowait
#else
          #pragma omp for schedule(static) reduction(+:C[i][0:SIZE])
#endif
          for (int k = 0; k < SIZE; k++) {
            for (int j = 0; j < SIZE; j++) {
              C[i][j] += A[i][k] * B[k][j];
            }
          }
        }
      }
      break;

    case 'j':
      // Parallelization of the j loop: threads are created only ONCE (outside
      // the i and k loops). All threads run the i and k loops, and the j
      // iterations of each (i,k) are shared among them.
      #pragma omp parallel
      {
        for (int i = 0; i < SIZE; i++) {
          for (int k = 0; k < SIZE; k++) {
#ifdef NOWAIT
            // nowait: with schedule(static) and the same number of iterations,
            // each thread always gets the SAME j columns. A thread only reads
            // and writes its own columns C[i][j], so it does not need to wait
            // for the others between two k (or i) iterations.
            #pragma omp for schedule(static) nowait
#else
            #pragma omp for schedule(static)
#endif
            for (int j = 0; j < SIZE; j++) {
              C[i][j] += A[i][k] * B[k][j];
            }
          }
        }
      }
      break;
      
    } // end of switch on loop index in kernel 3
    
    break;

  // Kernel 4: BLAS dgemm routine --------------------------------------------
  case 4:
    // Parallelization using OpenMP: each thread computes a slice of lines of C
    // (C[FirstLine..FirstLine+NbLines-1][*] = A[FirstLine..][*] x B) with one
    // sequential dgemm call. Lines are spread so that two threads differ by at
    // most 1 line, for any SIZE and any number of threads.
    #pragma omp parallel
    {
     int nt = omp_get_num_threads();      // Nb of threads of the region
     int t  = omp_get_thread_num();       // Thread index (0 .. nt-1)
     int q  = SIZE / nt;                  // Base nb of lines per thread
     int r  = SIZE % nt;                  // The r first threads get 1 more line

     int NbLines   = q + (t < r ? 1 : 0); // Nb of lines of C to compute
     int FirstLine = t*q + (t < r ? t : r); // First line of A to read, and first line of C to write

     if (NbLines > 0)
       cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                   NbLines, SIZE, SIZE,
                   1.0, &A[FirstLine][0], SIZE,
                   &B[0][0], SIZE,
                   0.0, &C[FirstLine][0], SIZE);
    }
    break;

  // Kernel 5: ikj kernel, sections + tasks ----------------------------------
  case 5:
    {
      // Nb of lines of C per task: LPT environment variable
      int linesPerTask = DEFAULT_LINES_PER_TASK;
      char *env = getenv("LPT");
      if (env != NULL) linesPerTask = atoi(env);
      if (linesPerTask <= 0 || linesPerTask > SIZE) {
        fprintf(stderr,"Error: LPT has to be an integer in [1;%d]\n",SIZE);
        exit(EXIT_FAILURE);
      }

      #pragma omp parallel
      {
        // Some threads create the tasks (1 thread per section), the others go
        // to the barrier at the end of the sections, and execute the tasks.
        #pragma omp sections
        {
          #pragma omp section
          CreateTasks(0, linesPerTask);
          #pragma omp section
          CreateTasks(1, linesPerTask);
          #pragma omp section
          CreateTasks(2, linesPerTask);
          #pragma omp section
          CreateTasks(3, linesPerTask);
        } // Implicit barrier: all the tasks are achieved
      }
    }
    break;

  //--------------------------------------------------------------------------
  default : 
    fprintf(stderr,"Error: kernel %d not implemented!\n",KernelId);
    exit(EXIT_FAILURE);
    break;
  }
}

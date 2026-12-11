/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, k, ii, jj;
    int t0, t1, t2, t3, t4, t5, t6, t7;

    if (M == 32 && N == 32) {
        /* 8x8 blocking; buffer a whole row of A so the diagonal tile
           writes B only after the shared A line has been consumed. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (ii = i; ii < i + 8; ii++) {
                    t0 = A[ii][j + 0];
                    t1 = A[ii][j + 1];
                    t2 = A[ii][j + 2];
                    t3 = A[ii][j + 3];
                    t4 = A[ii][j + 4];
                    t5 = A[ii][j + 5];
                    t6 = A[ii][j + 6];
                    t7 = A[ii][j + 7];
                    B[j + 0][ii] = t0;
                    B[j + 1][ii] = t1;
                    B[j + 2][ii] = t2;
                    B[j + 3][ii] = t3;
                    B[j + 4][ii] = t4;
                    B[j + 5][ii] = t5;
                    B[j + 6][ii] = t6;
                    B[j + 7][ii] = t7;
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /* Split an 8x8 tile into four 4x4 quadrants. The top-right
           quadrant acts as a staging buffer for the bottom-left one. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 4; k++) {
                    t0 = A[i + k][j + 0];
                    t1 = A[i + k][j + 1];
                    t2 = A[i + k][j + 2];
                    t3 = A[i + k][j + 3];
                    t4 = A[i + k][j + 4];
                    t5 = A[i + k][j + 5];
                    t6 = A[i + k][j + 6];
                    t7 = A[i + k][j + 7];
                    B[j + 0][i + k] = t0;
                    B[j + 1][i + k] = t1;
                    B[j + 2][i + k] = t2;
                    B[j + 3][i + k] = t3;
                    B[j + 0][i + k + 4] = t4;
                    B[j + 1][i + k + 4] = t5;
                    B[j + 2][i + k + 4] = t6;
                    B[j + 3][i + k + 4] = t7;
                }
                for (k = j; k < j + 4; k++) {
                    t4 = B[k][i + 4];
                    t5 = B[k][i + 5];
                    t6 = B[k][i + 6];
                    t7 = B[k][i + 7];
                    t0 = A[i + 4][k];
                    t1 = A[i + 5][k];
                    t2 = A[i + 6][k];
                    t3 = A[i + 7][k];
                    B[k][i + 4] = t0;
                    B[k][i + 5] = t1;
                    B[k][i + 6] = t2;
                    B[k][i + 7] = t3;
                    B[k + 4][i + 0] = t4;
                    B[k + 4][i + 1] = t5;
                    B[k + 4][i + 2] = t6;
                    B[k + 4][i + 3] = t7;
                }
                for (k = 0; k < 4; k++) {
                    t0 = A[i + 4][j + 4 + k];
                    t1 = A[i + 5][j + 4 + k];
                    t2 = A[i + 6][j + 4 + k];
                    t3 = A[i + 7][j + 4 + k];
                    B[j + 4 + k][i + 4] = t0;
                    B[j + 4 + k][i + 5] = t1;
                    B[j + 4 + k][i + 6] = t2;
                    B[j + 4 + k][i + 7] = t3;
                }
            }
        }
    } else {
        /* Generic 16x16 blocking, row chunks of 8 with boundary checks. */
        for (i = 0; i < N; i += 16) {
            for (j = 0; j < M; j += 16) {
                for (ii = i; ii < i + 16 && ii < N; ii++) {
                    for (k = j; k < j + 16; k += 8) {
                        if (k + 7 < M) {
                            t0 = A[ii][k + 0];
                            t1 = A[ii][k + 1];
                            t2 = A[ii][k + 2];
                            t3 = A[ii][k + 3];
                            t4 = A[ii][k + 4];
                            t5 = A[ii][k + 5];
                            t6 = A[ii][k + 6];
                            t7 = A[ii][k + 7];
                            B[k + 0][ii] = t0;
                            B[k + 1][ii] = t1;
                            B[k + 2][ii] = t2;
                            B[k + 3][ii] = t3;
                            B[k + 4][ii] = t4;
                            B[k + 5][ii] = t5;
                            B[k + 6][ii] = t6;
                            B[k + 7][ii] = t7;
                        } else {
                            for (jj = k; jj < k + 8 && jj < M; jj++)
                                B[jj][ii] = A[ii][jj];
                        }
                    }
                }
            }
        }
    }
}

/*
 * You can define additional transpose functions below. We've defined
 * a simple one below to help you get started.
 */

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);

    /* Register any additional transpose functions */
    registerTransFunction(trans, trans_desc);

}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}


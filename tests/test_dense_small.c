/* test_dense_small.c -- literal matrix math, independent of the rest of this library.
 *
 * ns3d_poisson.c solves the pressure equation matrix-free (Conjugate Gradient against a
 * stencil operator) because assembling A densely is infeasible at any real grid size
 * (see ns3d_laplacian.c's comment). But at the tiny scale where a dense matrix *is* cheap --
 * a 2x2x2 grid, 8 unknowns -- this file assembles the same discrete Neumann-Laplacian A
 * explicitly as an 8x8 array, by hand, independently of src/ns3d_laplacian.c (different
 * code, same mathematical stencil: a 7-point central difference with the missing/solid
 * neighbor mirrored at the all-Neumann boundary of a closed box), and solves A p = c for a
 * manufactured, compatible (zero-sum) c using Gauss-Jordan elimination with one pinned
 * degree of freedom (the usual gauge fix for a singular all-Neumann system).
 *
 * This file does not include ns3d.h or link against libns3d -- it is a self-contained
 * demonstration that the linear system the library's CG solver targets is solvable by
 * direct matrix methods too, and a sanity check on A's expected properties (symmetric,
 * negative-semidefinite / each row sums to <= 0 with equality only for the all-Neumann rows).
 */
#include <math.h>
#include <stdio.h>
#include <string.h>

#define N 8   /* 2x2x2 grid, cell index = 4*k + 2*j + i, i,j,k in {0,1} */

static int idx3(int i, int j, int k) { return 4 * k + 2 * j + i; }

/* Build A = -lap (so A is positive semi-definite), unit cell spacing, 2x2x2 interior with an
 * all-Neumann (closed box) boundary: a missing neighbor (outside {0,1}) mirrors the center,
 * i.e. contributes 0 to that neighbor's term -- equivalently, each axis contributes -2 to the
 * diagonal only when *both* neighbors exist; with a 2-wide axis, exactly one neighbor always
 * exists and one is always missing, so each axis contributes (neighbor - center) once, and
 * -1 to the diagonal, per axis -- giving diagonal -3 (three axes) and the three off-diagonal
 * +1 entries to the one present neighbor along each axis.
 */
static void build_A(double A[N][N]) {
    memset(A, 0, sizeof(double) * N * N);
    for (int k = 0; k < 2; k++)
        for (int j = 0; j < 2; j++)
            for (int i = 0; i < 2; i++) {
                int c = idx3(i, j, k);
                double diag = 0.0;
                int in = 1 - i, jn = 1 - j, kn = 1 - k;   /* the one in-range neighbor per axis */
                A[c][idx3(in, j, k)] += 1.0; diag -= 1.0;
                A[c][idx3(i, jn, k)] += 1.0; diag -= 1.0;
                A[c][idx3(i, j, kn)] += 1.0; diag -= 1.0;
                A[c][c] += diag;
            }
    /* A so far is lap (<=0 on the diagonal contributions); negate for A := -lap (SPD mod
     * the constant null space). */
    for (int r = 0; r < N; r++)
        for (int cc = 0; cc < N; cc++)
            A[r][cc] = -A[r][cc];
}

static int is_symmetric(double A[N][N], double tol) {
    for (int r = 0; r < N; r++)
        for (int cc = r + 1; cc < N; cc++)
            if (fabs(A[r][cc] - A[cc][r]) > tol) return 0;
    return 1;
}

/* Gauss-Jordan elimination on an augmented [A|c] matrix, with row/col `pin` and its RHS
 * forced to pin the gauge (A alone is singular: constant vectors are in its null space). */
static int solve_pinned(double A[N][N], double c[N], double x[N], int pin) {
    double M[N][N + 1];
    for (int r = 0; r < N; r++) {
        for (int cc = 0; cc < N; cc++) M[r][cc] = A[r][cc];
        M[r][N] = c[r];
    }
    for (int cc = 0; cc < N; cc++) M[pin][cc] = (cc == pin) ? 1.0 : 0.0;
    M[pin][N] = 0.0;                      /* pin p[pin] = 0 */

    for (int col = 0; col < N; col++) {
        int piv = -1; double best = 1e-12;
        for (int r = col; r < N; r++) if (fabs(M[r][col]) > best) { best = fabs(M[r][col]); piv = r; }
        if (piv < 0) return -1;           /* singular even after pinning: shouldn't happen */
        if (piv != col) for (int cc = 0; cc <= N; cc++) { double t = M[col][cc]; M[col][cc] = M[piv][cc]; M[piv][cc] = t; }
        double d = M[col][col];
        for (int cc = 0; cc <= N; cc++) M[col][cc] /= d;
        for (int r = 0; r < N; r++) {
            if (r == col) continue;
            double f = M[r][col];
            if (f == 0.0) continue;
            for (int cc = 0; cc <= N; cc++) M[r][cc] -= f * M[col][cc];
        }
    }
    for (int r = 0; r < N; r++) x[r] = M[r][N];
    return 0;
}

int main(void) {
    double A[N][N];
    build_A(A);

    if (!is_symmetric(A, 1e-12)) { fprintf(stderr, "FAIL: A is not symmetric\n"); return 1; }
    for (int r = 0; r < N; r++) {
        double rowsum = 0.0;
        for (int cc = 0; cc < N; cc++) rowsum += A[r][cc];
        if (fabs(rowsum) > 1e-12) {
            fprintf(stderr, "FAIL: row %d of A sums to %.3g, expected 0 (A*ones == 0)\n", r, rowsum);
            return 1;
        }
    }

    /* manufactured, compatible RHS (zero mean, as the all-Neumann problem requires) */
    double c_raw[N] = {1.0, -2.0, 0.5, 1.5, -1.0, 0.5, -0.5, 0.0};
    double mean = 0.0;
    for (int r = 0; r < N; r++) mean += c_raw[r];
    mean /= N;
    double c[N];
    for (int r = 0; r < N; r++) c[r] = c_raw[r] - mean;

    double x[N];
    if (solve_pinned(A, c, x, 0) != 0) { fprintf(stderr, "FAIL: elimination reported singular\n"); return 1; }

    /* residual check: A*x should reproduce c on every row except the pinned one (whose
     * equation was overwritten to enforce the gauge, by construction) */
    double maxres = 0.0;
    for (int r = 1; r < N; r++) {
        double Ax = 0.0;
        for (int cc = 0; cc < N; cc++) Ax += A[r][cc] * x[cc];
        double res = fabs(Ax - c[r]);
        if (res > maxres) maxres = res;
    }
    if (maxres > 1e-8) { fprintf(stderr, "FAIL: max residual %.3e too large\n", maxres); return 1; }

    printf("ok: 8x8 dense Neumann-Laplacian is symmetric, A*ones=0, Gauss-Jordan residual %.2e\n", maxres);
    return 0;
}

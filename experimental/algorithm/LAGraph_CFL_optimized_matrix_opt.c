//------------------------------------------------------------------------------
// LAGraph_CFL_optimized_matrix_opt.c: Implementation of operations for
// Optimized Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2025 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Vlasenco Daniel, Semyon Grigoriev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is an implementation of optimized matrix operations for CFL_reachability
// algorithms, described in the following paper:
// * Ilia Muravev, "Optimization of the Context-Free Language Reachability Matrix-Based Algorithm"
// and based on the python implementation from:
// https://github.com/FormalLanguageConstrainedPathQuerying/CFPQ_PyAlgo/tree/murav/optimize-matrix

#include "LG_internal.h"
#include <LAGraphX.h>

// Declarations are to be moved to LAGraphX.h

#define CFL_OPT_EMPTY 1 << 0
#define CFL_OPT_FORMAT 1 << 1

typedef struct {
    GrB_Matrix base;
} GrB_CFL_Opt_Matrix_t;

typedef GrB_CFL_Opt_Matrix_t * GrB_CFL_Opt_Matrix;

GrB_Info GrB_CFL_Opt_mxm(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
);

GrB_Info GrB_CFL_Opt_iadd(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
);

GrB_Info GrB_CFL_Opt_rsub(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
);


// Implementation

GrB_Info GrB_CFL_Opt_mxm(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {

    if (opt_mask | CFL_OPT_EMPTY) {
        return GrB_CFL_Opt_mxm_empty(C, accum, semiring, A, B)
    }

    return GrB_INVALID_VALUE;
}

static GrB_Info GrB_CFL_Opt_mxm_empty(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsA == 0 || nvalsB == 0) {
        GrB_Matrix_clear(C->base);
        return GrB_SUCCESS;
    }
    if (swap_operands) {
        return GrB_mxm(C->base, GrB_NULL, accum, semiring, B, A, GrB_NULL);
    }
    return GrB_mxm(C->base, GrB_NULL, accum, semiring, A, B, GrB_NULL);
}


GrB_Info GrB_CFL_Opt_iadd(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {
    if (opt_mask | CFL_OPT_EMPTY) {
        return GrB_CFL_Opt_iadd_empty(C, op,A, B);
    }

    return GrB_INVALID_VALUE;
}

GrB_Info GrB_CFL_Opt_iadd_empty(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsA != 0 && nvalsB != 0) {
        return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GxB_ANY_BOOL, A->base, B->base, GrB_NULL);
    }

    return GrB_SUCCESS;
}


GrB_Info GrB_CFL_Opt_rsub(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {
    if (opt_mask | CFL_OPT_EMPTY) {
        return GrB_CFL_Opt_rsub_empty(C, op,A, B);
    }

    return GrB_INVALID_VALUE;
}

GrB_Info GrB_CFL_Opt_rsub_empty(
    GrB_CFL_Opt_Matrix C,
    const GrB_BinaryOp op,
    const GrB_CFL_Opt_Matrix A,
    const GrB_CFL_Opt_Matrix B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsA == 0 || nvalsB == 0) {
        return GrB_Matrix_dup(&C->base, B->base);
    }
    return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GrB_MINUS_BOOL, A->base, B->base, GrB_NULL);
}

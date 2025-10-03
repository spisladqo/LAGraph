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

GrB_Info LAGraph_CFL_Opt_Matrix_new(
    LAGraph_CFL_Opt_Matrix *C,
    GrB_Index nrows,
    GrB_Index ncols
) {
    GrB_Matrix_new(&C->base_row, GrB_BOOL, nrows, ncols);
    C->base = C->base_row;
    C->format = CFL_FORMAT_ROW;
    C->base_col = NULL;
    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_Matrix_free(
    LAGraph_CFL_Opt_Matrix *C
) {
    if (C->format == CFL_FORMAT_ROW) {
        GrB_free(&C->base_row);
    } else if (C->format == CFL_FORMAT_COL) {
        GrB_free(&C->base_col);
    } else {
        GrB_free(&C->base_row);
        GrB_free(&C->base_col);
    }

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_Matrix_dup(
    LAGraph_CFL_Opt_Matrix *C,
    const LAGraph_CFL_Opt_Matrix *A
) {
    if (A->format == CFL_FORMAT_ROW) {
        GrB_Matrix_dup(&C->base_row, A->base_row);
        C->base = C->base_row;
    }
    if (A->format == CFL_FORMAT_COL) {
        GrB_Matrix_dup(&C->base_col, A->base_col);
        C->base = C->base_col;
    }
    if (A->format == CFL_FORMAT_BOTH_BASEISROW) {
        GrB_Matrix_dup(&C->base_row, A->base_row);
        GrB_Matrix_dup(&C->base_col, A->base_col);
        C->base = C->base_row;
    }
    if (A->format == CFL_FORMAT_BOTH_BASEISCOL) {
        GrB_Matrix_dup(&C->base_row, A->base_row);
        GrB_Matrix_dup(&C->base_col, A->base_col);
        C->base = C->base_col;
    }

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_Matrix_diag(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_Vector v,
    int64_t k
) {
    GrB_Matrix_diag(&C->base_row, v, k);
    C->base = C->base_row;
    C->format == CFL_FORMAT_ROW;
    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_mxm(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (opt_mask | CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_mxm_empty(C, accum, semiring, swap_operands, A, B);
    }

    if (swap_operands) {
        return GrB_mxm(C->base, GrB_NULL, accum, semiring, B->base, A->base, GrB_NULL);
    }

    return GrB_mxm(C->base, GrB_NULL, GrB_NULL, semiring, A->base, B->base, GrB_NULL);
}

static GrB_Info LAGraph_CFL_Opt_mxm_empty(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsA == 0 || nvalsB == 0) {
        return GrB_Matrix_clear(C->base);
    }
    if (swap_operands) {
        return GrB_mxm(C->base, GrB_NULL, accum, semiring, B->base, A->base, GrB_NULL);
    }

    return GrB_mxm(C->base, GrB_NULL, accum, semiring, A->base, B->base, GrB_NULL);
}

GrB_Info LAGraph_CFL_Opt_iadd(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (opt_mask | CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_iadd_empty(C, op, A, B);
    }

    return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, op, A->base, B->base, GrB_NULL);
}

GrB_Info LAGraph_CFL_Opt_iadd_empty(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsB != 0) {
        return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GxB_ANY_BOOL, A->base, B->base, GrB_NULL);
    }

    return GrB_Matrix_dup(&C->base, A->base);
}

GrB_Info LAGraph_CFL_Opt_rsub(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (opt_mask | CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_rsub_empty(C, op, A, B);
    }

    return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GrB_MINUS_BOOL, A->base, B->base, GrB_NULL);
}

GrB_Info LAGraph_CFL_Opt_rsub_empty(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    if (nvalsA == 0 || nvalsB == 0) {
        return GrB_Matrix_dup(&C->base, A->base);
    }

    return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GrB_MINUS_BOOL, A->base, B->base, GrB_NULL);
}

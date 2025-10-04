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

#define REF_THRESHOLD 3.0

GrB_Info LAGraph_CFL_Opt_Matrix_new(
    LAGraph_CFL_Opt_Matrix *C,
    GrB_Index nrows,
    GrB_Index ncols
) {
    GrB_Matrix_new(&C->base_row, GrB_BOOL, nrows, ncols);
    C->base = C->base_row;
    C->format = CFL_FORMAT_ROW;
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
    LAGraph_CFL_Opt_Matrix *A,
    LAGraph_CFL_Opt_Matrix *B
) {
    if (opt_mask & CFL_OPT_FORMAT) {
        return LAGraph_CFL_Opt_mxm_format(C, accum, semiring, swap_operands, opt_mask, A, B);
    }

    if (opt_mask & CFL_OPT_EMPTY) {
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

static GrB_Info force_format(
    LAGraph_CFL_Opt_Matrix *C,
    enum CFL_Matrix_format desired_format
) {
    if (C->format == desired_format) {
        return GrB_SUCCESS;
    }

    if (C->format == CFL_FORMAT_ROW) {
        C->base_col = C->base_row;
        C->base = C->base_col;
        C->format = CFL_FORMAT_COL;
        GrB_set(C->base_col, GrB_COLMAJOR, GrB_STORAGE_ORIENTATION_HINT);
    } else if (C->format == CFL_FORMAT_COL) {
        C->base_row = C->base_col;
        C->base = C->base_row;
        C->format = CFL_FORMAT_ROW;
        GrB_set(C->base, GrB_ROWMAJOR, GrB_STORAGE_ORIENTATION_HINT);
    }

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_mxm_format(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp accum,
    const GrB_Semiring semiring,
    const bool swap_operands,
    const int8_t opt_mask,
    LAGraph_CFL_Opt_Matrix *A,
    LAGraph_CFL_Opt_Matrix *B
) {
    GrB_Index nvalsA, nvalsB;
    GrB_Matrix_nvals(&nvalsA, A->base);
    GrB_Matrix_nvals(&nvalsB, B->base);

    GrB_Index left_nvals = swap_operands ? nvalsB : nvalsA;
    GrB_Index right_nvals = swap_operands ? nvalsA : nvalsB;

    enum CFL_Matrix_format desired_format = CFL_FORMAT_COL;
    if (left_nvals < right_nvals) {
        desired_format = CFL_FORMAT_ROW;
    }

    if (A->format == desired_format || A->format == CFL_FORMAT_BOTH_BASEISROW
        || A->format == CFL_FORMAT_BOTH_BASEISCOL || nvalsB < nvalsA / REF_THRESHOLD) {

        force_format(A, desired_format); //
    }
    force_format(B, desired_format); //

    if (opt_mask & CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_mxm_empty(C, accum, semiring, swap_operands, A, B);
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
    if (opt_mask & CFL_OPT_FORMAT) {
        return LAGraph_CFL_Opt_iadd_format(C, op, opt_mask, A, B);
    }
    if (opt_mask & CFL_OPT_EMPTY) {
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

GrB_Info LAGraph_CFL_Opt_iadd_format(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (A->format == CFL_FORMAT_ROW || A->format == CFL_FORMAT_COL) {
        return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, op, A->base, B->base, GrB_NULL);
    }

    if (opt_mask & CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_iadd_empty(C, op, A, B);
    }

    GrB_eWiseAdd(C->base_row, GrB_NULL, GrB_NULL, op, A->base_row, B->base, GrB_NULL);
    GrB_eWiseAdd(C->base_col, GrB_NULL, GrB_NULL, op, A->base_col, B->base, GrB_NULL);

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_Opt_rsub(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (opt_mask & CFL_OPT_FORMAT) {
        return LAGraph_CFL_Opt_rsub_format(C, op, opt_mask, A, B);
    }
    if (opt_mask & CFL_OPT_EMPTY) {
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

GrB_Info LAGraph_CFL_Opt_rsub_format(
    LAGraph_CFL_Opt_Matrix *C,
    const GrB_BinaryOp op,
    const int8_t opt_mask,
    const LAGraph_CFL_Opt_Matrix *A,
    const LAGraph_CFL_Opt_Matrix *B
) {
    if (A->format == CFL_FORMAT_ROW || A->format == CFL_FORMAT_COL) {
        return GrB_eWiseAdd(C->base, GrB_NULL, GrB_NULL, GxB_ANY_BOOL, A->base, B->base, GrB_NULL);
    }

    if (opt_mask & CFL_OPT_EMPTY) {
        return LAGraph_CFL_Opt_rsub_empty(C, op, A, B);
    }

    GrB_eWiseAdd(C->base_row, GrB_NULL, GrB_NULL, GxB_ANY_BOOL, A->base_row, B->base, GrB_NULL);
    GrB_eWiseAdd(C->base_col, GrB_NULL, GrB_NULL, GxB_ANY_BOOL, A->base_col, B->base, GrB_NULL);

    return GrB_SUCCESS;
}


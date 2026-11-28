#pragma once

// Thin wrapper so loops can be annotated once and compile with or without OpenMP.
#if defined(_OPENMP)
#include <omp.h>
#define TOPOTCAD_OMP_FOR _Pragma("omp parallel for schedule(static)")
#else
#define TOPOTCAD_OMP_FOR
#endif

namespace topotcad {

/// Number of threads OpenMP would use for a parallel region (1 without OpenMP).
inline int max_threads() noexcept {
#if defined(_OPENMP)
    return omp_get_max_threads();
#else
    return 1;
#endif
}

}  // namespace topotcad

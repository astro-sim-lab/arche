// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#ifndef ARCHE_CORE_FAST_MATH_H_
#define ARCHE_CORE_FAST_MATH_H_

#if !defined(ARCHE_ALLOW_FAST_MATH) && \
    ((defined(__FAST_MATH__) && __FAST_MATH__) || \
     (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__))
#if defined(__GNUC__) || defined(__clang__)
#warning "Fast-math can change ARCHE results and is unsupported (use -fno-fast-math or -fp-model=precise with icx)."
#else
#pragma message("Fast-math can change ARCHE results and is unsupported (use -fno-fast-math or -fp-model=precise with icx).")
#endif
#endif

#endif  // ARCHE_CORE_FAST_MATH_H_

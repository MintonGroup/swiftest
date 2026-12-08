/*
 * Copyright 2026 - The Minton Group at Purdue University
 * This file is part of Swiftest.
 * Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
 * Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License along with Swiftest.
 * If not, see: https://www.gnu.org/licenses.
 *
 * Portable implementations of glibc's feenableexcept / fedisableexcept / fegetexcept for non-glibc platforms
 * (macOS and Windows), required by LLVM Flang's ieee_exceptions (ieee_get_halting_mode / ieee_set_halting_mode).
 */

#if defined(__GLIBC__)

/* glibc already provides feenableexcept, fedisableexcept, and fegetexcept in libm. */
typedef int swiftest_fenv_compat_unused_t;

#elif defined(_WIN32)

#include <fenv.h>
#include <float.h>

static int swiftest_cw_to_fe(unsigned int cw) {
    int res = 0;
#ifdef FE_INVALID
    if (!(cw & _EM_INVALID)) res |= FE_INVALID;
#endif
#ifdef FE_DIVBYZERO
    if (!(cw & _EM_ZERODIVIDE)) res |= FE_DIVBYZERO;
#endif
#ifdef FE_OVERFLOW
    if (!(cw & _EM_OVERFLOW)) res |= FE_OVERFLOW;
#endif
#ifdef FE_UNDERFLOW
    if (!(cw & _EM_UNDERFLOW)) res |= FE_UNDERFLOW;
#endif
#ifdef FE_INEXACT
    if (!(cw & _EM_INEXACT)) res |= FE_INEXACT;
#endif
    return res;
}

static unsigned int swiftest_fe_to_cw_mask(int excepts) {
    unsigned int mask = 0;
#ifdef FE_INVALID
    if (excepts & FE_INVALID) mask |= _EM_INVALID;
#endif
#ifdef FE_DIVBYZERO
    if (excepts & FE_DIVBYZERO) mask |= _EM_ZERODIVIDE;
#endif
#ifdef FE_OVERFLOW
    if (excepts & FE_OVERFLOW) mask |= _EM_OVERFLOW;
#endif
#ifdef FE_UNDERFLOW
    if (excepts & FE_UNDERFLOW) mask |= _EM_UNDERFLOW;
#endif
#ifdef FE_INEXACT
    if (excepts & FE_INEXACT) mask |= _EM_INEXACT;
#endif
    return mask;
}

int fegetexcept(void) {
    unsigned int cw = 0;
    if (_controlfp_s(&cw, 0, 0) != 0) {
        return -1;
    }
    return swiftest_cw_to_fe(cw);
}

int feenableexcept(int excepts) {
    unsigned int cw = 0;
    if (_controlfp_s(&cw, 0, 0) != 0) {
        return -1;
    }
    int prev = swiftest_cw_to_fe(cw);
    unsigned int mask = swiftest_fe_to_cw_mask(excepts);
    if (mask != 0 && _controlfp_s(&cw, 0, mask) != 0) {
        return -1;
    }
    return prev;
}

int fedisableexcept(int excepts) {
    unsigned int cw = 0;
    if (_controlfp_s(&cw, 0, 0) != 0) {
        return -1;
    }
    int prev = swiftest_cw_to_fe(cw);
    unsigned int mask = swiftest_fe_to_cw_mask(excepts);
    if (mask != 0 && _controlfp_s(&cw, mask, mask) != 0) {
        return -1;
    }
    return prev;
}

#elif defined(__APPLE__) && (defined(__aarch64__) || defined(__arm64__))

#include <fenv.h>
#include <stdint.h>

/* AArch64 FPCR bits 8..12 (IOE, DZE, OFE, UFE, IXE) match FE_INVALID..FE_INEXACT (0x01..0x10) shifted by 8. */
#define SWIFTEST_AARCH64_FE_TRAP_MASK 0x1f

__attribute__((visibility("default"))) int fegetexcept(void) {
    uint64_t fpcr = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
    return (int)((fpcr >> 8) & SWIFTEST_AARCH64_FE_TRAP_MASK);
}

__attribute__((visibility("default"))) int feenableexcept(int excepts) {
    uint64_t fpcr = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
    int prev = (int)((fpcr >> 8) & SWIFTEST_AARCH64_FE_TRAP_MASK);
    fpcr |= ((uint64_t)(excepts & SWIFTEST_AARCH64_FE_TRAP_MASK) << 8);
    __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr));
    return prev;
}

__attribute__((visibility("default"))) int fedisableexcept(int excepts) {
    uint64_t fpcr = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
    int prev = (int)((fpcr >> 8) & SWIFTEST_AARCH64_FE_TRAP_MASK);
    fpcr &= ~((uint64_t)(excepts & SWIFTEST_AARCH64_FE_TRAP_MASK) << 8);
    __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr));
    return prev;
}

#elif defined(__APPLE__) && defined(__x86_64__)

#include <fenv.h>
#include <stdint.h>

__attribute__((visibility("default"))) int fegetexcept(void) {
    uint32_t mxcsr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr));
    return (int)((~(mxcsr >> 7)) & FE_ALL_EXCEPT);
}

__attribute__((visibility("default"))) int feenableexcept(int excepts) {
    uint32_t mxcsr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr));
    int prev = (int)((~(mxcsr >> 7)) & FE_ALL_EXCEPT);
    mxcsr &= ~((uint32_t)(excepts & FE_ALL_EXCEPT) << 7);
    __asm__ __volatile__("ldmxcsr %0" : : "m"(mxcsr));
    return prev;
}

__attribute__((visibility("default"))) int fedisableexcept(int excepts) {
    uint32_t mxcsr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr));
    int prev = (int)((~(mxcsr >> 7)) & FE_ALL_EXCEPT);
    mxcsr |= ((uint32_t)(excepts & FE_ALL_EXCEPT) << 7);
    __asm__ __volatile__("ldmxcsr %0" : : "m"(mxcsr));
    return prev;
}

#else

int fegetexcept(void) { return 0; }
int feenableexcept(int excepts) {
    (void)excepts;
    return 0;
}
int fedisableexcept(int excepts) {
    (void)excepts;
    return 0;
}

#endif

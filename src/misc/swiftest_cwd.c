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
 * Get and change the working directory of the process. A run with external perturbers reads, writes and logs the
 * perturber (child) simulation from inside its own directory, so that every relative path in the child's parameters
 * (initial conditions, output, restart files, logs) resolves there, exactly as when the child runs on its own.
 */

#include <string.h>

#if defined(_WIN32)
#include <direct.h>
#define swiftest_getcwd_impl _getcwd
#define swiftest_chdir_impl _chdir
#else
#include <unistd.h>
#define swiftest_getcwd_impl getcwd
#define swiftest_chdir_impl chdir
#endif

/* Copies the working directory, NUL-terminated, into buf (of length buflen). Returns 0 on success, -1 on failure. */
int swiftest_c_getcwd(char *buf, int buflen) {
    if (buf == NULL || buflen <= 0) return -1;
    if (swiftest_getcwd_impl(buf, (size_t)buflen) == NULL) {
        buf[0] = '\0';
        return -1;
    }
    return 0;
}

/* Changes the working directory to the NUL-terminated path. Returns 0 on success, -1 on failure. */
int swiftest_c_chdir(const char *path) {
    if (path == NULL) return -1;
    return swiftest_chdir_impl(path) == 0 ? 0 : -1;
}

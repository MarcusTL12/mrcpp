/*
 * MRCPP, a numerical library based on multiresolution analysis and
 * the multiwavelet basis which provide low-scaling algorithms as well as
 * rigorous error control in numerical computations.
 * Copyright (C) 2021 Stig Rune Jensen, Jonas Juselius, Luca Frediani and contributors.
 *
 * This file is part of MRCPP.
 *
 * MRCPP is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * MRCPP is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with MRCPP.  If not, see <https://www.gnu.org/licenses/>.
 *
 * For information on the complete list of contributors to MRCPP, see:
 * <https://mrcpp.readthedocs.io/>
 */

#pragma once

#include <string>

#include "MRCPP/mrcpp_declarations.h"

namespace mrcpp {

/** @brief Scratch files: data that is not in use is kept on disk
 *
 *  @details Every process writes into its own per-run directory
 *  `<path>/mrcpp_<host>_<pid>_r<world rank>/`, created on first use below the shared or the local
 *  path given to set_paths(). The directory is removed by finalize() and at a normal exit of
 *  the program. After MSG_ABORT or abort() it stays behind.
 *
 *  Everything is owner-local: no MPI calls, a file is written and read by the process that made it.
 *  new_file(), store_tree(), load_tree() and remove_file() may be called from several threads for
 *  different trees; set_paths(), finalize() and counters() only outside parallel regions. A file
 *  counts as live from new_file() until remove_file(). The counters are per process (a reduction
 *  over ranks is up to the caller).
 */
namespace scratch {

/** @brief Statistics of the scratch I/O of this process; they only accumulate */
struct Counters {
    long stores{0};       ///< trees written
    long loads{0};        ///< trees read
    long liveFiles{0};    ///< files written and not yet removed
    long maxLiveFiles{0}; ///< maximum of liveFiles
    long bytesWritten{0}; ///< bytes written by store_tree
    long bytesRead{0};    ///< bytes read by load_tree
    double ioTime{0.0};   ///< seconds spent in store_tree and load_tree
};

void set_paths(const std::string &shared, const std::string &local = "");
std::string new_file(bool local = true);
void remove_file(const std::string &file);
const Counters &counters();
void finalize();

template <int D, typename T> std::string store_tree(const FunctionTree<D, T> &tree, bool local = true);
template <int D, typename T> void load_tree(FunctionTree<D, T> &tree, const std::string &file);

} // namespace scratch
} // namespace mrcpp

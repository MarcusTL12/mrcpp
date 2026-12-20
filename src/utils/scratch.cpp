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

#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unistd.h>

#include "scratch.h"

#include "trees/FunctionTree.h"

#include "Printer.h"
#include "Timer.h"
#include "mpi_utils.h"

namespace fs = std::filesystem;

namespace mrcpp {
namespace scratch {
namespace {

/** @brief The state of the scratch context of this process (file-static, one instance) */
struct State {
    bool pathsSet{false};
    fs::path sharedPath;
    fs::path localPath;
    fs::path sharedDir; ///< per-run directory below sharedPath, empty until created
    fs::path localDir;  ///< per-run directory below localPath, empty until created
    Counters counters;
    long nFiles{0};

    ~State() { this->removeDirs(); }

    /* Removes the created per-run directories. Never throws, never uses the Printer. */
    void removeDirs() noexcept {
        std::error_code ec;
        if (not this->sharedDir.empty()) fs::remove_all(this->sharedDir, ec);
        if (not this->localDir.empty()) fs::remove_all(this->localDir, ec);
        this->sharedDir.clear();
        this->localDir.clear();
        this->counters.liveFiles = 0;
    }
};

State state;

std::string runDirName() {
    char host[256];
    if (gethostname(host, sizeof(host)) != 0) host[0] = '\0';
    host[sizeof(host) - 1] = '\0';
    return "mrcpp_" + std::string(host) + "_" + std::to_string(getpid()) + "_r" + std::to_string(mpi::world_rank);
}

/* Absolute path with symlinks resolved and no trailing separator, so one directory has one spelling */
fs::path normalPath(const std::string &path) {
    std::error_code ec;
    fs::path p = fs::weakly_canonical(fs::absolute(path), ec);
    if (ec) MSG_ABORT("Invalid scratch path " << path << ": " << ec.message());
    if (not p.has_filename()) p = p.parent_path();
    return p;
}

/* Called inside critical(scratch) only */
fs::path &runDir(bool local) {
    if (not state.pathsSet) MSG_ABORT("Scratch paths are not set, call scratch::set_paths first");
    const bool useLocal = local and state.localPath != state.sharedPath;
    fs::path &dir = useLocal ? state.localDir : state.sharedDir;
    if (dir.empty()) {
        fs::path made = (useLocal ? state.localPath : state.sharedPath) / runDirName();
        std::error_code ec;
        if (fs::exists(made, ec)) {
            MSG_WARN("Removing leftover scratch directory " << made);
            fs::remove_all(made, ec);
        }
        fs::create_directories(made, ec);
        if (ec) MSG_ABORT("Cannot create scratch directory " << made << ": " << ec.message());
        dir = made;
    }
    return dir;
}

long fileBytes(const std::string &file) {
    std::error_code ec;
    const auto bytes = fs::file_size(file, ec);
    if (ec) MSG_ABORT("Cannot read the size of scratch file " << file << ": " << ec.message());
    return static_cast<long>(bytes);
}

} // namespace

/** @brief Set the scratch directories of this process
 *
 *  @param[in] shared: parent directory seen by all processes (e.g. on a shared file system)
 *  @param[in] local: parent directory on node-local disk, empty means the same as shared
 *
 *  @details Aborts if scratch files are live. Per-run directories of an earlier setting are removed.
 */
void set_paths(const std::string &shared, const std::string &local) {
    if (state.counters.liveFiles > 0) MSG_ABORT("Cannot change scratch paths while " << state.counters.liveFiles << " scratch files are live");
    state.removeDirs();
    state.sharedPath = normalPath(shared);
    state.localPath = local.empty() ? state.sharedPath : normalPath(local);
    state.pathsSet = true;
}

/** @brief Unique file name in the per-run directory, which is created on first use
 *
 *  @param[in] local: use the local path (true) or the shared path (false)
 */
std::string new_file(bool local) {
    std::string file;
#pragma omp critical(scratch)
    {
        file = (runDir(local) / ("f" + std::to_string(state.nFiles++) + ".cmp")).string();
        Counters &c = state.counters;
        c.liveFiles++;
        if (c.liveFiles > c.maxLiveFiles) c.maxLiveFiles = c.liveFiles;
    }
    return file;
}

/** @brief Write a tree to a new scratch file (compact format), timed and counted
 *
 *  @returns the file name
 */
template <int D, typename T> std::string store_tree(const FunctionTree<D, T> &tree, bool local) {
    Timer timer;
    const std::string file = new_file(local);
    tree.saveCompact(file);
    const long bytes = fileBytes(file);
    timer.stop();
#pragma omp critical(scratch)
    {
        Counters &c = state.counters;
        c.stores++;
        c.bytesWritten += bytes;
        c.ioTime += timer.elapsed();
    }
    return file;
}

/** @brief Read a tree from a scratch file, timed and counted. The file is kept. */
template <int D, typename T> void load_tree(FunctionTree<D, T> &tree, const std::string &file) {
    Timer timer;
    tree.loadCompact(file);
    const long bytes = fileBytes(file);
    timer.stop();
#pragma omp critical(scratch)
    {
        Counters &c = state.counters;
        c.loads++;
        c.bytesRead += bytes;
        c.ioTime += timer.elapsed();
    }
}

/** @brief Remove a scratch file. A missing file is not an error; never prints or aborts. */
void remove_file(const std::string &file) {
    std::error_code ec;
    const bool removed = fs::remove(file, ec);
#pragma omp critical(scratch)
    {
        if (removed) state.counters.liveFiles--;
    }
}

/** @brief Counters of this process */
const Counters &counters() {
    return state.counters;
}

/** @brief Remove the per-run directories now (idempotent); later use recreates them */
void finalize() {
    state.removeDirs();
}

template std::string store_tree<1, double>(const FunctionTree<1, double> &, bool);
template std::string store_tree<2, double>(const FunctionTree<2, double> &, bool);
template std::string store_tree<3, double>(const FunctionTree<3, double> &, bool);
template std::string store_tree<1, ComplexDouble>(const FunctionTree<1, ComplexDouble> &, bool);
template std::string store_tree<2, ComplexDouble>(const FunctionTree<2, ComplexDouble> &, bool);
template std::string store_tree<3, ComplexDouble>(const FunctionTree<3, ComplexDouble> &, bool);
template void load_tree<1, double>(FunctionTree<1, double> &, const std::string &);
template void load_tree<2, double>(FunctionTree<2, double> &, const std::string &);
template void load_tree<3, double>(FunctionTree<3, double> &, const std::string &);
template void load_tree<1, ComplexDouble>(FunctionTree<1, ComplexDouble> &, const std::string &);
template void load_tree<2, ComplexDouble>(FunctionTree<2, ComplexDouble> &, const std::string &);
template void load_tree<3, ComplexDouble>(FunctionTree<3, ComplexDouble> &, const std::string &);

} // namespace scratch
} // namespace mrcpp

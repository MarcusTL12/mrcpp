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
#include <string>
#include <unistd.h>
#include <vector>

#include "catch2/catch_all.hpp"

#include "treebuilders/project.h"
#include "trees/FunctionTree.h"
#include "utils/CompFunction.h"
#include "utils/scratch.h"

#include "core/InterpolatingBasis.h"
#include "functions/GaussFunc.h"
#include "trees/BoundingBox.h"
#include "trees/MultiResolutionAnalysis.h"

using namespace mrcpp;
namespace fs = std::filesystem;

/* Both cases use the parents below; tests/expect_cleanup.cmake checks that nothing is left in them. */

namespace scratch_test {

const std::string sharedParent = "scratch_test_shared";
const std::string localParent = "scratch_test_local";

MultiResolutionAnalysis<3> makeMRA() {
    BoundingBox<3> box(-1, {-1, -1, -1}, {2, 2, 2});
    InterpolatingBasis basis(5);
    return MultiResolutionAnalysis<3>(box, basis);
}

void projectGauss(FunctionTree<3> &tree, double x0) {
    const double beta = 50.0;
    Coord<3> pos{x0, x0 + 0.1, x0 + 0.2};
    GaussFunc<3> func(beta, std::pow(beta / pi, 1.5), pos);
    project<3>(1.0e-4, tree, func);
}

std::string runDir(const std::string &parent) {
    char host[256];
    if (gethostname(host, sizeof(host)) != 0) host[0] = '\0';
    host[sizeof(host) - 1] = '\0';
    const std::string name = "mrcpp_" + std::string(host) + "_" + std::to_string(getpid()) + "_r0";
    return (fs::absolute(parent) / name).string();
}

} // namespace scratch_test

TEST_CASE("Scratch context", "[scratch]") {
    using namespace scratch_test;
    scratch::set_paths(sharedParent, localParent);
    auto mra = makeMRA();
    FunctionTree<3> a(mra);
    FunctionTree<3> b(mra);
    projectGauss(a, 0.3);
    projectGauss(b, -0.2);

    const scratch::Counters before = scratch::counters();
    const std::string fileLocal = scratch::store_tree(a, true);
    const std::string fileShared = scratch::store_tree(b, false);
    const scratch::Counters after = scratch::counters();

    REQUIRE(fileLocal != fileShared);
    REQUIRE(fs::exists(fileLocal));
    REQUIRE(fs::exists(fileShared));
    REQUIRE(fs::path(fileLocal).parent_path() == fs::path(runDir(localParent)));
    REQUIRE(fs::path(fileShared).parent_path() == fs::path(runDir(sharedParent)));

    const long sizes = static_cast<long>(fs::file_size(fileLocal) + fs::file_size(fileShared));
    REQUIRE(after.stores == before.stores + 2);
    REQUIRE(after.liveFiles == before.liveFiles + 2);
    REQUIRE(after.bytesWritten == before.bytesWritten + sizes);
    REQUIRE(after.maxLiveFiles >= after.liveFiles);

    FunctionTree<3> c(mra);
    scratch::load_tree(c, fileLocal);
    const scratch::Counters loaded = scratch::counters();
    REQUIRE(loaded.loads == after.loads + 1);
    REQUIRE(loaded.bytesRead == after.bytesRead + static_cast<long>(fs::file_size(fileLocal)));
    REQUIRE(c.getSquareNorm() == a.getSquareNorm());

    scratch::remove_file(fileLocal);
    REQUIRE(not fs::exists(fileLocal));
    REQUIRE(scratch::counters().liveFiles == after.liveFiles - 1);
    scratch::remove_file(fileLocal);
    REQUIRE(scratch::counters().liveFiles == after.liveFiles - 1);

    scratch::finalize();
    REQUIRE(not fs::exists(runDir(sharedParent)));
    REQUIRE(not fs::exists(runDir(localParent)));
    REQUIRE(fs::exists(fs::absolute(sharedParent)));
    REQUIRE(fs::exists(fs::absolute(localParent)));
    scratch::remove_file(fileShared); // the directory is already gone
    REQUIRE(scratch::counters().liveFiles == 0);

    const std::string again = scratch::store_tree(a, true);
    REQUIRE(fs::exists(again));
    scratch::remove_file(again);

    scratch::finalize();
    scratch::finalize();
    REQUIRE(not fs::exists(runDir(localParent)));
}

TEST_CASE("Scratch context, one directory", "[scratch]") {
    using namespace scratch_test;
    auto mra = makeMRA();
    FunctionTree<3> a(mra);
    projectGauss(a, 0.3);
    fs::create_directories(localParent); // the wrapper requires both parents

    SECTION("local path empty means the shared path") {
        scratch::set_paths(sharedParent);
        const std::string fileLocal = scratch::store_tree(a, true);
        const std::string fileShared = scratch::store_tree(a, false);
        REQUIRE(fs::path(fileLocal).parent_path() == fs::path(runDir(sharedParent)));
        REQUIRE(fs::path(fileShared).parent_path() == fs::path(runDir(sharedParent)));
        REQUIRE(fs::exists(fileLocal));
        REQUIRE(fs::exists(fileShared));
    }
    SECTION("the same directory spelled two ways") {
        scratch::set_paths(sharedParent + "/", "./" + sharedParent);
        const std::string fileShared = scratch::store_tree(a, false);
        const std::string fileLocal = scratch::store_tree(a, true); // must not remove the shared run directory
        REQUIRE(fs::exists(fileShared));
        REQUIRE(fs::exists(fileLocal));
    }
    SECTION("first stores from several threads") {
        scratch::set_paths(sharedParent, localParent);
        const long live = scratch::counters().liveFiles;
        const int n = 8;
        std::vector<std::string> files(n);
#pragma omp parallel for num_threads(4)
        for (int i = 0; i < n; i++) files[i] = scratch::store_tree(a, i % 2 == 0);
        for (const auto &f : files) REQUIRE(fs::exists(f));
        REQUIRE(scratch::counters().liveFiles == live + n);
        for (const auto &f : files) scratch::remove_file(f);
    }
    scratch::finalize();
    REQUIRE(scratch::counters().liveFiles == 0);
    REQUIRE(not fs::exists(runDir(sharedParent)));
}

TEST_CASE("Scratch cleanup at exit", "[.scratch_exit]") {
    using namespace scratch_test;
    scratch::set_paths(sharedParent, localParent);
    auto mra = makeMRA();
    FunctionTree<3> a(mra);
    projectGauss(a, 0.3);
    const std::string fileLocal = scratch::store_tree(a, true);
    const std::string fileShared = scratch::store_tree(a, false);
    REQUIRE(fs::exists(fileLocal)); // both per-run directories are removed by the static destructor at process exit
    REQUIRE(fs::exists(fileShared));
}

TEST_CASE("Scratch offload", "[scratch]") {
    using namespace scratch_test;
    scratch::set_paths(sharedParent, localParent);
    auto mra = makeMRA();
    SetdefaultMRA(&mra);

    const double beta = 50.0;
    auto gauss = [beta](const Coord<3> &r) {
        const double x = r[0] - 0.3, y = r[1] - 0.4, z = r[2] - 0.5;
        return std::exp(-beta * (x * x + y * y + z * z));
    };
    CompFunction<3> source;
    project_real(source, gauss, 1.0e-4);
    const int ncomp = source.Ncomp();
    const double sqNorm = source.getSquareNorm();
    const int nNodes = source.getNNodes();
    const long live = scratch::counters().liveFiles;

    {
        CompFunction<3> off = offload(source);
        REQUIRE(off.isOffloaded());
        REQUIRE(not source.isOffloaded());
        REQUIRE(source.getSquareNorm() == sqNorm);
        REQUIRE(source.getNNodes() == nNodes);
        REQUIRE(off.getNNodes() == nNodes);
        REQUIRE(off.getSizeNodes() == source.getSizeNodes());
        REQUIRE(scratch::counters().liveFiles == live + ncomp);

        // a shallow copy made while offloaded sees the restored trees
        CompFunction<3> copy = off;
        off.restore();
        REQUIRE(not copy.isOffloaded());
        REQUIRE(copy.Ncomp() == ncomp);
        REQUIRE(copy.getSquareNorm() == sqNorm);
        REQUIRE(std::abs(dot(copy, source)) == Catch::Approx(sqNorm).epsilon(1.0e-14));
        off.restore(); // no-op
        REQUIRE(scratch::counters().liveFiles == live + ncomp);

        // release keeps the files, restore reads them again
        copy.release();
        REQUIRE(off.isOffloaded());
        REQUIRE(off.getNNodes() == nNodes);
        REQUIRE(scratch::counters().liveFiles == live + ncomp);
        off.restore();
        REQUIRE(copy.getSquareNorm() == sqNorm);
        REQUIRE(std::abs(dot(copy, source)) == Catch::Approx(sqNorm).epsilon(1.0e-14));
        source.release(); // no files: no-op
        REQUIRE(not source.isOffloaded());

        // a component without a tree is stored without a file and restored as zero
        CompFunction<3> g(source.data(), false);
        g.func_ptr->data.Ncomp = 1;
        CompFunction<3> gOff = offload(g);
        REQUIRE(scratch::counters().liveFiles == live + ncomp);
        gOff.restore();
        REQUIRE(gOff.Ncomp() == 1);
        REQUIRE(gOff.getSquareNorm() == 0.0);

        // the type comes from the record, not from the current data
        CompFunction<3> flip = offload(source);
        flip.func_ptr->data.isreal = 0;
        flip.func_ptr->data.iscomplex = 1;
        flip.restore();
        REQUIRE(flip.isreal());
        REQUIRE(not flip.iscomplex());
        REQUIRE(flip.getSquareNorm() == sqNorm);
        REQUIRE(std::abs(dot(flip, source)) == Catch::Approx(sqNorm).epsilon(1.0e-14));

        // the meta data of the input is on the returned function; restore keeps the current one
        CompFunction<3> m;
        deep_copy(m, source);
        m.func_ptr->data.c1[0] = {0.5, 0.25};
        m.func_ptr->data.rank = 3;
        m.func_ptr->data.conj = 1;
        CompFunction<3> mOff = offload(m);
        REQUIRE(mOff.func_ptr->data.c1[0] == ComplexDouble(0.5, 0.25));
        REQUIRE(mOff.func_ptr->data.rank == 3);
        REQUIRE(mOff.conj() == 1);
        mOff.func_ptr->data.c1[0] = {2.0, 0.0};
        mOff.restore();
        REQUIRE(mOff.Ncomp() == ncomp);
        REQUIRE(mOff.func_ptr->data.c1[0] == ComplexDouble(2.0, 0.0));
        REQUIRE(mOff.func_ptr->data.rank == 3);
        REQUIRE(mOff.conj() == 1);
        REQUIRE(mOff.real(0).getSquareNorm() == source.real(0).getSquareNorm());
    }
    REQUIRE(scratch::counters().liveFiles == live);

    scratch::finalize();
}

/* Hidden cases that must end in MSG_ABORT (tests/utils/CMakeLists.txt, tests/expect_abort.cmake). They store
 * nothing, so no scratch files are left behind. */

TEST_CASE("Scratch offload abort, shared", "[.scratch_abort_shared]") {
    CompFunction<3> f;
    f.func_ptr->data.shared = 1;
    offload(f);
}

TEST_CASE("Scratch offload abort, offloaded", "[.scratch_abort_offloaded]") {
    CompFunction<3> f;
    CompFunction<3> off = offload(f);
    offload(off);
}

TEST_CASE("Scratch offload abort, real and complex", "[.scratch_abort_both]") {
    CompFunction<3> f;
    f.func_ptr->data.isreal = 1;
    f.func_ptr->data.iscomplex = 1;
    offload(f);
}

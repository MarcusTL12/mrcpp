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

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <functional>
#include <vector>

#include "catch2/catch_all.hpp"

#include "factory_functions.h"

#include "treebuilders/project.h"
#include "trees/FunctionNode.h"

using namespace mrcpp;

/* The hidden abort cases at the end write their files in the current directory and cannot
 * remove them before they abort; tests/expect_abort.cmake removes them after a CTest run. */

namespace tree_compact_io {

template <int D> MultiResolutionAnalysis<D> makeMRA(bool legendre, int k) {
    std::array<int, D> l;
    std::array<int, D> nb;
    for (int d = 0; d < D; d++) {
        l[d] = -1;
        nb[d] = 2;
    }
    BoundingBox<D> box(-1, l, nb);
    if (legendre) {
        LegendreBasis basis(k);
        return MultiResolutionAnalysis<D>(box, basis);
    }
    InterpolatingBasis basis(k);
    return MultiResolutionAnalysis<D>(box, basis);
}

template <int D> GaussFunc<D> makeGauss(double beta, double x0) {
    Coord<D> pos;
    for (int d = 0; d < D; d++) pos[d] = x0 + 0.1 * d;
    return GaussFunc<D>(beta, std::pow(beta / pi, D / 2.0), pos);
}

template <typename T> bool sameBits(const T *a, const T *b, int n) {
    return std::memcmp(a, b, n * sizeof(T)) == 0;
}

template <int D, typename T> void compareNodes(const MWNode<D, T> &a, const MWNode<D, T> &b) {
    REQUIRE(a.getNodeIndex() == b.getNodeIndex());
    REQUIRE(a.isEndNode() == b.isEndNode());
    if (not a.isEndNode()) REQUIRE(a.isBranchNode() == b.isBranchNode()); // an end node's children are generated, not stored
    REQUIRE(a.isRootNode() == b.isRootNode());
    REQUIRE(a.hasCoefs() == b.hasCoefs());
    REQUIRE(a.isAllocated() == b.isAllocated());
    REQUIRE(a.isGenNode() == b.isGenNode());
    const double na = a.getSquareNorm();
    const double nb = b.getSquareNorm();
    REQUIRE(sameBits(&na, &nb, 1));
    for (int i = 0; i < (1 << D); i++) {
        const double ca = a.getComponentNorm(i);
        const double cb = b.getComponentNorm(i);
        REQUIRE(sameBits(&ca, &cb, 1));
    }
    const double ma = a.getMaxSquareNorm();
    const double mb = b.getMaxSquareNorm();
    REQUIRE(sameBits(&ma, &mb, 1));
    const double wa = a.getMaxWSquareNorm();
    const double wb = b.getMaxWSquareNorm();
    REQUIRE(sameBits(&wa, &wb, 1));
    REQUIRE(a.getNCoefs() == b.getNCoefs());
    REQUIRE(sameBits(a.getCoefs(), b.getCoefs(), a.getNCoefs()));
}

/* Bitwise comparison of two trees, node by node in the same preorder walk */
template <int D, typename T> void compareTrees(const FunctionTree<D, T> &a, const FunctionTree<D, T> &b) {
    REQUIRE(a.getNNodes() == b.getNNodes());
    REQUIRE(a.getNEndNodes() == b.getNEndNodes());
    REQUIRE(a.getSquareNorm() == b.getSquareNorm());
    REQUIRE(a.conjugate() == b.conjugate());
    REQUIRE(b.getNGenNodes() == 0);
    REQUIRE(a.getNRootNodes() == b.getNRootNodes());

    std::vector<std::pair<const MWNode<D, T> *, const MWNode<D, T> *>> stack;
    for (int i = a.getNRootNodes() - 1; i >= 0; i--) stack.push_back({&a.getRootMWNode(i), &b.getRootMWNode(i)});
    int count = 0;
    while (not stack.empty()) {
        auto pair = stack.back();
        stack.pop_back();
        count++;
        compareNodes<D, T>(*pair.first, *pair.second);
        if (pair.first->isEndNode() or not pair.first->isBranchNode()) {
            REQUIRE(not pair.second->isBranchNode());
            continue;
        }
        for (int c = (1 << D) - 1; c >= 0; c--) stack.push_back({&pair.first->getMWChild(c), &pair.second->getMWChild(c)});
    }
    REQUIRE(count == a.getNNodes());
    for (int i = 0; i < a.getNEndNodes(); i++) REQUIRE(a.getEndMWNode(i).getNodeIndex() == b.getEndMWNode(i).getNodeIndex());
}

/* Bytes of the file (header, node records, end node table), from the format description */
template <int D, typename T> long compactFileBytes(int k, int nNodes, int nEndNodes) {
    const long header = 8 + 4 * (9 + 2 * D) + 8 * D + 4 + 8 + 4;
    long nCoefs = 1 << D;
    for (int d = 0; d < D; d++) nCoefs *= (k + 1);
    const long record = 4 * (1 + D) + 1 + 8 * (1 + (1 << D) + 2) + nCoefs * sizeof(T);
    return header + nNodes * record + 4 + 4L * nEndNodes;
}

long fileSize(const std::string &name) {
    return static_cast<long>(std::filesystem::file_size(name));
}

template <int D> void testRoundTrip(bool legendre, int k, double prec, const std::string &name) {
    auto mra = makeMRA<D>(legendre, k);
    auto func = makeGauss<D>(50.0, 0.3);
    FunctionTree<D> src(mra);
    project<D>(prec, src, func);
    src.saveCompact(name);
    REQUIRE(fileSize(name) == compactFileBytes<D, double>(k, src.getNNodes(), src.getNEndNodes()));
    FunctionTree<D> dst(mra);
    dst.loadCompact(name);
    compareTrees<D, double>(src, dst);
    std::remove(name.c_str());
}

TEST_CASE("Compact tree round trip, real", "[tree_compact_io]") {
    SECTION("1D interpolating k=5") {
        testRoundTrip<1>(false, 5, 1.0e-6, "compact_rt_1d_i5.cmp");
    }
    SECTION("1D legendre k=7") {
        testRoundTrip<1>(true, 7, 1.0e-8, "compact_rt_1d_l7.cmp");
    }
    SECTION("3D interpolating k=5") {
        testRoundTrip<3>(false, 5, 1.0e-4, "compact_rt_3d_i5.cmp");
    }
    SECTION("3D legendre k=7") {
        testRoundTrip<3>(true, 7, 1.0e-5, "compact_rt_3d_l7.cmp");
    }
}

TEST_CASE("Compact tree of a cropped tree", "[tree_compact_io]") {
    const std::string name = "compact_crop.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra);
    project<3>(1.0e-7, src, func);
    const int nBefore = src.getNNodes();
    src.crop(1.0e-3, 1.0, false);
    REQUIRE(src.getNNodes() < nBefore);
    REQUIRE(src.getNGenNodes() == 0);

    src.saveCompact(name);
    const long compactSize = fileSize(name);
    FunctionTree<3> dst(mra);
    dst.loadCompact(name);
    compareTrees<3, double>(src, dst);
    std::remove(name.c_str());

    src.saveTree("compact_crop_old"); // appends ".tree"
    const long oldSize = fileSize("compact_crop_old.tree");
    std::remove("compact_crop_old.tree");
    REQUIRE(compactSize < oldSize);
}

TEST_CASE("Compact tree save does not touch generated nodes", "[tree_compact_io]") {
    const std::string name = "compact_gen.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra);
    project<3>(1.0e-4, src, func);

    // Asking for a node below an end node generates it
    Coord<3> r = func.getPos();
    const NodeIndex<3> endIdx = src.getNodeOrEndNode(r).getNodeIndex();
    src.getNode(endIdx.child(0).child(0), false);
    REQUIRE(src.getNGenNodes() > 0);

    const int nNodes = src.getNNodes();
    const int nGen = src.getNGenNodes();
    const double norm = src.getSquareNorm();
    src.saveCompact(name);
    REQUIRE(src.getNNodes() == nNodes);
    REQUIRE(src.getNGenNodes() == nGen);
    REQUIRE(src.getSquareNorm() == norm);

    FunctionTree<3> dst(mra);
    dst.loadCompact(name);
    compareTrees<3, double>(src, dst);
    REQUIRE(not dst.getNodeOrEndNode(r).isBranchNode());
    std::remove(name.c_str());
}

TEST_CASE("Compact tree load replaces the content", "[tree_compact_io]") {
    const std::string nameA = "compact_repl_a.cmp";
    const std::string nameB = "compact_repl_b.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto funcA = makeGauss<3>(50.0, 0.3);
    auto funcB = makeGauss<3>(5.0, -0.4);
    FunctionTree<3> big(mra);
    FunctionTree<3> small(mra);
    project<3>(1.0e-5, big, funcA);
    project<3>(1.0e-2, small, funcB);
    REQUIRE(small.getNNodes() < big.getNNodes());
    big.saveCompact(nameA);
    small.saveCompact(nameB);

    FunctionTree<3> target(mra);
    target.loadCompact(nameA);
    compareTrees<3, double>(big, target);
    target.getNode(target.getEndMWNode(0).getNodeIndex().child(0), false); // generated nodes are discarded too
    REQUIRE(target.getNGenNodes() > 0);
    target.loadCompact(nameB);
    compareTrees<3, double>(small, target);
    std::remove(nameA.c_str());
    std::remove(nameB.c_str());
}

TEST_CASE("Compact tree keeps the end node order", "[tree_compact_io]") {
    // Trees from rotate or MPI transfer have end node tables that are not in Hilbert order
    const std::string name = "compact_order.cmp";
    auto mra = makeMRA<3>(true, 7);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra);
    project<3>(1.0e-5, src, func);
    std::reverse(src.getEndNodeTable()->begin(), src.getEndNodeTable()->end());
    src.saveCompact(name);
    FunctionTree<3> dst(mra);
    dst.loadCompact(name);
    compareTrees<3, double>(src, dst);
    src.rescale(0.7); // sums the end node norms in table order
    dst.rescale(0.7);
    const double na = src.getSquareNorm();
    const double nb = dst.getSquareNorm();
    REQUIRE(sameBits(&na, &nb, 1));
    std::remove(name.c_str());
}

TEST_CASE("Compact tree round trip, complex", "[tree_compact_io]") {
    const std::string name = "compact_cplx.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto func = makeGauss<3>(50.0, 0.3);
    auto f = [&func](const Coord<3> &r) { return ComplexDouble(func.evalf(r), 0.5 * func.evalf(r) * r[0]); };
    FunctionTree<3, ComplexDouble> src(mra);
    project<3, ComplexDouble>(1.0e-4, src, std::function<ComplexDouble(const Coord<3> &)>(f));
    src.setConjugate(true);
    src.saveCompact(name);
    FunctionTree<3, ComplexDouble> dst(mra);
    dst.loadCompact(name);
    compareTrees<3, ComplexDouble>(src, dst);
    std::remove(name.c_str());
}

/* Hidden cases: each must end in MSG_ABORT, run by CTest (see CMakeLists.txt) */

TEST_CASE("Compact tree abort: truncated file", "[.compact_abort_truncated]") {
    const std::string name = "compact_abort_truncated.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra);
    project<3>(1.0e-3, src, func);
    src.saveCompact(name);
    std::filesystem::resize_file(name, fileSize(name) - 100);
    FunctionTree<3> dst(mra);
    dst.loadCompact(name);
}

TEST_CASE("Compact tree abort: order mismatch", "[.compact_abort_order]") {
    const std::string name = "compact_abort_order.cmp";
    auto mra5 = makeMRA<3>(false, 5);
    auto mra7 = makeMRA<3>(false, 7);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra5);
    project<3>(1.0e-3, src, func);
    src.saveCompact(name);
    FunctionTree<3> dst(mra7);
    dst.loadCompact(name);
}

TEST_CASE("Compact tree abort: type mismatch", "[.compact_abort_type]") {
    const std::string name = "compact_abort_type.cmp";
    auto mra = makeMRA<3>(false, 5);
    auto func = makeGauss<3>(50.0, 0.3);
    FunctionTree<3> src(mra);
    project<3>(1.0e-3, src, func);
    src.saveCompact(name);
    FunctionTree<3, ComplexDouble> dst(mra);
    dst.loadCompact(name);
}

} // namespace tree_compact_io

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

#include <set>

#include "catch2/catch_all.hpp"

#include "factory_functions.h"

#include "functions/function_utils.h"

#include "treebuilders/add.h"
#include "treebuilders/grid.h"
#include "treebuilders/multiply.h"
#include "treebuilders/project.h"
#include "trees/MWNode.h"
#include "utils/tree_utils.h"

using namespace mrcpp;

namespace projection {

template <int D> void testProjectFunction();
template <int D> void testProjectNarrowPeriodicGaussian();
template <int D> void testProjectWidePeriodicGaussian();

SCENARIO("Projecting Gaussian function", "[projection], [tree_builder], [trees]") {
    GIVEN("a Gaussian of unit charge in 1D") { testProjectFunction<1>(); }
    GIVEN("a Gaussian of unit charge in 2D") { testProjectFunction<2>(); }
    GIVEN("a Gaussian of unit charge in 3D") { testProjectFunction<3>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 1D") { testProjectNarrowPeriodicGaussian<1>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 2D") { testProjectNarrowPeriodicGaussian<2>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 3D") { testProjectNarrowPeriodicGaussian<3>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 1D") { testProjectWidePeriodicGaussian<1>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 2D") { testProjectWidePeriodicGaussian<2>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 3D") { testProjectWidePeriodicGaussian<3>(); }
}

template <int D> void testProjectFunction() {
    GaussFunc<D> *func = nullptr;
    initialize(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);

    WHEN("the function is projected on the default grid") {
        FunctionTree<D> tree(*mra);
        project(-1.0, tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(tree.integrate() == Catch::Approx(1.0).margin(1.0)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = tree.getSquareNorm();
            REQUIRE(dot(tree, tree) == Catch::Approx(norm));
        }
    }
    WHEN("the function is projected on an adapted grid") {
        FunctionTree<D> tree(*mra);
        build_grid(tree, *func);
        project(-1.0, tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(tree.integrate() == Catch::Approx(1.0).epsilon(1.0e-3)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = tree.getSquareNorm();
            REQUIRE(dot(tree, tree) == Catch::Approx(norm));
        }
    }
    WHEN("the function is projected with guaranteed precision") {
        const double prec = 1.0e-4;
        FunctionTree<D> f_tree(*mra);
        project(prec, f_tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(f_tree.integrate() == Catch::Approx(1.0).epsilon(1.0e-8)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = f_tree.getSquareNorm();
            REQUIRE(dot(f_tree, f_tree) == Catch::Approx(norm));
        }
        AND_WHEN("the function is projected on an identical grid") {
            FunctionTree<D> g_tree(*mra);
            copy_grid(g_tree, f_tree);

            project(-1.0, g_tree, *func);
            THEN("it integrates to the same value") {
                const double charge = f_tree.integrate();
                REQUIRE(g_tree.integrate() == Catch::Approx(charge));
            }
            THEN("the dot product with the original is equal to their squared norm") {
                const double norm = f_tree.getSquareNorm();
                REQUIRE(dot(g_tree, f_tree) == Catch::Approx(norm));
            }
        }
    }
    finalize(&mra);
    finalize(&func);
}

template <int D> void testProjectNarrowPeriodicGaussian() {
    const auto prec = 1.0e-4;

    auto period = std::array<double, D>{};
    period.fill(2.0); // Creating a world with period 2 in each direction
    auto periodic = true;

    GaussFunc<D> *func = nullptr;
    initialize<D>(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize<D>(&mra, periodic, period);

    // Periodify Gaussian
    auto periodic_func = func->periodify(period);

    FunctionTree<D> f_tree(*mra);
    build_grid<D>(f_tree, periodic_func);
    project<D>(prec, f_tree, periodic_func);
    REQUIRE(f_tree.integrate() == Catch::Approx(1.0));
}

template <int D> void testProjectWidePeriodicGaussian() {
    const auto prec = 1.0e-4;

    auto period = std::array<double, D>{};
    period.fill(2.0); // Creating a world with period 2 in each direction
    auto pos = Coord<D>{};
    pos.fill(1.0);

    auto alpha = 1.0;
    auto beta = std::pow(alpha / pi, static_cast<double>(D) / 2.0);
    auto func = GaussFunc<D>(alpha, beta, pos);
    auto periodic_func = func.periodify(period);

    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize<D>(&mra, true, period);

    FunctionTree<D> f_tree(*mra);
    build_grid<D>(f_tree, periodic_func);
    project<D>(prec, f_tree, periodic_func);
    REQUIRE(f_tree.integrate() == Catch::Approx(1.0));
}

TEST_CASE("Crop FunctionTree", "[function_tree], [crop]") {
    const int D = 3;
    const auto prec_1 = 1.0e-3;
    const auto prec_21 = 1.0e-5;
    const auto prec_22 = 1.0e-2;
    Printer::init(0);

    GaussFunc<D> *func = nullptr;
    initialize(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);

    FunctionTree<D> tree_1(*mra);
    project(prec_1, tree_1, *func);

    FunctionTree<D> tree_2(*mra);
    project(prec_21, tree_2, *func);

    const int nodes_1 = tree_1.getNNodes();
    const int nodes_21 = tree_2.getNNodes();
    REQUIRE(nodes_21 > nodes_1);

    tree_2.crop(prec_22);

    const int nodes_22 = tree_2.getNNodes();
    REQUIRE(nodes_22 < nodes_21);
}

SCENARIO("Cropping keeps every branch node that passes the split check", "[function_tree], [crop]") {
    // crop must not delete a subtree that holds a node above the threshold (as when it stopped at the first end-node child)
    Printer::init(0);
    const double prec = 1.0e-3;
    BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2});
    MultiResolutionAnalysis<3> mra(world, LegendreBasis(5));
    auto f = [](const Coord<3> &r) { // broad plus narrow Gaussian
        double c[3] = {0.31, 0.37, -0.29}, e[3] = {-0.43, 0.12, 0.55}, c2 = 0.0, e2 = 0.0;
        for (int i = 0; i < 3; i++) {
            c2 += (r[i] - c[i]) * (r[i] - c[i]);
            e2 += (r[i] - e[i]) * (r[i] - e[i]);
        }
        return std::exp(-3.0 * e2) + std::exp(-3.0e3 * c2);
    };
    FunctionTree<3> tree(mra);
    project<3, double>(1.0e-6, tree, f);
    FunctionTree<3> fine(mra);
    tree.deep_copy(&fine);

    // branch nodes that pass the split check, by index (crop moves nodes in memory)
    std::vector<NodeIndex<3>> keep;
    int nTrigger = 0; // passing nodes under a failing parent: necessary for the bug
    std::set<NodeIndex<3>> seen;
    for (int n = 0; n < tree.getNEndNodes(); n++) {
        MWNode<3> *node = &tree.getEndMWNode(n);
        while (node->hasParent()) {
            node = &node->getMWParent();
            if (not seen.insert(node->getNodeIndex()).second) break;
            if (not tree_utils::split_check(*node, prec, 1.0, false)) continue;
            keep.push_back(node->getNodeIndex());
            if (node->hasParent() and not tree_utils::split_check(node->getMWParent(), prec, 1.0, false)) nTrigger++;
        }
    }
    REQUIRE(nTrigger > 0);

    tree.crop(prec, 1.0, false);
    THEN("those nodes are still branch nodes") {
        int nLost = 0;
        for (auto &idx : keep) {
            const MWNode<3> &node = tree.getNodeOrEndNode(idx);
            if (node.getScale() != idx.getScale() or not node.isBranchNode()) nLost++;
        }
        REQUIRE(nLost == 0);
    }
    THEN("the cropped function is within the precision") {
        FunctionTree<3> diff(mra);
        copy_grid(diff, fine);
        add(-1.0, diff, 1.0, fine, -1.0, tree);
        REQUIRE(std::sqrt(diff.getSquareNorm() / fine.getSquareNorm()) < prec);
    }
}

} // namespace projection

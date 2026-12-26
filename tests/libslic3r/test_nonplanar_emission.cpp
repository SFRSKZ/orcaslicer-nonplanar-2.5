// Start points and print order of conformal shells.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/NonplanarEmission.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {

constexpr float bead = 0.42f;

ExtrusionPath conformal_path(ExtrusionRole role, float width, const std::vector<Vec2d> &points)
{
    ExtrusionPath path(role, 0.08, width, 0.2f);
    path.nonplanar_source = true;
    for (const Vec2d &p : points)
        path.polyline.points.emplace_back(scaled<coord_t>(p.x()), scaled<coord_t>(p.y()), scaled<coord_t>(1.));
    return path;
}

ExtrusionLoop conformal_loop(const std::vector<Vec2d> &points)
{
    ExtrusionPaths paths;
    paths.emplace_back(conformal_path(erExternalPerimeter, bead, points));
    return ExtrusionLoop(std::move(paths));
}

double distance_mm(const Point &a, const Point &b) { return unscaled<double>((a - b).cast<double>().norm()); }

std::vector<const ExtrusionEntity*> pointers(const std::vector<ExtrusionPath> &paths)
{
    std::vector<const ExtrusionEntity*> out;
    for (const ExtrusionPath &path : paths)
        out.push_back(&path);
    return out;
}

} // namespace

TEST_CASE("A conformal loop does not start in a narrow tip", "[NonplanarEmission]")
{
    // A slice 10 mm long that opens from 0 to 4 mm.
    ExtrusionLoop loop = conformal_loop({ { 0., 0. }, { 10., -2. }, { 10., 2. }, { 0., 0. } });
    const double  length = loop.length();
    REQUIRE(loop.first_point() == Point(0, 0));

    move_start_out_of_tip(loop);

    // Three beads fit between the two sides where the loop starts now.
    CHECK(2. * std::abs(unscaled<double>(loop.first_point().y())) > 2.9 * bead);
    // It is still the same closed loop at the same height.
    CHECK_THAT(distance_mm(loop.first_point(), loop.last_point()), WithinAbs(0., 0.001));
    CHECK_THAT(unscaled<double>(loop.length()), WithinAbs(unscaled<double>(length), 0.01));
    for (const ExtrusionPath &path : loop.paths)
        for (const Point3 &p : path.polyline.points)
            CHECK_THAT(unscaled<double>(p.z()), WithinAbs(1., 0.001));
}

TEST_CASE("A conformal loop keeps its start where moving it does not help", "[NonplanarEmission]")
{
    std::vector<Vec2d> points;
    SECTION("the loop is wide at its start") { points = { { 0., 0. }, { 10., 0. }, { 10., 10. }, { 0., 10. }, { 0., 0. } }; }
    SECTION("the loop is narrow as far as the search goes") { points = { { 0., 0. }, { 20., 0. }, { 20., 0.8 }, { -20., 0.8 }, { -20., 0. }, { 0., 0. } }; }

    ExtrusionLoop loop = conformal_loop(points);
    move_start_out_of_tip(loop);

    CHECK(loop.first_point() == Point(0, 0));
    CHECK(loop.paths.size() == 1);
}

TEST_CASE("Conformal gap fill that widens is printed from its wide end", "[NonplanarEmission]")
{
    const std::vector<ExtrusionPath> steps {
        conformal_path(erGapFill, 0.1f, { { 0., 0. }, { 1., 0. } }),
        conformal_path(erGapFill, 0.2f, { { 1., 0. }, { 2., 0. } }),
        conformal_path(erGapFill, 0.3f, { { 2., 0. }, { 3., 0. } })
    };
    std::vector<const ExtrusionEntity*>           fills = pointers(steps);
    std::vector<std::unique_ptr<ExtrusionEntity>> copies;

    start_gap_fill_wide(fills, copies);

    REQUIRE(fills.size() == steps.size());
    CHECK(fills.front()->first_point() == steps.back().last_point());
    CHECK(fills.back()->last_point() == steps.front().first_point());
    for (size_t i = 1; i < fills.size(); ++ i) {
        CHECK(fills[i]->first_point() == fills[i - 1]->last_point());
        CHECK(dynamic_cast<const ExtrusionPath&>(*fills[i]).width < dynamic_cast<const ExtrusionPath&>(*fills[i - 1]).width);
    }
}

TEST_CASE("Other fills keep their chained order", "[NonplanarEmission]")
{
    std::vector<ExtrusionPath> steps;
    SECTION("the gap fill already starts at its wide end") {
        steps = { conformal_path(erGapFill, 0.3f, { { 0., 0. }, { 1., 0. } }), conformal_path(erGapFill, 0.1f, { { 1., 0. }, { 2., 0. } }) };
    }
    SECTION("the steps do not touch") {
        steps = { conformal_path(erGapFill, 0.1f, { { 0., 0. }, { 1., 0. } }), conformal_path(erGapFill, 0.3f, { { 5., 0. }, { 6., 0. } }) };
    }
    SECTION("the gap fill is planar") {
        steps = { conformal_path(erGapFill, 0.1f, { { 0., 0. }, { 1., 0. } }), conformal_path(erGapFill, 0.3f, { { 1., 0. }, { 2., 0. } }) };
        for (ExtrusionPath &path : steps)
            path.nonplanar_source = false;
    }
    SECTION("the paths are solid infill") {
        steps = { conformal_path(erTopSolidInfill, 0.1f, { { 0., 0. }, { 1., 0. } }), conformal_path(erTopSolidInfill, 0.3f, { { 1., 0. }, { 2., 0. } }) };
    }

    const std::vector<const ExtrusionEntity*>     chained = pointers(steps);
    std::vector<const ExtrusionEntity*>           fills   = chained;
    std::vector<std::unique_ptr<ExtrusionEntity>> copies;
    start_gap_fill_wide(fills, copies);

    CHECK(fills == chained);
    CHECK(copies.empty());
}

TEST_CASE("Pieces of a cut wall loop start after the gap", "[NonplanarEmission]")
{
    // The loop starts at the origin, inside the run that is left of it.
    std::vector<ExtrusionPath> pieces {
        conformal_path(erExternalPerimeter, bead, { { 0., 0. }, { 5., 0. } }),
        conformal_path(erExternalPerimeter, bead, { { 10., 10. }, { 0., 10. } }),
        conformal_path(erExternalPerimeter, bead, { { 0., 10. }, { 0., 0. } })
    };

    start_after_gap(pieces);

    REQUIRE(pieces.size() == 3);
    CHECK(pieces.front().first_point() == Point::new_scale(10., 10.));
    CHECK(pieces.back().last_point() == Point::new_scale(5., 0.));
    for (size_t i = 1; i < pieces.size(); ++ i)
        CHECK(pieces[i].first_point() == pieces[i - 1].last_point());
}

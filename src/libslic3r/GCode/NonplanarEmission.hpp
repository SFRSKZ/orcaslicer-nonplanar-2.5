// OrcaSlicer Nonplanar: ordering helpers for the emission of conformal shells (moved out of GCode.cpp).
#ifndef slic3r_GCode_NonplanarEmission_hpp_
#define slic3r_GCode_NonplanarEmission_hpp_

#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../NonplanarSchedule.hpp"
#include "../Polyline.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <tuple>
#include <vector>

namespace Slic3r {

// ---- Nonplanar top shells (ported from PrusaSlicer Nonplanar) ----
//
// Nonplanar surfaces are moved into a shared nominal layer.  The ordinary
// order is two-dimensional, so it may print a flat, higher part of the same
// nominal layer before a conformal perimeter which needs to pass beside it.
// Preserve normal ordering for purely planar work, but emit each conformal
// shell from its lower supporting shell towards its visible shell before the
// planar remainder.
struct NonplanarEmissionKey {
    bool  is_nonplanar = false;
    float shell_offset = -std::numeric_limits<float>::infinity();
};

inline void collect_nonplanar_emission_key(const ExtrusionEntity &entity, NonplanarEmissionKey &key)
{
    if (const auto *path = dynamic_cast<const ExtrusionPath*>(&entity)) {
        if (path->nonplanar_source) {
            key.is_nonplanar = true;
            key.shell_offset = std::max(key.shell_offset, path->distance_to_top);
        }
    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(&entity)) {
        for (const ExtrusionPath &path : loop->paths)
            collect_nonplanar_emission_key(path, key);
    } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath*>(&entity)) {
        for (const ExtrusionPath &path : multipath->paths)
            collect_nonplanar_emission_key(path, key);
    } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection*>(&entity)) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_nonplanar_emission_key(*child, key);
    }
}

inline NonplanarEmissionKey nonplanar_emission_key(const ExtrusionEntity &entity)
{
    NonplanarEmissionKey key;
    collect_nonplanar_emission_key(entity, key);
    return key;
}

inline bool nonplanar_before_planar(const ExtrusionEntity &left, const ExtrusionEntity &right)
{
    const NonplanarEmissionKey a = nonplanar_emission_key(left);
    const NonplanarEmissionKey b = nonplanar_emission_key(right);
    if (a.is_nonplanar != b.is_nonplanar)
        return a.is_nonplanar;
    // Larger distance-to-top is the lower (supporting) conformal shell.
    if (a.is_nonplanar && std::abs(a.shell_offset - b.shell_offset) > EPSILON)
        return a.shell_offset > b.shell_offset;
    return false;
}

inline bool same_nonplanar_emission_group(const ExtrusionEntity &left, const ExtrusionEntity &right)
{
    const NonplanarEmissionKey a = nonplanar_emission_key(left);
    const NonplanarEmissionKey b = nonplanar_emission_key(right);
    return a.is_nonplanar == b.is_nonplanar &&
        (!a.is_nonplanar || std::abs(a.shell_offset - b.shell_offset) <= EPSILON);
}

inline bool has_nonplanar_source(const ExtrusionEntity &entity)
{
    return nonplanar_emission_key(entity).is_nonplanar;
}

// A conformal path carries absolute projected heights in Point3::z; planar
// material deferred to a later layer carries its own layer height there.
// (Z anti-aliasing offsets are excluded: ZAA and nonplanar layers are exclusive.)
inline bool path_has_absolute_z(const ExtrusionPath &path)
{
    return path.nonplanar_source ||
        (! path.z_contoured && ! path.polyline.points.empty() && path.polyline.points.front().z() > 0);
}

// Islands containing conformal paths get a deterministic order: supporting
// shells first, then the visible shell, then planar islands.  This is an
// island ordering, not a geometry filter.
struct NonplanarIslandKey {
    bool   has_nonplanar = false;
    float  shell_offset  = -std::numeric_limits<float>::infinity();
    size_t source_layer  = std::numeric_limits<size_t>::max();
};

inline void collect_nonplanar_island_key(const ExtrusionEntity &entity, NonplanarIslandKey &key)
{
    if (const auto *path = dynamic_cast<const ExtrusionPath*>(&entity)) {
        if (path->nonplanar_source) {
            key.has_nonplanar = true;
            key.shell_offset = std::max(key.shell_offset, path->distance_to_top);
            key.source_layer = std::min(key.source_layer, path->source_layer_id);
        }
    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(&entity)) {
        for (const ExtrusionPath &path : loop->paths)
            collect_nonplanar_island_key(path, key);
    } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath*>(&entity)) {
        for (const ExtrusionPath &path : multipath->paths)
            collect_nonplanar_island_key(path, key);
    } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection*>(&entity)) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_nonplanar_island_key(*child, key);
    }
}

inline bool nonplanar_island_before(const NonplanarIslandKey &left, const NonplanarIslandKey &right)
{
    if (left.has_nonplanar != right.has_nonplanar)
        return left.has_nonplanar;
    if (!left.has_nonplanar)
        return false;
    // Larger distance-to-top is the lower supporting shell.  Source layer is
    // only a deterministic tie breaker; it does not change the geometry.
    if (std::abs(left.shell_offset - right.shell_offset) > EPSILON)
        return left.shell_offset > right.shell_offset;
    return left.source_layer < right.source_layer;
}

// XY arc length of a path (scaled), as measured by the deposition planner.
inline double polyline_length_scaled(const Polyline3 &polyline)
{
    double length = 0.;
    for (size_t i = 1; i < polyline.points.size(); ++ i)
        length += (polyline.points[i].to_point() - polyline.points[i-1].to_point()).cast<double>().norm();
    return length;
}

// Sub-polyline between XY arc lengths a and b; Z is interpolated.
inline Polyline3 sub_polyline(const Polyline3 &source, double a, double b)
{
    Polyline3 out;
    const Points3 &src = source.points;
    double walked = 0.;
    auto at = [](const Point3 &p, const Point3 &q, double t) {
        const Vec2d xy = p.to_point().cast<double>() + t * (q.to_point() - p.to_point()).cast<double>();
        return Point3(coord_t(std::round(xy.x())), coord_t(std::round(xy.y())),
                      coord_t(std::round(double(p.z()) + t * double(q.z() - p.z()))));
    };
    for (size_t i = 1; i < src.size(); ++ i) {
        const double len = (src[i].to_point() - src[i-1].to_point()).cast<double>().norm();
        const double s0 = walked, s1 = walked + len;
        walked = s1;
        if (s1 < a || len <= 0.)
            continue;
        if (s0 > b)
            break;
        if (out.points.empty())
            out.points.push_back(at(src[i-1], src[i], std::clamp((a - s0) / len, 0., 1.)));
        if (s1 <= b) {
            if (out.points.back() != src[i])
                out.points.push_back(src[i]);
        } else {
            out.points.push_back(at(src[i-1], src[i], (b - s0) / len));
            break;
        }
    }
    return out;
}

// Slot intervals of a path piece in its emitted direction: (slot, a, b) with
// arc lengths of the emitted polyline.  Slivers below 0.01 mm are dropped: a
// piece of almost no length would still cause a travel and descent.
inline std::vector<std::tuple<int, double, double>> plan_pieces(const NonplanarDeferral::PathPlan &plan, bool reversed, double length)
{
    std::vector<std::tuple<int, double, double>> out;
    const double scale = plan.length > 0. ? length / plan.length : 1.;
    for (size_t k = 0; k < plan.breaks.size(); ++ k) {
        const double a = plan.breaks[k].first * scale;
        const double b = (k + 1 < plan.breaks.size() ? plan.breaks[k + 1].first : plan.length) * scale;
        if (b - a <= scaled<double>(0.01))
            continue;
        out.emplace_back(plan.breaks[k].second, reversed ? length - b : a, reversed ? length - a : b);
    }
    if (reversed)
        std::reverse(out.begin(), out.end());
    return out;
}

// Pieces of one cut wall loop that share a slot, in loop order.  If the loop starts inside a
// run of consecutive pieces, the piece after the last gap goes first: the run is then printed
// without a stop where the loop happens to start (often its sharpest corner).
inline void start_after_gap(std::vector<ExtrusionPath> &pieces)
{
    auto touch = [](const ExtrusionPath &a, const ExtrusionPath &b) {
        return (a.last_point() - b.first_point()).cast<double>().norm() <= scaled<double>(0.05);
    };
    if (pieces.size() < 2 || ! touch(pieces.back(), pieces.front()))
        return;
    for (size_t i = pieces.size() - 1; i > 0; -- i)
        if (! touch(pieces[i - 1], pieces[i])) {
            std::rotate(pieces.begin(), pieces.begin() + i, pieces.end());
            return;
        }
}

// Gap fill tapers off towards a tip and arrives as one path per width step.  After chaining, print
// each run of touching conformal steps from its wide end: at the thin end the filament primed after
// a travel is more than the line itself takes.  `copies` owns the turned steps.
inline void start_gap_fill_wide(std::vector<const ExtrusionEntity*> &fills, std::vector<std::unique_ptr<ExtrusionEntity>> &copies)
{
    auto step = [&fills](size_t i) -> const ExtrusionPath* {
        const auto *path = dynamic_cast<const ExtrusionPath*>(fills[i]);
        return path != nullptr && path->nonplanar_source && path->role() == erGapFill && path->can_reverse() ? path : nullptr;
    };
    for (size_t begin = 0, end = 0; begin < fills.size(); begin = end) {
        end = begin + 1;
        if (step(begin) == nullptr)
            continue;
        while (end < fills.size() && step(end) != nullptr &&
               (step(end - 1)->last_point() - step(end)->first_point()).cast<double>().norm() <= scaled<double>(0.05))
            ++ end;
        if (step(begin)->width >= step(end - 1)->width)
            continue;
        std::reverse(fills.begin() + begin, fills.begin() + end);
        for (size_t i = begin; i < end; ++ i) {
            copies.emplace_back(fills[i]->clone());
            copies.back()->reverse();
            fills[i] = copies.back().get();
        }
    }
}

// The seam placer prefers sharp corners.  In a tip narrower than about three beads the start and
// the end of a conformal loop leave a blob that has no room to spread, and the shells above
// repeat it, so the start moves along the loop to the nearest place that is wide enough.  A loop
// that is narrow as far as the search goes keeps its start.
inline void move_start_out_of_tip(ExtrusionLoop &loop)
{
    std::vector<Vec2d>  points;
    std::vector<double> at;     // arc length from the start of the loop (mm)
    auto add = [&](const Point &p) {
        const Vec2d q = unscaled<double>(p);
        const double d = points.empty() ? 0. : (q - points.back()).norm();
        if (points.empty() || d > 1e-6) {
            at.push_back(points.empty() ? 0. : at.back() + d);
            points.push_back(q);
        }
    };
    for (const ExtrusionPath &path : loop.paths)
        for (const Point3 &p : path.polyline.points)
            add(p.to_point());
    if (points.size() < 3)
        return;
    add(loop.first_point());

    constexpr double step   = 0.1;
    constexpr double search = 10.;      // farthest move of the start (mm)
    const double     length = at.back();
    const double     narrow = 3. * double(loop.paths.front().width);
    const double     reach  = std::min(0.5 * length, 3. * search);
    auto position = [&](double s) -> Vec2d {
        s = std::fmod(s, length);
        if (s < 0.)
            s += length;
        const size_t i = std::clamp<size_t>(size_t(std::upper_bound(at.begin(), at.end(), s) - at.begin()), 1, at.size() - 1);
        const double t = std::clamp((s - at[i - 1]) / (at[i] - at[i - 1]), 0., 1.);
        return points[i - 1] + t * (points[i] - points[i - 1]);
    };
    auto in_tip = [&](double s) {
        const Vec2d p = position(s);
        for (double d = step; d <= reach; d += step) {
            const Vec2d ahead = position(s + d), behind = position(s - d);
            // The other side of the loop is close by, but far along the loop.
            for (const Vec2d &q : { ahead, behind })
                if (const double gap = (q - p).norm(); gap < narrow && d > 2. * gap)
                    return true;
            // On the tip itself: both sides leave it at less than 60 degrees.
            if (d <= narrow && (ahead - behind).norm() < d)
                return true;
        }
        return false;
    };
    if (! in_tip(0.))
        return;
    for (double d = step; d <= std::min(search, 0.5 * length); d += step)
        for (double s : { d, -d })
            if (! in_tip(s)) {
                const Vec2d p = position(s);
                loop.split_at(Point::new_scale(p.x(), p.y()), false);
                return;
            }
}

} // namespace Slic3r

#endif // slic3r_GCode_NonplanarEmission_hpp_

// Increment 22, PR 2 (docs/increments/22-auto-catchment.md, "The reduction"
// and "The red suites", PR 2 C++): the fine outline reduced by
// area-preserving segment collapse (Kronenfeld et al. 2020) to a horizontal
// tolerance, simple and with the seed kept inside.
//
// The design names this file tests/cpp/unit/area_collapse.cpp; it carries the
// test_ prefix every other suite in tests/cpp/unit/ has.
//
// Interface assumed (the design fixes the header, the function, the statuses
// and which counts exist; the spelling is chosen here and stated in the
// handback):
//
//   #include <terrain/vector_simplify/area_collapse.hpp>
//   namespace terrain::vector_simplify {
//   enum class ReduceStatus : std::uint8_t {
//       Ok, InvalidTolerance, NotCounterClockwise, TooFewVertices };
//   struct ReduceCounts {
//       std::size_t collinear;          // vertices dropped by the collinear pass
//       std::size_t collapses;          // B, C -> E replacements made
//       std::size_t rejected_crossing, rejected_seed, rejected_tolerance;
//   };
//   struct ReduceOutcome {
//       std::vector<Point2> ring;       // open: the first vertex not repeated
//       ReduceStatus status;
//       ReduceCounts counts;
//   };
//   template <pred::GeometryKernel K>
//   ReduceOutcome reduce_ring(std::span<const Point2> ring, double tolerance,
//                             std::span<const Point2> keep);
//   }
//
// The input ring is open too. On a status other than Ok the ring's content is
// not pinned.
//
// THE CHECKS ARE THE DESIGN'S GUARANTEES, computed here from the output and
// the input alone: area to 1e-9 relative; simple by a brute-force pairwise
// classify<DefaultKernel> (non-adjacent edges Disjoint, adjacent ones
// Touching); keep-points strictly inside by an exact winding number; every
// input vertex within the tolerance of the output ring and every output
// vertex within it of the input ring; the same input twice gives equal bits.
// Plus the bookkeeping identity: input size - collinear - collapses = output
// size (each collapse replaces two vertices by one).

#include <catch2/catch_test_macros.hpp>

#include <terrain/core/point.hpp>
#include <terrain/core/segment.hpp>
#include <terrain/noding/intersect.hpp>
#include <terrain/predicates/default_kernel.hpp>
#include <terrain/vector_simplify/area_collapse.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <span>
#include <vector>

using terrain::Point2;
using terrain::Segment2;
using terrain::noding::classify;
using terrain::noding::SegmentRelation;
using terrain::pred::DefaultKernel;
using terrain::pred::Orientation;
using terrain::vector_simplify::reduce_ring;
using terrain::vector_simplify::ReduceOutcome;
using terrain::vector_simplify::ReduceStatus;

namespace {

using Ring = std::vector<Point2>;

ReduceOutcome reduce(const Ring& ring, double tolerance, const Ring& keep = {}) {
    return reduce_ring<DefaultKernel>(std::span<const Point2>{ring}, tolerance,
                                      std::span<const Point2>{keep});
}

double area(const Ring& r) {
    double twice = 0.0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Point2& a = r[i];
        const Point2& b = r[(i + 1) % r.size()];
        twice += a.x * b.y - b.x * a.y;
    }
    return 0.5 * twice;
}

Segment2 edge(const Ring& r, std::size_t i) { return Segment2{r[i], r[(i + 1) % r.size()]}; }

// Brute force, exact: adjacent edges share only their vertex, others nothing.
bool simple(const Ring& r) {
    const std::size_t n = r.size();
    if (n < 3)
        return false;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j) {
            const bool adjacent = j == i + 1 || (i == 0 && j == n - 1);
            const SegmentRelation rel = classify<DefaultKernel>(edge(r, i), edge(r, j));
            if (adjacent ? rel != SegmentRelation::Touching : rel != SegmentRelation::Disjoint)
                return false;
        }
    return true;
}

// Strictly inside: on no edge, and an exact winding number of 1.
bool strictly_inside(const Point2& p, const Ring& r) {
    int winding = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Point2& a = r[i];
        const Point2& b = r[(i + 1) % r.size()];
        if (classify<DefaultKernel>(Segment2{p, p}, Segment2{a, b}) != SegmentRelation::Disjoint)
            return false;
        const Orientation o = DefaultKernel::orient2d(a, b, p);
        if (a.y <= p.y && b.y > p.y && o == Orientation::CounterClockwise)
            ++winding;
        if (a.y > p.y && b.y <= p.y && o == Orientation::Clockwise)
            --winding;
    }
    return winding == 1;
}

double distance(const Point2& p, const Point2& a, const Point2& b) {
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double len2 = dx * dx + dy * dy;
    double t = len2 > 0.0 ? ((p.x - a.x) * dx + (p.y - a.y) * dy) / len2 : 0.0;
    t = std::clamp(t, 0.0, 1.0);
    return std::hypot(p.x - (a.x + t * dx), p.y - (a.y + t * dy));
}

double distance(const Point2& p, const Ring& r) {
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < r.size(); ++i)
        best = std::min(best, distance(p, r[i], r[(i + 1) % r.size()]));
    return best;
}

// Every guarantee of the design, on one call.
void check_guarantees(const Ring& fine, double tolerance, const Ring& keep, const ReduceOutcome& out) {
    REQUIRE(out.status == ReduceStatus::Ok);
    const Ring& red = out.ring;
    REQUIRE(red.size() >= 3);
    CHECK(fine.size() - out.counts.collinear - out.counts.collapses == red.size());
    const double a0 = area(fine);
    CHECK(std::abs(area(red) - a0) <= 1e-9 * a0);
    CHECK(area(red) > 0.0); // still counter-clockwise
    CHECK(simple(red));
    for (const Point2& k : keep)
        CHECK(strictly_inside(k, red));
    const double slack = 1e-9 * std::max(1.0, tolerance);
    for (const Point2& p : fine)
        CHECK(distance(p, red) <= tolerance + slack);
    for (const Point2& p : red)
        CHECK(distance(p, fine) <= tolerance + slack);
    for (const Point2& p : red)
        CHECK((std::isfinite(p.x) && std::isfinite(p.y)));
}

bool same_bits(const Ring& a, const Ring& b) {
    return a.size() == b.size()
           && std::equal(a.begin(), a.end(), b.begin(), [](const Point2& p, const Point2& q) {
                  return std::bit_cast<std::uint64_t>(p.x) == std::bit_cast<std::uint64_t>(q.x)
                         && std::bit_cast<std::uint64_t>(p.y) == std::bit_cast<std::uint64_t>(q.y);
              });
}

// The fine outline of a w x h block of nodes (cell `cell`, first node at
// `origin`), as the tracer draws it: a vertex at the midpoint of every lattice
// edge leaving the block, counter-clockwise. 2 (w + h) vertices, of which all
// but the 8 corner-cutting ones are collinear; area (w h - 1/2) cells.
Ring block(std::size_t w, std::size_t h, double cell = 10.0, Point2 origin = {1000.0, 2000.0}) {
    Ring r;
    const auto at = [&](double i, double j) { return Point2{origin.x + i * cell, origin.y + j * cell}; };
    const double W = static_cast<double>(w), H = static_cast<double>(h);
    for (std::size_t i = 0; i < w; ++i)
        r.push_back(at(static_cast<double>(i), -0.5));
    for (std::size_t j = 0; j < h; ++j)
        r.push_back(at(W - 0.5, static_cast<double>(j)));
    for (std::size_t i = w; i-- > 0;)
        r.push_back(at(static_cast<double>(i), H - 0.5));
    for (std::size_t j = h; j-- > 0;)
        r.push_back(at(-0.5, static_cast<double>(j)));
    return r;
}

// The same up to where the cycle starts.
bool same_cycle(const Ring& a, const Ring& b) {
    if (a.size() != b.size())
        return false;
    for (std::size_t s = 0; s < a.size(); ++s) {
        bool all = true;
        for (std::size_t i = 0; i < a.size() && all; ++i)
            all = a[(s + i) % a.size()] == b[i];
        if (all)
            return true;
    }
    return a.empty();
}

Ring corners_of(const Ring& r) {
    Ring out;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Point2& a = r[(i + r.size() - 1) % r.size()];
        const Point2& b = r[(i + 1) % r.size()];
        if (DefaultKernel::orient2d(a, r[i], b) != Orientation::Collinear)
            out.push_back(r[i]);
    }
    return out;
}

// A random star polygon round `centre`: sorted distinct angles, radii on a
// half-metre grid, so it is simple and the centre is strictly inside.
Ring star(std::mt19937& rng, std::size_t n, Point2 centre = {5000.0, 7000.0}) {
    std::uniform_int_distribution<int> radius(100, 300);
    std::vector<int> ticks(3600);
    std::iota(ticks.begin(), ticks.end(), 0);
    std::shuffle(ticks.begin(), ticks.end(), rng);
    ticks.resize(n);
    std::sort(ticks.begin(), ticks.end());
    Ring r;
    for (int t : ticks) {
        const double angle = 2.0 * std::numbers::pi * t / 3600.0;
        const double rho = 0.5 * radius(rng);
        r.push_back(Point2{std::round(centre.x + rho * std::cos(angle)),
                           std::round(centre.y + rho * std::sin(angle))});
    }
    // Rounding may make three consecutive vertices collinear or two equal on
    // a small star; the fixture keeps only simple, counter-clockwise ones.
    return r;
}

} // namespace

TEST_CASE("status: an invalid tolerance, a clockwise ring, fewer than 4 vertices",
          "[vector_simplify][area_collapse][status]") {
    const Ring ring = block(5, 4);
    CHECK(reduce(ring, -1.0).status == ReduceStatus::InvalidTolerance);
    CHECK(reduce(ring, std::numeric_limits<double>::quiet_NaN()).status
          == ReduceStatus::InvalidTolerance);
    CHECK(reduce(ring, std::numeric_limits<double>::infinity()).status
          == ReduceStatus::InvalidTolerance);
    CHECK(reduce(ring, -std::numeric_limits<double>::infinity()).status
          == ReduceStatus::InvalidTolerance);

    Ring clockwise(ring.rbegin(), ring.rend());
    CHECK(reduce(clockwise, 10.0).status == ReduceStatus::NotCounterClockwise);

    const Ring triangle{{0.0, 0.0}, {10.0, 0.0}, {0.0, 10.0}};
    CHECK(reduce(triangle, 10.0).status == ReduceStatus::TooFewVertices);
    CHECK(reduce(Ring{{0.0, 0.0}, {10.0, 0.0}}, 10.0).status == ReduceStatus::TooFewVertices);
    CHECK(reduce(Ring{}, 10.0).status == ReduceStatus::TooFewVertices);

    const Ring square{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}};
    CHECK(reduce(square, 10.0).status == ReduceStatus::Ok);
}

TEST_CASE("tolerance 0 drops only the exactly collinear vertices", "[vector_simplify][area_collapse][zero]") {
    const Ring ring = block(20, 10);
    REQUIRE(ring.size() == 60);
    const ReduceOutcome out = reduce(ring, 0.0);
    REQUIRE(out.status == ReduceStatus::Ok);
    CHECK(out.counts.collinear == 52);
    CHECK(out.counts.collapses == 0);
    CHECK(same_cycle(out.ring, corners_of(ring)));
    CHECK(out.ring.size() == 8);
    CHECK(area(out.ring) == area(ring));

    // A ring with no collinear vertex comes back as it went in.
    const Ring square{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {5.0, 12.5}, {0.0, 10.0}};
    const ReduceOutcome same = reduce(square, 0.0);
    REQUIRE(same.status == ReduceStatus::Ok);
    CHECK(same_cycle(same.ring, square));
    CHECK(same.counts.collinear == 0);
}

TEST_CASE("a traced rectangle of nodes reduces to at most 8 vertices at one cell, area unchanged",
          "[vector_simplify][area_collapse][rectangle]") {
    constexpr std::array<std::array<std::size_t, 2>, 4> shapes{{{20, 10}, {3, 17}, {2, 2}, {40, 40}}};
    for (const auto& [w, h] : shapes) {
        const Ring ring = block(w, h);
        const ReduceOutcome out = reduce(ring, 10.0);
        INFO(w << " x " << h);
        check_guarantees(ring, 10.0, {}, out);
        CHECK(out.ring.size() <= 8);
        CHECK(out.ring.size() >= 4);
    }
}

TEST_CASE("a keep-point half a cell inside a tab a collapse would cut off stays inside",
          "[vector_simplify][area_collapse][keep]") {
    // A 200 m square with a tab one cell (10 m) wide and 1.5 cells tall on its
    // top side, densified at 10 m so there is plenty to collapse. At a
    // tolerance of 5 cells the tab is well within reach of a collapse; the
    // keep-point is half a cell inside the tab on every side.
    Ring ring;
    for (int x = 0; x < 200; x += 10)
        ring.push_back({static_cast<double>(x), 0.0});
    for (int y = 0; y < 200; y += 10)
        ring.push_back({200.0, static_cast<double>(y)});
    for (int x = 200; x > 110; x -= 10)
        ring.push_back({static_cast<double>(x), 200.0});
    ring.push_back({110.0, 200.0});
    ring.push_back({110.0, 215.0});
    ring.push_back({100.0, 215.0});
    ring.push_back({100.0, 200.0});
    for (int x = 90; x > 0; x -= 10)
        ring.push_back({static_cast<double>(x), 200.0});
    for (int y = 200; y > 0; y -= 10)
        ring.push_back({0.0, static_cast<double>(y)});
    REQUIRE(simple(ring));
    REQUIRE(area(ring) > 0.0);

    const Ring keep{{105.0, 210.0}};
    REQUIRE(strictly_inside(keep[0], ring));
    const ReduceOutcome out = reduce(ring, 50.0, keep);
    check_guarantees(ring, 50.0, keep, out);
}

TEST_CASE("a thin corridor at a tolerance of five cells does not cross itself",
          "[vector_simplify][area_collapse][corridor]") {
    // Two 100 m squares joined by a corridor 300 m long whose sides are 1.5
    // cells (15 m) apart, each side a zigzag of 2.5 m so every vertex is a
    // candidate. A collapse on one side that reached the other would cross.
    Ring ring{{0.0, 0.0}, {100.0, 0.0}};
    for (int k = 0; k <= 30; ++k)
        ring.push_back({100.0 + 10.0 * k, 42.5 + 2.5 * (k % 2)});
    ring.push_back({400.0, 0.0});
    ring.push_back({500.0, 0.0});
    ring.push_back({500.0, 100.0});
    ring.push_back({400.0, 100.0});
    for (int k = 30; k >= 0; --k)
        ring.push_back({100.0 + 10.0 * k, 57.5 - 2.5 * (k % 2)});
    ring.push_back({100.0, 100.0});
    ring.push_back({0.0, 100.0});
    REQUIRE(simple(ring));
    REQUIRE(area(ring) > 0.0);

    const Ring keep{{50.0, 50.0}, {450.0, 50.0}};
    const ReduceOutcome out = reduce(ring, 50.0, keep);
    check_guarantees(ring, 50.0, keep, out);
    CHECK(out.ring.size() < ring.size());
}

TEST_CASE("the same input twice gives equal bits", "[vector_simplify][area_collapse][determinism]") {
    std::mt19937 rng{22201};
    for (int trial = 0; trial < 20; ++trial) {
        const Ring ring = star(rng, 40);
        if (!simple(ring) || !(area(ring) > 0.0))
            continue;
        const Ring keep{{5000.0, 7000.0}};
        const ReduceOutcome a = reduce(ring, 20.0, keep);
        const ReduceOutcome b = reduce(ring, 20.0, keep);
        CHECK(a.status == b.status);
        CHECK(same_bits(a.ring, b.ring));
        CHECK(a.counts.collapses == b.counts.collapses);
    }
    const Ring rect = block(30, 7);
    CHECK(same_bits(reduce(rect, 10.0).ring, reduce(rect, 10.0).ring));
}

TEST_CASE("random star polygons keep every guarantee", "[vector_simplify][area_collapse][property]") {
    std::mt19937 rng{22202};
    std::uniform_int_distribution<std::size_t> size(8, 80);
    const double tolerances[] = {0.0, 2.0, 10.0, 30.0, 100.0};
    int checked = 0, reduced = 0;
    for (int trial = 0; trial < 300; ++trial) {
        const Ring ring = star(rng, size(rng));
        if (!simple(ring) || !(area(ring) > 0.0))
            continue;
        const Ring keep{{5000.0, 7000.0}};
        if (!strictly_inside(keep[0], ring))
            continue;
        const double tolerance = tolerances[trial % 5];
        const ReduceOutcome out = reduce(ring, tolerance, keep);
        INFO("trial " << trial << ", " << ring.size() << " vertices, tolerance " << tolerance);
        check_guarantees(ring, tolerance, keep, out);
        if (tolerance == 0.0)
            CHECK(out.counts.collapses == 0);
        ++checked;
        reduced += out.counts.collapses > 0 ? 1 : 0;
    }
    // The fixture must exercise the loop, not only the collinear pass.
    CHECK(checked > 200);
    CHECK(reduced > 100);
}

// ---------------------------------------------------------------------------
// docs/increments/219-edge-divide.md, section 8, tests 1 and 2 (the
// invariant-critical suite with section 9's mutation targets M1-M4), and
// invariants 1 and 2: every keep-point keeps its side, in or out; with a
// clearance eps > 0 every keep-point is at least eps from every collapse edge
// (A-E or E-D of an accepted collapse; here, a result edge with an end the
// fine ring does not have), so its distance to the result is at least
// min(eps, its distance to the fine ring); the keep grid gives the scan's
// result vertex for vertex (`area_collapse_scan_219.hpp`, frozen in the test).
//
// Interface assumed (section 3.3: "a new argument of reduce_ring (default 0,
// today's behaviour bit for bit)"):
//
//   template <pred::GeometryKernel K>
//   ReduceOutcome reduce_ring(std::span<const Point2> ring, double tolerance,
//                             std::span<const Point2> keep, double clearance = 0.0);
//
// Choices beyond the design (in the handback): the clearance refuses a
// collapse when a keep-point is strictly nearer than eps to A-E or E-D (so an
// accepted result has every keep-point at least eps away); a negative or
// non-finite clearance is ReduceStatus::InvalidTolerance.

#include "area_collapse_scan_219.hpp"
#include "fixture_g_219.hpp"

namespace {

ReduceOutcome reduce_eps(const Ring& ring, double tolerance, const Ring& keep, double clearance) {
    return reduce_ring<DefaultKernel>(std::span<const Point2>{ring}, tolerance,
                                      std::span<const Point2>{keep}, clearance);
}

ReduceOutcome scan(const Ring& ring, double tolerance, const Ring& keep, double clearance) {
    return scan_reference::scan_reduce_ring<DefaultKernel>(std::span<const Point2>{ring}, tolerance,
                                                           std::span<const Point2>{keep}, clearance);
}

// Strictly outside: on no edge, and an exact winding number of 0.
bool strictly_outside(const Point2& p, const Ring& r) {
    int winding = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Point2& a = r[i];
        const Point2& b = r[(i + 1) % r.size()];
        if (classify<DefaultKernel>(Segment2{p, p}, Segment2{a, b}) != SegmentRelation::Disjoint)
            return false;
        const Orientation o = DefaultKernel::orient2d(a, b, p);
        if (a.y <= p.y && b.y > p.y && o == Orientation::CounterClockwise)
            ++winding;
        if (a.y > p.y && b.y <= p.y && o == Orientation::Clockwise)
            --winding;
    }
    return winding == 0;
}

// 48-vertex staircase: the tracer's fine outline (outline.trace) of a 10 x 10
// block of nodes, cell 1, node (row r, col c) at (c, 15 - r), rows and
// columns 3-12, with a one-cell notch in the middle of each side: the nodes
// (7, 12), (7, 3), (3, 8) and (12, 8) are out. Counter-clockwise.
const Ring kStaircase{
    {3, 12.5},  {2.5, 12},  {2.5, 11},  {2.5, 10},  {2.5, 9},   {3, 8.5},   {3.5, 8},   {3, 7.5},
    {2.5, 7},   {2.5, 6},   {2.5, 5},   {2.5, 4},   {2.5, 3},   {3, 2.5},   {4, 2.5},   {5, 2.5},
    {6, 2.5},   {6.5, 3},   {7, 3.5},   {7.5, 3},   {8, 2.5},   {9, 2.5},   {10, 2.5},  {11, 2.5},
    {12, 2.5},  {12.5, 3},  {12.5, 4},  {12.5, 5},  {12.5, 6},  {12.5, 7},  {12, 7.5},  {11.5, 8},
    {12, 8.5},  {12.5, 9},  {12.5, 10}, {12.5, 11}, {12.5, 12}, {12, 12.5}, {11, 12.5}, {10, 12.5},
    {9, 12.5},  {8, 12.5},  {7.5, 12},  {7, 11.5},  {6.5, 12},  {6, 12.5},  {5, 12.5},  {4, 12.5},
};
const Ring kNotches{{7, 12}, {7, 3}, {3, 8}, {12, 8}};

bool staircase_in(int x, int y) {
    const bool block = x >= 3 && x <= 12 && y >= 3 && y <= 12;
    const bool notch = (x == 7 && (y == 12 || y == 3)) || (y == 8 && (x == 3 || x == 12));
    return block && !notch;
}

// Every node of the 16 x 16 grid within `cells` (8-connected) of a node on the
// other side: in-points and out-points.
struct Band {
    Ring in, out;
};
Band staircase_band(int cells) {
    Band b;
    for (int y = 0; y < 16; ++y)
        for (int x = 0; x < 16; ++x) {
            bool near = false;
            for (int dy = -cells; dy <= cells && !near; ++dy)
                for (int dx = -cells; dx <= cells && !near; ++dx) {
                    const int u = x + dx, v = y + dy;
                    const bool other = (u < 0 || v < 0 || u > 15 || v > 15) ? staircase_in(x, y)
                                                                            : staircase_in(u, v) != staircase_in(x, y);
                    near = other;
                }
            if (near)
                (staircase_in(x, y) ? b.in : b.out).push_back(Point2{double(x), double(y)});
        }
    return b;
}

Ring joined(const Ring& a, const Ring& b) {
    Ring r = a;
    r.insert(r.end(), b.begin(), b.end());
    return r;
}

const Ring kG(fixture_g::ring.begin(), fixture_g::ring.end());
const Ring kGKeep(fixture_g::keep.begin(), fixture_g::keep.end());

// Index fixture (section 2.7): tolerance 1.0; the far keep-point fixes the
// keep grid's origin at (-10.99975, -5.1), so bucket borders fall at
// x = 10.00025 and y = -0.1.
const Ring kIndex{{0, 0.5}, {1, 1.5}, {2, 0}, {3, 0}, {10, 0}, {10, 10}, {-10, 10}, {-10, 0.5}};
const Point2 kFar{-10.99975, -5.1};
const Point2 kInLoop{9.5, -0.2};      // in the second collapse's loop, below the box of A..D
const Point2 kRightOfX10{10.0005, 5}; // 0.5 mm right of the collapse edge E-D
const Point2 kLeftOfX10{9.9995, 5};   // 0.5 mm left of it

// 500 keep-points up and right of the ring (x 30-54, y 30-49, one per bucket,
// none in a box a collapse queries; the origin stays kFar). With two
// keep-points KeepGrid::any scans every point, as its box has more buckets
// than there are points; with these, the grid answers every query.
Ring padded(Ring keep) {
    for (int i = 0; i < 500; ++i)
        keep.push_back(Point2{30.0 + static_cast<double>(i % 25), 30.0 + static_cast<double>(i / 25)});
    return keep;
}

// KeepGrid's origin: the componentwise minimum of the fine ring and the keep-points.
Point2 keep_origin(const Ring& ring, const Ring& keep) {
    Point2 o = ring[0];
    for (const Ring* r : {&ring, &keep})
        for (const Point2& q : *r)
            o = Point2{std::min(o.x, q.x), std::min(o.y, q.y)};
    return o;
}

// An upper bound on the buckets (side the tolerance) of any collapse's query
// box: the loop A..E lies in the fine ring's box grown by the tolerance (E is
// within it of the fine ring), and the query grows that by eps. When this is
// at most the number of keep-points, KeepGrid::any never falls back to the scan.
double query_buckets(const Ring& ring, const Ring& keep, double tolerance, double eps) {
    const Point2 o = keep_origin(ring, keep);
    Point2 lo = ring[0], hi = ring[0];
    for (const Point2& q : ring) {
        lo = Point2{std::min(lo.x, q.x), std::min(lo.y, q.y)};
        hi = Point2{std::max(hi.x, q.x), std::max(hi.y, q.y)};
    }
    const double g = tolerance + eps;
    const auto span = [&](double a, double b, double origin) {
        return std::floor((b + g - origin) / tolerance) - std::floor((a - g - origin) / tolerance) + 1.0;
    };
    return span(lo.x, hi.x, o.x) * span(lo.y, hi.y, o.y);
}

// Test 2b's keep-points with the padding, the origin and the grid path checked.
Ring index_keep(const Point2& p) {
    const Ring keep = padded(Ring{kFar, p});
    REQUIRE(keep_origin(kIndex, keep) == kFar);
    REQUIRE(query_buckets(kIndex, keep, 1.0, 1e-3) <= static_cast<double>(keep.size()));
    return keep;
}

bool is_fine_vertex(const Point2& p, const Ring& fine) {
    return std::find(fine.begin(), fine.end(), p) != fine.end();
}

// The result's edges by kind (section 3.3): kept fine, merged, collapse.
struct EdgeKinds {
    std::vector<Segment2> kept, merged, collapse;
};
EdgeKinds edge_kinds(const Ring& red, const Ring& fine) {
    EdgeKinds k;
    const std::size_t n = fine.size();
    for (std::size_t i = 0; i < red.size(); ++i) {
        const Point2& a = red[i];
        const Point2& b = red[(i + 1) % red.size()];
        const Segment2 s{a, b};
        if (!is_fine_vertex(a, fine) || !is_fine_vertex(b, fine)) {
            k.collapse.push_back(s);
            continue;
        }
        const auto ia = static_cast<std::size_t>(std::find(fine.begin(), fine.end(), a) - fine.begin());
        (fine[(ia + 1) % n] == b ? k.kept : k.merged).push_back(s);
    }
    return k;
}

double distance_to(const Point2& p, const std::vector<Segment2>& edges) {
    double best = std::numeric_limits<double>::infinity();
    for (const Segment2& e : edges)
        best = std::min(best, distance(p, e.a, e.b));
    return best;
}

// Invariant 1 on one call: every keep-point on its fine side, strictly, and
// with eps > 0 at least eps from every collapse edge and at least
// min(eps, its fine distance) from the result.
void check_side_and_clearance(const Ring& fine, const Ring& keep, double eps, const ReduceOutcome& out) {
    REQUIRE(out.status == ReduceStatus::Ok);
    const EdgeKinds kinds = edge_kinds(out.ring, fine);
    for (const Point2& k : keep) {
        INFO("keep-point (" << k.x << ", " << k.y << ")");
        if (strictly_inside(k, fine))
            CHECK(strictly_inside(k, out.ring));
        else if (strictly_outside(k, fine))
            CHECK(strictly_outside(k, out.ring));
        if (eps > 0.0) {
            CHECK(distance_to(k, kinds.collapse) >= eps);
            CHECK(distance(k, out.ring) >= std::min(eps, distance(k, fine)));
        }
    }
}

// Raw 32-bit words of std::mt19937, whose sequence the standard fixes; the
// distributions of <random> are not portable, so none is used.
double unit(std::mt19937& g) { return static_cast<double>(g()) / 4294967296.0; }

} // namespace

TEST_CASE("219 test 1: on the staircase no keep-point, in or out, changes side",
          "[vector_simplify][area_collapse][219][side]") {
    REQUIRE(kStaircase.size() == 48);
    REQUIRE(area(kStaircase) > 0.0);
    const Band band = staircase_band(3);
    for (const Point2& n : kNotches)
        REQUIRE(std::find(band.out.begin(), band.out.end(), n) != band.out.end());
    const Ring both = joined(band.in, band.out);
    const ReduceOutcome out = reduce(kStaircase, 2.5, both);
    check_guarantees(kStaircase, 2.5, band.in, out);
    check_side_and_clearance(kStaircase, both, 0.0, out);
    CHECK(out.counts.collapses > 0);
}

TEST_CASE("219 test 1: without the out-points the four notch nodes fall inside",
          "[vector_simplify][area_collapse][219][side]") {
    // The gate that test 1 can fail (measured in round 2: 4 with in-points only, 0 with both).
    const Band band = staircase_band(3);
    const ReduceOutcome in_only = reduce(kStaircase, 2.5, band.in);
    REQUIRE(in_only.status == ReduceStatus::Ok);
    int inside = 0;
    for (const Point2& n : kNotches)
        inside += strictly_inside(n, in_only.ring) ? 1 : 0;
    CHECK(inside == 4);
    const ReduceOutcome both = reduce(kStaircase, 2.5, joined(band.in, band.out));
    for (const Point2& n : kNotches)
        CHECK(strictly_outside(n, both.ring));
}

TEST_CASE("219 test 1: with the clearance every node of the staircase stays on its side and 1 mm off",
          "[vector_simplify][area_collapse][219][side]") {
    const Band band = staircase_band(3);
    const Ring both = joined(band.in, band.out);
    check_side_and_clearance(kStaircase, both, 1e-3, reduce_eps(kStaircase, 2.5, both, 1e-3));
}

TEST_CASE("219 test 2a: the keep grid equals the scan on the staircase and on fixture G",
          "[vector_simplify][area_collapse][219][index]") {
    REQUIRE(kG.size() == 302);
    REQUIRE(kGKeep.size() == 1530);
    const Band band = staircase_band(3);
    const Ring both = joined(band.in, band.out);
    for (const double eps : {0.0, 1e-3}) {
        INFO("eps " << eps);
        const ReduceOutcome a = reduce_eps(kStaircase, 2.5, both, eps);
        CHECK(a.status == ReduceStatus::Ok);
        CHECK(same_bits(a.ring, scan(kStaircase, 2.5, both, eps).ring));
        const ReduceOutcome g = reduce_eps(kG, 20.0, kGKeep, eps);
        CHECK(g.status == ReduceStatus::Ok);
        CHECK(same_bits(g.ring, scan(kG, 20.0, kGKeep, eps).ring));
        CHECK(g.ring.size() == 31); // fixtures2.txt: band 3 on M, 31 vertices
        check_side_and_clearance(kG, kGKeep, eps, g);
    }
    // Clearance 0 is today's call, bit for bit.
    CHECK(same_bits(reduce(kG, 20.0, kGKeep).ring, reduce_eps(kG, 20.0, kGKeep, 0.0).ring));
}

TEST_CASE("219 test 2b: a keep-point in the loop below the box of A..D refuses the collapse",
          "[vector_simplify][area_collapse][219][index]") {
    // M3: a query box from A, B, C, D only misses bucket row 4.
    const Ring keep = index_keep(kInLoop);
    CHECK(reduce(kIndex, 1.0, {}).ring.size() == 5);
    for (const double eps : {0.0, 1e-3}) {
        INFO("eps " << eps);
        const ReduceOutcome out = reduce_eps(kIndex, 1.0, keep, eps);
        CHECK(out.ring.size() == 6);
        CHECK(same_bits(out.ring, scan(kIndex, 1.0, keep, eps).ring));
    }
}

TEST_CASE("219 test 2b: a keep-point 0.5 mm off the collapse edge x = 10, on either side",
          "[vector_simplify][area_collapse][219][index][clearance]") {
    // M2 (box not grown by eps): (10.0005, 5) sits in bucket (21, 10), outside
    // the ungrown box. M4 (eps ignored): (9.9995, 5) gives 5 vertices.
    for (const Point2& p : {kRightOfX10, kLeftOfX10}) {
        INFO("p (" << p.x << ", " << p.y << ")");
        const Ring keep = index_keep(p);
        const ReduceOutcome off = reduce_eps(kIndex, 1.0, keep, 0.0);
        CHECK(off.ring.size() == 5);
        CHECK(same_bits(off.ring, scan(kIndex, 1.0, keep, 0.0).ring));
        const ReduceOutcome on = reduce_eps(kIndex, 1.0, keep, 1e-3);
        CHECK(on.ring.size() == 6);
        CHECK(same_bits(on.ring, scan(kIndex, 1.0, keep, 1e-3).ring));
    }
}

TEST_CASE("219 test 2b: the six-vertex result's edges by kind and every keep-point's distances",
          "[vector_simplify][area_collapse][219][index][clearance]") {
    const Ring all{kFar, kInLoop, kRightOfX10, kLeftOfX10};
    for (const Point2& p : {kInLoop, kRightOfX10, kLeftOfX10}) {
        INFO("p (" << p.x << ", " << p.y << ")");
        const ReduceOutcome out = reduce_eps(kIndex, 1.0, index_keep(p), 1e-3);
        REQUIRE(out.status == ReduceStatus::Ok);
        REQUIRE(out.ring.size() == 6);
        // (2, 0), (10, 0), (10, 10), (-10, 10), (-10, 0.5) and E = (1.5714, 0.6429).
        const Ring fine_part{{2, 0}, {10, 0}, {10, 10}, {-10, 10}, {-10, 0.5}};
        Ring got_fine;
        Point2 e{};
        for (const Point2& q : out.ring)
            (is_fine_vertex(q, kIndex) ? got_fine.push_back(q) : void(e = q));
        CHECK(same_cycle(got_fine, fine_part));
        CHECK(std::abs(e.x - 1.5714) < 1e-4);
        CHECK(std::abs(e.y - 0.6429) < 1e-4);
        const EdgeKinds kinds = edge_kinds(out.ring, kIndex);
        CHECK(kinds.kept.size() == 3);
        REQUIRE(kinds.merged.size() == 1);
        CHECK(((kinds.merged[0].a == Point2{2, 0} && kinds.merged[0].b == Point2{10, 0})));
        REQUIRE(kinds.collapse.size() == 2);
        // Measured (edge_types.txt), to 1e-4 at coordinates of at most 11 m.
        const std::array<std::pair<Point2, double>, 4> fine_distance{
            {{kFar, 5.6885}, {kInLoop, 0.2}, {kRightOfX10, 0.0005}, {kLeftOfX10, 0.0005}}};
        for (const auto& [k, d] : fine_distance) {
            INFO("keep-point (" << k.x << ", " << k.y << ")");
            CHECK(distance_to(k, kinds.collapse) >= 5.6885 - 1e-4);
            CHECK(std::abs(distance(k, kIndex) - d) < 1e-4);
            CHECK(distance(k, out.ring) >= std::min(1e-3, distance(k, kIndex)));
            CHECK(std::abs(distance(k, out.ring) - distance(k, kIndex)) < 1e-12);
        }
        check_side_and_clearance(kIndex, all, 1e-3, out);
    }
}

TEST_CASE("219: the index fixture at 90 km from the origin gives the same vertex counts",
          "[vector_simplify][area_collapse][219][scale]") {
    // Sub-millimetre distances in coordinates near the frame's stated bound
    // (1e5 m): a double's spacing there is 1.5e-11 m.
    const Point2 shift{90000.0, 90000.0};
    const auto moved = [&](const Ring& r) {
        Ring out;
        for (const Point2& p : r)
            out.push_back(Point2{p.x + shift.x, p.y + shift.y});
        return out;
    };
    const Ring ring = moved(kIndex);
    const std::array<std::tuple<Point2, std::size_t, std::size_t>, 3> cases{
        {{kInLoop, 6, 6}, {kRightOfX10, 5, 6}, {kLeftOfX10, 5, 6}}};
    for (const auto& [p, at0, at1] : cases) {
        const Ring keep = moved(padded(Ring{kFar, p}));
        REQUIRE(query_buckets(ring, keep, 1.0, 1e-3) <= static_cast<double>(keep.size()));
        CHECK(reduce_eps(ring, 1.0, keep, 0.0).ring.size() == at0);
        const ReduceOutcome out = reduce_eps(ring, 1.0, keep, 1e-3);
        CHECK(out.ring.size() == at1);
        check_side_and_clearance(ring, keep, 1e-3, out);
        CHECK(same_bits(out.ring, scan(ring, 1.0, keep, 1e-3).ring));
    }
}

TEST_CASE("219: a keep-point 90 km from the ring leaves the keep grid equal to the scan",
          "[vector_simplify][area_collapse][219][index][scale]") {
    // Invariant 2 on any input: one keep-point far off the ring stretches the
    // grid's extent to 9e4 cells of the tolerance 1.0, within the frame's
    // stated bound (1e5 m); the result is still the scan's, vertex for vertex.
    for (const Point2& p : {kInLoop, kRightOfX10, kLeftOfX10}) {
        INFO("p (" << p.x << ", " << p.y << ")");
        Ring keep = padded(Ring{kFar, p});
        keep.push_back(Point2{90000.0, 90000.0});
        REQUIRE(query_buckets(kIndex, keep, 1.0, 1e-3) <= static_cast<double>(keep.size()));
        for (const double eps : {0.0, 1e-3}) {
            const ReduceOutcome out = reduce_eps(kIndex, 1.0, keep, eps);
            CHECK(out.ring.size() == (eps > 0.0 || p == kInLoop ? 6U : 5U));
            CHECK(same_bits(out.ring, scan(kIndex, 1.0, keep, eps).ring));
        }
    }
}

TEST_CASE("219: a negative or non-finite clearance is refused as an invalid tolerance",
          "[vector_simplify][area_collapse][219][status]") {
    const Ring keep{kFar};
    for (const double eps : {-1e-3, std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity()}) {
        INFO("eps " << eps);
        CHECK(reduce_eps(kIndex, 1.0, keep, eps).status == ReduceStatus::InvalidTolerance);
    }
}

TEST_CASE("219: random stars with keep-points in, out and near the fine edges keep invariants 1 and 2",
          "[vector_simplify][area_collapse][219][property]") {
    std::mt19937 rng{21901};
    int checked = 0, refused_by_clearance = 0;
    for (int trial = 0; trial < 120; ++trial) {
        const Ring ring = star(rng, 12 + static_cast<std::size_t>(trial % 50));
        if (!simple(ring) || !(area(ring) > 0.0))
            continue;
        Ring keep;
        for (int i = 0; i < 40; ++i) // scattered over the star's box
            keep.push_back(Point2{4840.0 + 320.0 * unit(rng), 6840.0 + 320.0 * unit(rng)});
        for (std::size_t i = 0; i < ring.size(); i += 3) { // 0.4 mm and 2 mm off a fine edge
            const Point2 a = ring[i], b = ring[(i + 1) % ring.size()];
            const double len = std::hypot(b.x - a.x, b.y - a.y);
            const Point2 mid{0.5 * (a.x + b.x), 0.5 * (a.y + b.y)}, normal{(a.y - b.y) / len, (b.x - a.x) / len};
            const double off = (i % 2 == 0 ? 4e-4 : 2e-3) * (unit(rng) < 0.5 ? -1.0 : 1.0);
            keep.push_back(Point2{mid.x + off * normal.x, mid.y + off * normal.y});
        }
        Ring off_ring;
        for (const Point2& k : keep)
            if (strictly_inside(k, ring) || strictly_outside(k, ring))
                off_ring.push_back(k);
        const double tolerance = trial % 2 == 0 ? 10.0 : 30.0;
        INFO("trial " << trial << ", " << ring.size() << " vertices, tolerance " << tolerance);
        for (const double eps : {0.0, 1e-3}) {
            const ReduceOutcome out = reduce_eps(ring, tolerance, off_ring, eps);
            check_side_and_clearance(ring, off_ring, eps, out);
            CHECK(same_bits(out.ring, scan(ring, tolerance, off_ring, eps).ring));
        }
        refused_by_clearance += reduce_eps(ring, tolerance, off_ring, 1e-3).ring.size()
                                        != reduce_eps(ring, tolerance, off_ring, 0.0).ring.size()
                                    ? 1
                                    : 0;
        ++checked;
    }
    CHECK(checked > 60);
    CHECK(refused_by_clearance > 0); // the clearance changed some result
}

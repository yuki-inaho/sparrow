// Raster GCDH: original implementation of the algorithms described in
// Umetani and Murakami, arXiv:2104.04525v2. See docs/raster_implementation.md.
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;
namespace {
using Grid = std::vector<std::vector<int>>;
using Clock = std::chrono::steady_clock;
constexpr double kTolerance = 1e-10;

struct Interval { int lo; int hi; };
using Line = std::vector<Interval>;

Line merge_intervals(Line intervals) {
    if (intervals.empty()) return {};
    std::sort(intervals.begin(), intervals.end(), [](Interval a, Interval b) {
        return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
    });
    Line result;
    result.reserve(intervals.size());
    for (const auto interval : intervals) {
        if (result.empty() || interval.lo > result.back().hi + 1)
            result.push_back(interval);
        else
            result.back().hi = std::max(result.back().hi, interval.hi);
    }
    return result;
}

int interval_depth(const Line &line, int position) {
    const auto found = std::lower_bound(line.begin(), line.end(), position,
        [](const Interval &interval, int value) { return interval.hi < value; });
    if (found == line.end() || position < found->lo) return 0;
    // Intervals contain forbidden INTEGER displacements. Leaving an endpoint
    // needs one pixel of translation; touching cell edges does not overlap.
    return std::min(position - found->lo + 1, found->hi - position + 1);
}

struct Shape {
    int width = 0;
    int height = 0;
    long long area = 0;
    std::vector<Line> rows;
    std::vector<Line> columns;

    explicit Shape(const Grid &mask) {
        if (mask.empty() || mask.front().empty())
            throw std::invalid_argument("A raster mask must be nonempty.");
        height = static_cast<int>(mask.size());
        width = static_cast<int>(mask.front().size());
        rows.resize(height);
        columns.resize(width);
        for (int y = 0; y < height; ++y) {
            if (static_cast<int>(mask[y].size()) != width)
                throw std::invalid_argument("Raster mask rows must have equal widths.");
            int start = -1;
            for (int x = 0; x <= width; ++x) {
                const bool filled = x < width && mask[y][x] != 0;
                if (filled) { ++area; if (start < 0) start = x; }
                else if (start >= 0) { rows[y].push_back({start, x - 1}); start = -1; }
            }
        }
        if (area == 0) throw std::invalid_argument("A raster mask must contain occupied cells.");
        for (int x = 0; x < width; ++x) {
            int start = -1;
            for (int y = 0; y <= height; ++y) {
                const bool filled = y < height && mask[y][x] != 0;
                if (filled && start < 0) start = y;
                else if (!filled && start >= 0) {
                    columns[x].push_back({start, y - 1}); start = -1;
                }
            }
        }
    }
};

// NFP(A,B) stores every integer displacement of B relative to A that causes
// at least one common cell. Differences of row intervals give the exact NFP.
class NoFitRaster {
public:
    int min_x;
    int min_y;
    std::vector<Line> rows;
    std::vector<Line> columns;
    std::vector<std::array<int, 2>> corner_points;
    std::array<std::vector<int>, 2> corner_projections;
    mutable std::array<std::unordered_map<int, std::vector<int>>, 2> breakpoints;

    NoFitRaster(const Grid &first, const Grid &second)
        : NoFitRaster(Shape(first), Shape(second)) {}

    NoFitRaster(const Shape &first, const Shape &second)
        : min_x(1 - second.width), min_y(1 - second.height) {
        rows = minkowski_lines(first.rows, second.rows);
        columns = minkowski_lines(first.columns, second.columns);
        detect_fast_corners();
    }

    static std::vector<Line> minkowski_lines(const std::vector<Line> &first,
                                           const std::vector<Line> &second) {
        std::vector<Line> output(first.size() + second.size() - 1);
        const int offset = static_cast<int>(second.size()) - 1;
        for (int a = 0; a < static_cast<int>(first.size()); ++a) {
            if (first[a].empty()) continue;
            for (int b = 0; b < static_cast<int>(second.size()); ++b) {
                if (second[b].empty()) continue;
                auto &line = output[a - b + offset];
                for (const auto ai : first[a])
                    for (const auto bi : second[b])
                        line.push_back({ai.lo - bi.hi, ai.hi - bi.lo});
            }
        }
        for (auto &line : output) line = merge_intervals(std::move(line));
        return output;
    }

    const Line &scanline(int axis, int perpendicular) const {
        static const Line empty;
        const auto &lines = axis == 0 ? rows : columns;
        const int index = perpendicular - (axis == 0 ? min_y : min_x);
        return index < 0 || index >= static_cast<int>(lines.size()) ? empty : lines[index];
    }

    bool contains(int x, int y) const { return interval_depth(scanline(0, y), x) > 0; }

    std::array<int, 2> penetration_depths(int x, int y) const {
        const int horizontal = interval_depth(scanline(0, y), x);
        if (horizontal == 0) return {0, 0};
        return {horizontal, interval_depth(scanline(1, x), y)};
    }

    int penetration(int x, int y) const {
        const auto depths = penetration_depths(x, y);
        return std::min(depths[0], depths[1]);
    }

    std::vector<std::array<int, 3>> export_scanlines(int axis) const {
        if (axis != 0 && axis != 1) throw std::invalid_argument("axis must be 0 or 1.");
        std::vector<std::array<int, 3>> output;
        const auto &lines = axis == 0 ? rows : columns;
        const int origin = axis == 0 ? min_y : min_x;
        for (int index = 0; index < static_cast<int>(lines.size()); ++index)
            for (const auto interval : lines[index])
                output.push_back({index + origin, interval.lo, interval.hi});
        return output;
    }

    // Exact supplementation to the paper's projected-corner candidates.
    // The integer penalty is extended linearly between grid positions. Its
    // slope only changes here, so endpoints of their union contain a minimum
    // of ANY positively weighted sum of translated pair penalties.
    const std::vector<int> &line_breakpoints(int axis, int perpendicular) const {
        if (axis != 0 && axis != 1) throw std::invalid_argument("axis must be 0 or 1.");
        auto &cache = breakpoints[axis];
        const auto found = cache.find(perpendicular);
        if (found != cache.end()) return found->second;
        std::vector<int> result;
        const auto &line = scanline(axis, perpendicular);
        if (!line.empty()) {
            const int lo = line.front().lo - 1;
            const int hi = line.back().hi + 1;
            auto value = [&](int coordinate) {
                return axis == 0 ? penetration(coordinate, perpendicular)
                                 : penetration(perpendicular, coordinate);
            };
            int previous = 0;
            int current = value(lo);
            for (int coordinate = lo; coordinate <= hi; ++coordinate) {
                const int next = value(coordinate + 1);
                if (current - previous != next - current) result.push_back(coordinate);
                previous = current;
                current = next;
            }
        }
        return cache.emplace(perpendicular, std::move(result)).first->second;
    }

    std::size_t interval_count() const {
        std::size_t count = 0;
        for (const auto &line : rows) count += line.size();
        for (const auto &line : columns) count += line.size();
        return count;
    }

private:
    void detect_fast_corners() {
        const int width = static_cast<int>(columns.size());
        const int height = static_cast<int>(rows.size());
        // A three-cell border allows the standard radius-three FAST ring.
        const int stride = width + 6;
        std::vector<unsigned char> filled(static_cast<std::size_t>(stride) * (height + 6), 0);
        std::vector<unsigned char> contour(filled.size(), 0);
        for (int y = 0; y < height; ++y)
            for (const auto interval : rows[y])
                std::fill(filled.begin() + static_cast<std::size_t>(y + 3) * stride + interval.lo - min_x + 3,
                          filled.begin() + static_cast<std::size_t>(y + 3) * stride + interval.hi - min_x + 4, 1);
        for (int y = 3; y < height + 3; ++y)
            for (int x = 3; x < width + 3; ++x) {
                const std::size_t index = static_cast<std::size_t>(y) * stride + x;
                if (filled[index] && (!filled[index - 1] || !filled[index + 1] ||
                    !filled[index - stride] || !filled[index + stride])) contour[index] = 1;
            }
        constexpr int ring[16][2] = {{0,-3},{1,-3},{2,-2},{3,-1},{3,0},{3,1},{2,2},{1,3},
                                     {0,3},{-1,3},{-2,2},{-3,1},{-3,0},{-3,-1},{-2,-2},{-1,-3}};
        for (int y = 3; y < height + 3; ++y)
            for (int x = 3; x < width + 3; ++x) {
                if (!contour[static_cast<std::size_t>(y) * stride + x]) continue;
                int run = 0;
                bool corner = false;
                for (int k = 0; k < 24; ++k) {
                    const auto &offset = ring[k % 16];
                    const bool dark = !contour[static_cast<std::size_t>(y + offset[1]) * stride + x + offset[0]];
                    run = dark ? run + 1 : 0;
                    if (run >= 9) { corner = true; break; }
                }
                if (corner) corner_points.push_back({x - 3 + min_x, y - 3 + min_y});
            }
        for (int axis = 0; axis < 2; ++axis) {
            for (const auto &point : corner_points) corner_projections[axis].push_back(point[axis]);
            auto &projection = corner_projections[axis];
            std::sort(projection.begin(), projection.end());
            projection.erase(std::unique(projection.begin(), projection.end()), projection.end());
        }
    }
};

struct NfpView {
    const NoFitRaster *nfp;
    int sign;
    int penetration(int x, int y) const { return nfp->penetration(sign * x, sign * y); }
    const Line &raw_line(int axis, int perpendicular) const { return nfp->scanline(axis, sign * perpendicular); }
};

class NfpCache {
    const std::vector<Shape> &shapes;
    std::unordered_map<std::uint64_t, std::unique_ptr<NoFitRaster>> objects;
public:
    std::uint64_t hits = 0;
    explicit NfpCache(const std::vector<Shape> &input) : shapes(input) {}
    NfpView get(int first, int second) {
        const bool reverse = first > second;
        const int low = std::min(first, second);
        const int high = std::max(first, second);
        const std::uint64_t key = (static_cast<std::uint64_t>(low) << 32) | static_cast<unsigned>(high);
        auto found = objects.find(key);
        if (found == objects.end())
            found = objects.emplace(key, std::make_unique<NoFitRaster>(shapes[low], shapes[high])).first;
        else ++hits;
        return {found->second.get(), reverse ? -1 : 1};
    }
    std::size_t size() const { return objects.size(); }
    std::size_t interval_count() const {
        std::size_t total = 0;
        for (const auto &item : objects) total += item.second->interval_count();
        return total;
    }
    std::size_t corner_count() const {
        std::size_t total = 0;
        for (const auto &item : objects) total += item.second->corner_points.size();
        return total;
    }
};

struct Position { int x = 0; int y = 0; int orientation = 0; };
struct Settings {
    int max_outer = 20;
    int max_gls = 20;
    int max_sweeps = 12;
    int max_neighbor_steps = 64;
    int k_max = 200;
    double r_dec = 0.02;
    double r_inc = 0.005;
    std::string corner_mode = "exact";
    bool fast_local_search = true;
};
struct Counters {
    std::uint64_t line_searches = 0;
    std::uint64_t integer_candidates = 0;
    std::uint64_t evaluated_candidates = 0;
    std::uint64_t zero_gap_searches = 0;
    std::uint64_t accepted_moves = 0;
    std::uint64_t alpha_updates = 0;
    std::uint64_t cdh_calls = 0;
    std::uint64_t piece_visits = 0;
    std::uint64_t capped_cdh_calls = 0;
    std::uint64_t capped_neighbor_searches = 0;
};
struct LineResult {
    int coordinate;
    double value;
    std::vector<int> candidates;
};
struct TraceRow {
    int outer;
    int length;
    int best_length;
    long long overlap;
    std::uint64_t accepted_moves;
    std::uint64_t alpha_updates;
    double elapsed;
};

class Engine {
public:
    std::vector<Shape> shapes;
    std::vector<std::vector<int>> piece_shapes;
    const int strip_width;
    Settings settings;
    NfpCache cache;
    Counters counters;
    std::mt19937 random;
    std::vector<Position> positions;
    std::vector<Position> initial_positions;
    std::vector<Position> best_positions;
    int initial_length = 0;
    int best_length = 0;
    int area_lower_bound = 0;
    std::vector<TraceRow> trace;
    std::vector<double> alpha;
    double max_alpha_seen = 1.0;

    Engine(const std::vector<Grid> &masks, std::vector<std::vector<int>> ids,
           int width, unsigned int seed, Settings configuration)
        : piece_shapes(std::move(ids)), strip_width(width), settings(std::move(configuration)),
          cache(shapes), random(seed) {
        if (strip_width <= 0) throw std::invalid_argument("The strip width must be positive.");
        for (const auto &mask : masks) shapes.emplace_back(mask);
        if (piece_shapes.empty()) throw std::invalid_argument("At least one piece is required.");
        for (const auto &piece : piece_shapes) {
            if (piece.empty()) throw std::invalid_argument("Each piece needs an orientation.");
            bool fits = false;
            for (const int shape_id : piece) {
                if (shape_id < 0 || shape_id >= static_cast<int>(shapes.size()))
                    throw std::invalid_argument("Invalid shape ID.");
                fits = fits || shapes[shape_id].height <= strip_width;
            }
            if (!fits) throw std::invalid_argument("A piece cannot fit across the strip at any orientation.");
        }
        positions.resize(piece_shapes.size());
        alpha.assign(piece_shapes.size() * piece_shapes.size(), 1.0);
    }

    const Shape &shape(int piece, int orientation) const { return shapes[piece_shapes[piece][orientation]]; }
    double weight(int first, int second) const { return alpha[static_cast<std::size_t>(first) * positions.size() + second]; }

    int pair_penalty(int first, const Position &a, int second, const Position &b) {
        const auto &sa = shape(first, a.orientation);
        const auto &sb = shape(second, b.orientation);
        if (a.x + sa.width <= b.x || b.x + sb.width <= a.x ||
            a.y + sa.height <= b.y || b.y + sb.height <= a.y) return 0;
        return cache.get(piece_shapes[first][a.orientation], piece_shapes[second][b.orientation])
            .penetration(b.x - a.x, b.y - a.y);
    }

    std::pair<double, long long> own_penalty(int piece, const Position &candidate) {
        double weighted = 0;
        long long unweighted = 0;
        for (int other = 0; other < static_cast<int>(positions.size()); ++other) {
            if (other == piece) continue;
            const int penalty = pair_penalty(piece, candidate, other, positions[other]);
            unweighted += penalty;
            weighted += weight(piece, other) * penalty;
        }
        return {weighted, unweighted};
    }

    long long total_penalty() {
        long long total = 0;
        for (int i = 0; i < static_cast<int>(positions.size()); ++i)
            for (int j = i + 1; j < static_cast<int>(positions.size()); ++j)
                total += pair_penalty(i, positions[i], j, positions[j]);
        return total;
    }

    LineResult line_search(int piece, const Position &candidate, int length, int axis,
                           const std::string &mode, bool export_candidates = false) {
        const auto &moving = shape(piece, candidate.orientation);
        const int limit = axis == 0 ? length - moving.width : strip_width - moving.height;
        if (limit < 0) throw std::invalid_argument("The candidate does not fit in the container.");
        ++counters.line_searches;
        counters.integer_candidates += static_cast<std::uint64_t>(limit) + 1;
        struct Term { NfpView view; int shift; int perpendicular; double weight; };
        std::vector<Term> terms;
        Line forbidden;
        for (int other = 0; other < static_cast<int>(positions.size()); ++other) {
            if (other == piece) continue;
            const auto &fixed = positions[other];
            const auto &fixed_shape = shape(other, fixed.orientation);
            if (axis == 0 && (candidate.y + moving.height <= fixed.y || fixed.y + fixed_shape.height <= candidate.y)) continue;
            if (axis == 1 && (candidate.x + moving.width <= fixed.x || fixed.x + fixed_shape.width <= candidate.x)) continue;
            auto view = cache.get(piece_shapes[other][fixed.orientation], piece_shapes[piece][candidate.orientation]);
            const int perpendicular = axis == 0 ? candidate.y - fixed.y : candidate.x - fixed.x;
            const int shift = axis == 0 ? fixed.x : fixed.y;
            bool intersects_domain = false;
            for (const auto interval : view.raw_line(axis, perpendicular)) {
                const int lo = shift + (view.sign == 1 ? interval.lo : -interval.hi);
                const int hi = shift + (view.sign == 1 ? interval.hi : -interval.lo);
                if (hi < 0 || lo > limit) continue;
                forbidden.push_back({std::max(0, lo), std::min(limit, hi)});
                intersects_domain = true;
            }
            if (intersects_domain) terms.push_back({view, shift, perpendicular, weight(piece, other)});
        }
        forbidden = merge_intervals(std::move(forbidden));
        int gap = 0;
        for (const auto interval : forbidden) {
            if (gap < interval.lo) break;
            gap = std::max(gap, interval.hi + 1);
        }
        if (gap <= limit) {
            ++counters.zero_gap_searches;
            return {gap, 0.0, export_candidates ? std::vector<int>{gap} : std::vector<int>{}};
        }
        std::vector<int> candidates;
        if (mode == "full") {
            candidates.resize(static_cast<std::size_t>(limit) + 1);
            std::iota(candidates.begin(), candidates.end(), 0);
        } else {
            candidates = {0, limit};
            auto append = [&](int coordinate) {
                if (coordinate >= 0 && coordinate <= limit) candidates.push_back(coordinate);
            };
            for (const auto &term : terms) {
                for (const auto interval : term.view.raw_line(axis, term.perpendicular)) {
                    append(term.shift + term.view.sign * interval.lo);
                    append(term.shift + term.view.sign * interval.hi);
                }
                for (const int corner : term.view.nfp->corner_projections[axis]) {
                    const int relative = term.view.sign * corner;
                    const bool occupied = axis == 0 ? term.view.penetration(relative, term.perpendicular) > 0
                                                   : term.view.penetration(term.perpendicular, relative) > 0;
                    if (occupied) append(term.shift + relative);
                }
                if (mode == "exact")
                    for (const int breakpoint : term.view.nfp->line_breakpoints(axis, term.view.sign * term.perpendicular))
                        append(term.shift + term.view.sign * breakpoint);
            }
            std::sort(candidates.begin(), candidates.end());
            candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
        }
        double best_value = std::numeric_limits<double>::infinity();
        int best_coordinate = 0;
        for (const int coordinate : candidates) {
            ++counters.evaluated_candidates;
            double value = 0;
            for (const auto &term : terms) {
                const int relative = coordinate - term.shift;
                const int penalty = axis == 0 ? term.view.penetration(relative, term.perpendicular)
                                              : term.view.penetration(term.perpendicular, relative);
                value += term.weight * penalty;
            }
            if (value < best_value - kTolerance) {
                best_value = value;
                best_coordinate = coordinate;
            }
        }
        return {best_coordinate, best_value, export_candidates ? std::move(candidates) : std::vector<int>{}};
    }

    Position neighbor_search(int piece, int orientation, int length) {
        const Position previous = positions[piece];
        const auto &old_shape = shape(piece, previous.orientation);
        const auto &new_shape = shape(piece, orientation);
        Position current{
            std::clamp(previous.x + (old_shape.width - new_shape.width) / 2, 0, length - new_shape.width),
            std::clamp(previous.y + (old_shape.height - new_shape.height) / 2, 0, strip_width - new_shape.height),
            orientation};
        double value = own_penalty(piece, current).first;
        int consecutive_failures = 0;
        for (int step = 0; step < settings.max_neighbor_steps; ++step) {
            const int axis = step % 2;
            const auto outcome = line_search(piece, current, length, axis, settings.corner_mode);
            if (outcome.value < value - kTolerance) {
                (axis == 0 ? current.x : current.y) = outcome.coordinate;
                value = outcome.value;
                consecutive_failures = 0;
            } else ++consecutive_failures;
            if (value <= kTolerance || consecutive_failures == 2) return current;
        }
        ++counters.capped_neighbor_searches;
        return current;
    }

    void construct() {
        std::vector<int> order(positions.size());
        std::iota(order.begin(), order.end(), 0);
        for (int i : order) {
            int orientation = 0;
            while (shape(i, orientation).height > strip_width) ++orientation;
            positions[i].orientation = orientation;
        }
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return shape(a, positions[a].orientation).width > shape(b, positions[b].orientation).width;
        });
        int level_x = 0, level_width = 0, height_used = 0;
        for (int piece : order) {
            auto &position = positions[piece];
            const auto &piece_shape = shape(piece, position.orientation);
            if (height_used + piece_shape.height > strip_width) {
                level_x += level_width; height_used = 0; level_width = 0;
            }
            position.x = level_x;
            position.y = height_used;
            height_used += piece_shape.height;
            level_width = std::max(level_width, piece_shape.width);
        }
        const int container_length = level_x + level_width;
        // All pieces are already feasible, so these jumps always select the
        // bottom/leftmost zero-overlap interval, as in Construct/Compact.
        for (int piece : order) {
            for (int step = 0; step < settings.max_neighbor_steps; ++step) {
                bool moved = false;
                for (int axis = 0; axis < 2; ++axis) {
                    const auto result = line_search(piece, positions[piece], container_length, axis, settings.corner_mode);
                    int &coordinate = axis == 0 ? positions[piece].x : positions[piece].y;
                    if (result.value == 0 && result.coordinate < coordinate) {
                        coordinate = result.coordinate; moved = true;
                    }
                }
                if (!moved) break;
            }
        }
        initial_length = bounding_length();
        initial_positions = positions;
        best_positions = positions;
        best_length = initial_length;
        long long minimum_area = 0;
        int minimum_piece_length = 0;
        for (int piece : order) {
            long long min_area = std::numeric_limits<long long>::max();
            int min_length = std::numeric_limits<int>::max();
            for (int orientation = 0; orientation < static_cast<int>(piece_shapes[piece].size()); ++orientation) {
                const auto &candidate = shape(piece, orientation);
                if (candidate.height <= strip_width) {
                    min_area = std::min(min_area, candidate.area);
                    min_length = std::min(min_length, candidate.width);
                }
            }
            minimum_area += min_area;
            minimum_piece_length = std::max(minimum_piece_length, min_length);
        }
        area_lower_bound = std::max(minimum_piece_length,
            static_cast<int>((minimum_area + strip_width - 1) / strip_width));
    }

    int bounding_length() const {
        int length = 0;
        for (int i = 0; i < static_cast<int>(positions.size()); ++i)
            length = std::max(length, positions[i].x + shape(i, positions[i].orientation).width);
        return length;
    }

    struct LocalResult { std::vector<Position> best; long long penalty; };

    LocalResult coordinate_descent(int length) {
        ++counters.cdh_calls;
        long long current_raw = total_penalty();
        LocalResult best{positions, current_raw};
        if (current_raw == 0) return best;
        std::vector<unsigned char> active(positions.size(), 1);
        const std::size_t visit_limit = static_cast<std::size_t>(settings.max_sweeps) * positions.size();
        for (std::size_t visit = 0; visit < visit_limit; ++visit) {
            std::vector<int> available;
            for (int i = 0; i < static_cast<int>(positions.size()); ++i)
                if (active[i]) available.push_back(i);
            if (available.empty()) return best;
            const int piece = available[std::uniform_int_distribution<std::size_t>(0, available.size() - 1)(random)];
            ++counters.piece_visits;
            std::vector<int> orientations(piece_shapes[piece].size());
            std::iota(orientations.begin(), orientations.end(), 0);
            std::shuffle(orientations.begin(), orientations.end(), random);
            bool improved = false;
            const auto old_penalty = own_penalty(piece, positions[piece]);
            for (int orientation : orientations) {
                const auto &candidate_shape = shape(piece, orientation);
                if (candidate_shape.width > length || candidate_shape.height > strip_width) continue;
                const auto candidate = neighbor_search(piece, orientation, length);
                const auto candidate_penalty = own_penalty(piece, candidate);
                const long long candidate_raw = current_raw + candidate_penalty.second - old_penalty.second;
                if (candidate_raw < best.penalty) {
                    best = {positions, candidate_raw};
                    best.best[piece] = candidate;
                    if (candidate_raw == 0) {
                        positions = best.best;
                        ++counters.accepted_moves;
                        return best;
                    }
                }
                if (candidate_penalty.first < old_penalty.first - kTolerance) {
                    if (settings.fast_local_search) {
                        for (int other = 0; other < static_cast<int>(positions.size()); ++other) {
                            if (other == piece) continue;
                            if (pair_penalty(piece, positions[piece], other, positions[other]) > 0 ||
                                pair_penalty(piece, candidate, other, positions[other]) > 0) active[other] = 1;
                        }
                    } else std::fill(active.begin(), active.end(), 1);
                    positions[piece] = candidate;
                    current_raw = candidate_raw;
                    ++counters.accepted_moves;
                    improved = true;
                    break;
                }
            }
            active[piece] = improved ? 1 : 0;
        }
        ++counters.capped_cdh_calls;
        return best;
    }

    long long guided_local_search(int length) {
        std::fill(alpha.begin(), alpha.end(), 1.0);
        LocalResult best{positions, total_penalty()};
        if (best.penalty == 0) return 0;
        int stagnant = 0;
        for (int iteration = 0; iteration < settings.max_gls && stagnant < settings.k_max; ++iteration) {
            const auto local = coordinate_descent(length);
            if (local.penalty < best.penalty) { best = local; stagnant = 0; }
            else ++stagnant;
            if (best.penalty == 0) { positions = best.best; return 0; }
            std::vector<std::array<int, 3>> overlapping;
            int maximum = 0;
            for (int i = 0; i < static_cast<int>(positions.size()); ++i)
                for (int j = i + 1; j < static_cast<int>(positions.size()); ++j) {
                    const int penalty = pair_penalty(i, positions[i], j, positions[j]);
                    if (penalty > 0) { overlapping.push_back({i,j,penalty}); maximum = std::max(maximum, penalty); }
                }
            if (maximum == 0) { best = {positions, 0}; break; }
            for (const auto &overlap : overlapping) {
                const int i = overlap[0], j = overlap[1];
                double &entry = alpha[static_cast<std::size_t>(i) * positions.size() + j];
                entry += static_cast<double>(overlap[2]) / maximum;
                alpha[static_cast<std::size_t>(j) * positions.size() + i] = entry;
                max_alpha_seen = std::max(max_alpha_seen, entry);
            }
            ++counters.alpha_updates;
        }
        positions = best.best;
        return best.penalty;
    }

    void relocate_protruding(int length) {
        for (int piece = 0; piece < static_cast<int>(positions.size()); ++piece) {
            auto &position = positions[piece];
            const auto &current_shape = shape(piece, position.orientation);
            if (position.x + current_shape.width <= length && position.y + current_shape.height <= strip_width) continue;
            std::vector<int> fitting;
            for (int orientation = 0; orientation < static_cast<int>(piece_shapes[piece].size()); ++orientation) {
                const auto &candidate = shape(piece, orientation);
                if (candidate.width <= length && candidate.height <= strip_width) fitting.push_back(orientation);
            }
            if (fitting.empty()) throw std::logic_error("An area lower bound failed to preserve fitting orientations.");
            if (current_shape.width > length || current_shape.height > strip_width)
                position.orientation = fitting[std::uniform_int_distribution<std::size_t>(0, fitting.size()-1)(random)];
            const auto &piece_shape = shape(piece, position.orientation);
            position.x = std::uniform_int_distribution<int>(0, length-piece_shape.width)(random);
            position.y = std::uniform_int_distribution<int>(0, strip_width-piece_shape.height)(random);
        }
    }

    void run() {
        const auto start = Clock::now();
        construct();
        if (total_penalty() != 0) throw std::logic_error("Construction must return a feasible layout.");
        trace.push_back({0,initial_length,best_length,0,0,0,
            std::chrono::duration<double>(Clock::now()-start).count()});
        if (best_length <= area_lower_bound) return;
        auto shrink = [&]() {
            return std::max(area_lower_bound, std::min(best_length - 1,
                static_cast<int>(std::floor((1.0 - settings.r_dec) * best_length))));
        };
        int length = shrink();
        relocate_protruding(length);
        for (int outer = 1; outer <= settings.max_outer; ++outer) {
            const long long penalty = guided_local_search(length);
            if (penalty == 0) {
                // The bounding length can be less than the trial length.
                // Record that stronger feasible incumbent immediately.
                best_length = std::min(length, bounding_length());
                best_positions = positions;
            }
            trace.push_back({outer,length,best_length,penalty,counters.accepted_moves,counters.alpha_updates,
                std::chrono::duration<double>(Clock::now()-start).count()});
            if (best_length <= area_lower_bound) break;
            if (penalty == 0) {
                length = shrink();
                relocate_protruding(length);
            } else {
                // A minimum one-cell change prevents floor() stagnation at
                // small resolutions. This finite-grid safeguard is explicit.
                length = std::max(length + 1, static_cast<int>(std::floor((1.0 + settings.r_inc) * length)));
                if (length >= best_length) {
                    length = shrink();
                    positions = best_positions;
                    relocate_protruding(length);
                }
            }
        }
        positions = best_positions;
        if (total_penalty() != 0) throw std::logic_error("The feasible incumbent was corrupted.");
    }
};

template <typename T> T setting(const nb::dict &input, const char *name, T fallback) {
    return input.contains(name) ? nb::cast<T>(input[name]) : fallback;
}

Settings parse_settings(const nb::dict &input) {
    Settings output;
    output.max_outer = setting(input, "max_outer", output.max_outer);
    output.max_gls = setting(input, "max_gls", output.max_gls);
    output.max_sweeps = setting(input, "max_sweeps", output.max_sweeps);
    output.max_neighbor_steps = setting(input, "max_neighbor_steps", output.max_neighbor_steps);
    output.k_max = setting(input, "k_max", output.k_max);
    output.r_dec = setting(input, "r_dec", output.r_dec);
    output.r_inc = setting(input, "r_inc", output.r_inc);
    output.corner_mode = setting(input, "corner_mode", output.corner_mode);
    output.fast_local_search = setting(input, "fast_local_search", output.fast_local_search);
    if (output.max_outer < 0 || output.max_gls < 1 || output.max_sweeps < 1 ||
        output.max_neighbor_steps < 2 || output.k_max < 1)
        throw std::invalid_argument("Iteration budgets must be positive (max_outer may be zero).");
    if (!(output.r_dec > 0 && output.r_dec < 1) || !(output.r_inc > 0 && output.r_inc < 1))
        throw std::invalid_argument("r_dec and r_inc must be between zero and one.");
    if (output.corner_mode != "paper" && output.corner_mode != "exact" && output.corner_mode != "full")
        throw std::invalid_argument("corner_mode must be 'paper', 'exact', or 'full'.");
    return output;
}

std::vector<std::array<int, 3>> export_positions(const std::vector<Position> &positions) {
    std::vector<std::array<int, 3>> result;
    for (const auto &position : positions) result.push_back({position.x, position.y, position.orientation});
    return result;
}

nb::dict run_solver(const std::vector<Grid> &masks, const std::vector<std::vector<int>> &piece_shapes,
                    int width, unsigned int seed, const nb::dict &configuration) {
    const auto settings = parse_settings(configuration);
    const auto start = Clock::now();
    std::unique_ptr<Engine> engine;
    {
        nb::gil_scoped_release release;
        engine = std::make_unique<Engine>(masks, piece_shapes, width, seed, settings);
        engine->run();
    }
    nb::dict output;
    output["length"] = engine->best_length;
    output["initial_length"] = engine->initial_length;
    output["positions"] = export_positions(engine->best_positions);
    output["initial_positions"] = export_positions(engine->initial_positions);
    output["elapsed_seconds"] = std::chrono::duration<double>(Clock::now()-start).count();
    nb::list trace;
    for (const auto &row : engine->trace) {
        nb::dict value;
        value["outer"] = row.outer;
        value["length"] = row.length;
        value["best_length"] = row.best_length;
        value["overlap"] = row.overlap;
        value["feasible"] = row.overlap == 0;
        value["accepted_moves"] = row.accepted_moves;
        value["alpha_updates"] = row.alpha_updates;
        value["elapsed_seconds"] = row.elapsed;
        trace.append(value);
    }
    output["trace"] = trace;
    const auto &counts = engine->counters;
    nb::dict diagnostics;
    diagnostics["native_backend"] = "C++ nanobind";
    diagnostics["nfp_builds"] = engine->cache.size();
    diagnostics["nfp_cache_hits"] = engine->cache.hits;
    diagnostics["nfp_queries"] = engine->cache.size() + engine->cache.hits;
    diagnostics["nfp_scanline_intervals"] = engine->cache.interval_count();
    diagnostics["fast_corners"] = engine->cache.corner_count();
    diagnostics["unique_masks"] = masks.size();
    diagnostics["line_searches"] = counts.line_searches;
    diagnostics["integer_candidates"] = counts.integer_candidates;
    diagnostics["evaluated_candidates"] = counts.evaluated_candidates;
    diagnostics["zero_gap_searches"] = counts.zero_gap_searches;
    diagnostics["accepted_moves"] = counts.accepted_moves;
    diagnostics["alpha_updates"] = counts.alpha_updates;
    diagnostics["maximum_alpha"] = engine->max_alpha_seen;
    diagnostics["cdh_calls"] = counts.cdh_calls;
    diagnostics["piece_visits"] = counts.piece_visits;
    diagnostics["capped_cdh_calls"] = counts.capped_cdh_calls;
    diagnostics["capped_neighbor_searches"] = counts.capped_neighbor_searches;
    diagnostics["area_lower_bound_px"] = engine->area_lower_bound;
    diagnostics["final_overlap_penalty"] = engine->total_penalty();
    output["diagnostics"] = diagnostics;
    return output;
}

nb::dict debug_line_search(const std::vector<Grid> &masks,
                           const std::vector<std::array<int,2>> &coordinates,
                           int moving, int length, int width, int axis,
                           const std::string &mode, const std::vector<double> &weights) {
    if (axis != 0 && axis != 1) throw std::invalid_argument("axis must be 0 or 1.");
    if (mode != "paper" && mode != "exact" && mode != "full")
        throw std::invalid_argument("Unknown candidate mode.");
    if (masks.size() != coordinates.size() || moving < 0 || moving >= static_cast<int>(masks.size()))
        throw std::invalid_argument("Masks and positions must match, and moving must be valid.");
    std::vector<std::vector<int>> ids;
    for (int i = 0; i < static_cast<int>(masks.size()); ++i) ids.push_back({i});
    Engine engine(masks, ids, width, 0, Settings{});
    for (int i = 0; i < static_cast<int>(masks.size()); ++i) {
        engine.positions[i] = {coordinates[i][0], coordinates[i][1], 0};
        if (!weights.empty()) {
            if (weights.size() != masks.size() || !std::isfinite(weights[i]) || weights[i] <= 0)
                throw std::invalid_argument("weights must have one finite positive entry per piece.");
            engine.alpha[static_cast<std::size_t>(moving) * masks.size() + i] = weights[i];
            engine.alpha[static_cast<std::size_t>(i) * masks.size() + moving] = weights[i];
        }
    }
    const auto result = engine.line_search(moving, engine.positions[moving], length, axis, mode, true);
    nb::dict output;
    output["coordinate"] = result.coordinate;
    output["value"] = result.value;
    output["candidates"] = result.candidates;
    output["evaluated_candidates"] = engine.counters.evaluated_candidates;
    output["integer_candidates"] = engine.counters.integer_candidates;
    return output;
}
} // namespace

NB_MODULE(_raster, module) {
    module.doc() = "Exact double-scanline NFPs and raster guided coordinate descent.";
    nb::class_<NoFitRaster>(module, "NoFitRaster")
        .def(nb::init<const Grid &,const Grid &>(), "first"_a, "second"_a)
        .def("contains", &NoFitRaster::contains, "x"_a, "y"_a)
        .def("penetration", &NoFitRaster::penetration, "x"_a, "y"_a)
        .def("penetration_depths", &NoFitRaster::penetration_depths, "x"_a, "y"_a)
        .def("scanlines", &NoFitRaster::export_scanlines, "axis"_a)
        .def("corners", [](const NoFitRaster &nfp) { return nfp.corner_points; })
        .def("line_breakpoints", [](const NoFitRaster &nfp, int axis, int perpendicular) {
            return nfp.line_breakpoints(axis, perpendicular);
        }, "axis"_a, "perpendicular"_a);
    module.def("solve", &run_solver, "masks"_a, "piece_shapes"_a, "width"_a,
               "seed"_a=0U, "config"_a=nb::dict());
    module.def("debug_line_search", &debug_line_search,
               "masks"_a, "positions"_a, "moving"_a, "length"_a, "width"_a,
               "axis"_a=0, "mode"_a="exact", "weights"_a=std::vector<double>{});
}

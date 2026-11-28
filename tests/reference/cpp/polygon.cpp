// Continuous irregular strip packing: Umetani et al. (2009), FITS.
// The geometry front end supplies unioned no-fit polygons.  This translation
// unit owns every placement search, directional-depth evaluation and GLS step.
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nb = nanobind;

namespace {
constexpr double EPS = 1e-9;
constexpr double IMPROVE_EPS = 1e-8;
constexpr double INF = std::numeric_limits<double>::infinity();
using Point = std::array<double, 2>;
using Rings = std::vector<std::vector<Point>>;
using Clock = std::chrono::steady_clock;

struct Edge { Point a, b; };
struct Affine { double m, c; double at(double x) const { return m*x+c; } };
struct Segment { double a, b, slope, intercept; };
struct Event { double x, slope_delta, intercept_delta, point_adjustment; };
struct Statistics {
    std::int64_t line_searches = 0, line_events = 0, local_searches = 0;
    std::int64_t neighbor_visits = 0, accepted_moves = 0, gls_calls = 0;
    std::int64_t penalty_evaluations = 0;
    std::int64_t weight_updates = 0, sweep_budget_hits = 0, axis_budget_hits = 0;
    double max_weight = 1.0;
};

void sort_unique(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end(), [](double a, double b) {
        return std::abs(a-b) <= EPS;
    }), values.end());
}

// All exterior and interior rings participate in the even/odd point test.
// Boundary points are excluded: touching is feasible in the paper's model.
class Nfp {
public:
    std::vector<Edge> edges;
    double xmin = INF, xmax = -INF, ymin = INF, ymax = -INF;

    explicit Nfp(const Rings& rings) {
        for (const auto& ring : rings) {
            if (ring.size() < 3) throw std::invalid_argument("NFP rings need three vertices");
            for (std::size_t k=0; k<ring.size(); ++k) {
                const Point a = ring[k], b = ring[(k+1)%ring.size()];
                for (double v : a) if (!std::isfinite(v))
                    throw std::invalid_argument("NFP coordinates must be finite");
                xmin=std::min(xmin,a[0]); xmax=std::max(xmax,a[0]);
                ymin=std::min(ymin,a[1]); ymax=std::max(ymax,a[1]);
                // Even a sub-tolerance edge can be the sole ray crossing at
                // an endpoint ordinate.  Dropping it breaks ring topology and
                // changes parity, so omit only exactly zero-length edges.
                if (a[0]!=b[0] || a[1]!=b[1]) edges.push_back({a,b});
            }
        }
        if (edges.empty()) throw std::invalid_argument("An NFP cannot be empty");
    }

    bool contains(double x, double y) const {
        if (x < xmin-EPS || x > xmax+EPS || y < ymin-EPS || y > ymax+EPS) return false;
        bool inside=false;
        for (const auto& e : edges) {
            const double dx=e.b[0]-e.a[0], dy=e.b[1]-e.a[1];
            const double cross=dx*(y-e.a[1])-dy*(x-e.a[0]);
            if (std::abs(cross) <= EPS*std::max(1.0,std::hypot(dx,dy)) &&
                x >= std::min(e.a[0],e.b[0])-EPS && x <= std::max(e.a[0],e.b[0])+EPS &&
                y >= std::min(e.a[1],e.b[1])-EPS && y <= std::max(e.a[1],e.b[1])+EPS) return false;
            if ((e.a[1]>y) != (e.b[1]>y)) {
                const double hit=e.a[0]+(y-e.a[1])*dx/dy;
                if (hit>x) inside=!inside;
            }
        }
        return inside;
    }

    // Intersections with the entire boundary, including endpoints of an edge
    // collinear with the scan line.  The nearest boundary is the first exit.
    std::vector<double> crossings(int axis, double fixed) const {
        const int other=1-axis;
        std::vector<double> hits;
        hits.reserve(edges.size());
        for (const auto& e : edges) {
            const double den=e.b[other]-e.a[other];
            if (std::abs(den)<=EPS) {
                if (std::abs(e.a[other]-fixed)<=EPS) {
                    hits.push_back(e.a[axis]); hits.push_back(e.b[axis]);
                }
                continue;
            }
            const double t=(fixed-e.a[other])/den;
            if (t>=-EPS && t<=1+EPS)
                hits.push_back(e.a[axis]+std::clamp(t,0.0,1.0)*(e.b[axis]-e.a[axis]));
        }
        sort_unique(hits);
        return hits;
    }

    Point depths(double x, double y) const {
        if (!contains(x,y)) return {0.0,0.0};
        Point out{INF,INF};
        for (int axis=0; axis<2; ++axis) {
            const double p=axis==0 ? x:y, fixed=axis==0 ? y:x;
            for (double hit : crossings(axis,fixed)) out[axis]=std::min(out[axis],std::abs(hit-p));
        }
        return out;
    }

    double penalty(double x, double y) const {
        if (x<=xmin+EPS || x>=xmax-EPS || y<=ymin+EPS || y>=ymax-EPS) return 0.0;
        const Point d=depths(x,y);
        return std::min(d[0],d[1]);
    }

    // Exact piecewise-linear lower envelope along a coordinate line, up to
    // floating-point tolerance.  Vertex projections and baseline crossings
    // keep boundary ordering fixed inside every initial interval.  There the
    // four directional exit distances are affine; their six intersections
    // contain every possible lower-envelope change.
    std::vector<Segment> segments(int axis, double fixed, double lo, double hi) const {
        std::vector<Segment> result;
        const int other=1-axis;
        if (hi-lo<=EPS) return result;
        if ((axis==0 && (fixed<=ymin+EPS || fixed>=ymax-EPS)) ||
            (axis==1 && (fixed<=xmin+EPS || fixed>=xmax-EPS))) return result;
        std::vector<double> cuts{lo,hi};
        auto add=[&](double x) { if (x>lo+EPS && x<hi-EPS) cuts.push_back(x); };
        for (const auto& e : edges) { add(e.a[axis]); add(e.b[axis]); }
        const auto horizontal_hits=crossings(axis,fixed);
        for (double x : horizontal_hits) add(x);
        sort_unique(cuts);
        for (std::size_t k=1; k<cuts.size(); ++k) {
            const double a=cuts[k-1], b=cuts[k], mid=(a+b)*0.5;
            if (b-a<=EPS) continue;
            const double px=axis==0 ? mid:fixed, py=axis==0 ? fixed:mid;
            if (!contains(px,py)) continue;
            double left=-INF, right=INF;
            for (double hit : horizontal_hits) {
                if (hit<mid) left=std::max(left,hit);
                if (hit>mid) right=std::min(right,hit);
            }
            Affine up{0.0,INF}, down{0.0,INF};
            double best_up=INF, best_down=INF;
            for (const auto& e : edges) {
                const double den=e.b[axis]-e.a[axis];
                if (std::abs(den)<=EPS) continue;
                if (mid<std::min(e.a[axis],e.b[axis])-EPS ||
                    mid>std::max(e.a[axis],e.b[axis])+EPS) continue;
                const double slope=(e.b[other]-e.a[other])/den;
                const double intercept=e.a[other]-slope*e.a[axis];
                const double delta=slope*mid+intercept-fixed;
                if (delta>EPS && delta<best_up) {
                    best_up=delta; up={slope,intercept-fixed};
                }
                if (delta<-EPS && -delta<best_down) {
                    best_down=-delta; down={-slope,fixed-intercept};
                }
            }
            if (!std::isfinite(left) || !std::isfinite(right) ||
                !std::isfinite(best_up) || !std::isfinite(best_down)) {
                std::ostringstream message;
                message.precision(17);
                message << "Cannot identify NFP exit edges; axis=" << axis << " fixed=" << fixed
                        << " lo=" << lo << " hi=" << hi << " a=" << a << " b=" << b << " mid=" << mid
                        << " left=" << left << " right=" << right << " up=" << best_up << " down=" << best_down;
                throw std::runtime_error(message.str());
            }
            const std::array<Affine,4> lines{{{1.0,-left},{-1.0,right},up,down}};
            std::vector<double> subcuts{a,b};
            for (std::size_t i=0; i<lines.size(); ++i) for (std::size_t j=i+1; j<lines.size(); ++j) {
                const double den=lines[i].m-lines[j].m;
                if (std::abs(den)<=EPS) continue;
                const double x=(lines[j].c-lines[i].c)/den;
                if (x>a+EPS && x<b-EPS) subcuts.push_back(x);
            }
            sort_unique(subcuts);
            for (std::size_t s=1; s<subcuts.size(); ++s) {
                const double l=subcuts[s-1], r=subcuts[s], m=(l+r)*0.5;
                auto chosen=std::min_element(lines.begin(),lines.end(),[&](const Affine& u,const Affine& v) {
                    return u.at(m)<v.at(m);
                });
                result.push_back({l,r,chosen->m,chosen->c});
            }
        }
        return result;
    }
};

struct Obstacle { const Nfp* nfp; Point offset; double weight; };
struct LineResult { double position, score; };

double line_score(const std::vector<Obstacle>& obstacles, int axis, double fixed, double position,
                  Statistics* statistics=nullptr) {
    double sum=0.0;
    for (const auto& ob : obstacles) {
        if (statistics) ++statistics->penalty_evaluations;
        const double x=(axis==0 ? position:fixed)-ob.offset[0];
        const double y=(axis==0 ? fixed:position)-ob.offset[1];
        sum+=ob.weight*ob.nfp->penalty(x,y);
    }
    return sum;
}

LineResult minimize_line(const std::vector<Obstacle>& obstacles, int axis, double fixed,
                         double lo, double hi, double current, bool leftmost,
                         Statistics* statistics=nullptr) {
    if (axis!=0 && axis!=1) throw std::invalid_argument("axis must be 0 or 1");
    if (lo>hi+EPS) throw std::invalid_argument("Empty feasible interval");
    current=std::clamp(current,lo,hi);
    if (statistics) ++statistics->line_searches;
    if (hi-lo<=EPS) return {lo,line_score(obstacles,axis,fixed,lo,statistics)};
    std::vector<Event> events{{lo,0.0,0.0,0.0},{hi,0.0,0.0,0.0},{current,0.0,0.0,0.0}};
    for (const auto& ob : obstacles) {
        if (ob.weight<=0.0) continue;
        const double shift=ob.offset[axis], relative_fixed=fixed-ob.offset[1-axis];
        std::vector<Event> pair_events;
        for (const auto& s : ob.nfp->segments(axis,relative_fixed,lo-shift,hi-shift)) {
            const double intercept=s.intercept-s.slope*shift;
            pair_events.push_back({s.a+shift,s.slope,intercept,0.0});
            pair_events.push_back({s.b+shift,-s.slope,-intercept,0.0});
        }
        std::sort(pair_events.begin(),pair_events.end(),[](const Event& a,const Event& b) { return a.x<b.x; });
        // In a concave NFP an axis penetration depth may jump at a vertex
        // projection (a newly available short exit).  Sum affine coefficients
        // on OPEN intervals and separately carry the true value at every event.
        // This also handles an isolated tangent exit shorter than either limit.
        double pair_slope=0.0,pair_intercept=0.0;
        std::size_t k=0;
        while (k<pair_events.size()) {
            const double x=pair_events[k].x;
            double ds=0.0,dc=0.0;
            std::size_t j=k;
            while (j<pair_events.size() && std::abs(pair_events[j].x-x)<=EPS) {
                ds+=pair_events[j].slope_delta; dc+=pair_events[j].intercept_delta; ++j;
            }
            pair_slope+=ds; pair_intercept+=dc;
            const double relative_position=x-shift;
            const double px=axis==0 ? relative_position:relative_fixed;
            const double py=axis==0 ? relative_fixed:relative_position;
            const double actual=ob.nfp->penalty(px,py);
            if (statistics) ++statistics->penalty_evaluations;
            const double right_limit=pair_slope*x+pair_intercept;
            events.push_back({x,ob.weight*ds,ob.weight*dc,ob.weight*(actual-right_limit)});
            k=j;
        }
    }
    std::sort(events.begin(),events.end(),[](const Event& a,const Event& b) { return a.x<b.x; });
    if (statistics) statistics->line_events+=static_cast<std::int64_t>(events.size());
    double slope=0.0,intercept=0.0;
    LineResult best{current,line_score(obstacles,axis,fixed,current,statistics)};
    auto consider=[&](double x,double score) {
        score=std::max(0.0,score);
        const double tie=leftmost ? x : std::abs(x-current);
        const double best_tie=leftmost ? best.position : std::abs(best.position-current);
        if (score<best.score-IMPROVE_EPS ||
            (std::abs(score-best.score)<=IMPROVE_EPS && tie<best_tie-EPS)) best={x,score};
    };
    std::size_t k=0;
    while (k<events.size()) {
        const double x=std::clamp(events[k].x,lo,hi);
        double ds=0.0,dc=0.0,point_adjustment=0.0;
        std::size_t j=k;
        while (j<events.size() && std::abs(events[j].x-events[k].x)<=EPS) {
            ds+=events[j].slope_delta; dc+=events[j].intercept_delta;
            point_adjustment+=events[j].point_adjustment; ++j;
        }
        slope+=ds; intercept+=dc;
        consider(x,slope*x+intercept+point_adjustment);
        k=j;
    }
    // Re-evaluate the chosen point with the geometric predicate.  This avoids
    // accepting an increasing move because of accumulated sweep rounding.
    best.score=line_score(obstacles,axis,fixed,best.position,statistics);
    const double old_score=line_score(obstacles,axis,fixed,current,statistics);
    if (best.score>old_score+IMPROVE_EPS) return {current,old_score};
    return best;
}

struct Placement { double x=0.0,y=0.0; int orientation=0; };
struct Config {
    int max_outer=40, max_gls=40, max_sweeps=12, max_axis_passes=40, max_stagnation=200;
    double r_dec=0.02, r_inc=0.005;
};
struct Trace {
    int iteration; double trial_length,best_length,overlap,weighted_overlap,seconds;
    std::int64_t gls_calls,weight_updates; bool feasible;
};
struct RunResult {
    std::vector<Placement> positions,initial_positions;
    std::vector<Trace> trace;
    double length=0,initial_length=0,lower_bound=0,seconds=0;
    Statistics statistics;
};

class Solver {
    double width;
    std::vector<Point> dimensions;
    std::vector<std::vector<int>> choices;
    std::vector<std::vector<Point>> offsets;
    std::vector<Nfp> nfps;
    std::vector<double> areas;
    std::mt19937_64 rng;
    Config cfg;
    mutable Statistics statistics;
    std::size_t n,nshapes;

    int sid(std::size_t i,const Placement& p) const { return choices[i][p.orientation]; }
    Point size(std::size_t i,const Placement& p) const { return dimensions[sid(i,p)]; }
    const Nfp& pair_nfp(std::size_t moving,const Placement& p,std::size_t fixed,const Placement& q) const {
        return nfps[static_cast<std::size_t>(sid(fixed,q))*nshapes+sid(moving,p)];
    }
    double pair_penalty(std::size_t i,const Placement& p,std::size_t j,const Placement& q) const {
        ++statistics.penalty_evaluations;
        return pair_nfp(i,p,j,q).penalty(p.x-q.x,p.y-q.y);
    }
    double total(const std::vector<Placement>& p,const std::vector<double>* weights=nullptr) const {
        double sum=0.0;
        for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j)
            sum+=pair_penalty(i,p[i],j,p[j])*(weights ? (*weights)[i*n+j] : 1.0);
        return sum;
    }
    double local_score(std::size_t k,const Placement& p,const std::vector<Placement>& all,
                       const std::vector<double>* weights=nullptr) const {
        double sum=0.0;
        for (std::size_t j=0;j<n;++j) if (j!=k)
            sum+=pair_penalty(k,p,j,all[j])*(weights ? (*weights)[k*n+j] : 1.0);
        return sum;
    }
    std::vector<Obstacle> obstacles(std::size_t k,const Placement& p,const std::vector<Placement>& all,
                                    const std::vector<double>* weights,const std::vector<bool>* used=nullptr) const {
        std::vector<Obstacle> result;
        result.reserve(n-1);
        for (std::size_t j=0;j<n;++j) if (j!=k && (!used || (*used)[j]))
            result.push_back({&pair_nfp(k,p,j,all[j]),{all[j].x,all[j].y},weights ? (*weights)[k*n+j] : 1.0});
        return result;
    }
    double length(const std::vector<Placement>& p) const {
        double x=0.0;
        for (std::size_t i=0;i<n;++i) x=std::max(x,p[i].x+size(i,p[i])[0]);
        return x;
    }
    void shift_left(std::vector<Placement>& p) const {
        double x=INF;
        for (const auto& q:p) x=std::min(x,q.x);
        if (x>EPS) for (auto& q:p) q.x-=x;
    }
    Placement reorient(std::size_t k,const Placement& p,int orientation,double L) const {
        Placement q=p;
        q.x+=offsets[k][orientation][0]-offsets[k][p.orientation][0];
        q.y+=offsets[k][orientation][1]-offsets[k][p.orientation][1];
        q.orientation=orientation;
        const auto wh=size(k,q);
        q.x=std::clamp(q.x,0.0,std::max(0.0,L-wh[0]));
        q.y=std::clamp(q.y,0.0,std::max(0.0,width-wh[1]));
        return q;
    }
    Placement search_neighbor(std::size_t k,int orientation,const std::vector<Placement>& p,
                              const std::vector<double>& weights,double L) {
        Placement q=reorient(k,p[k],orientation,L);
        const auto wh=size(k,q);
        auto obs=obstacles(k,q,p,&weights);
        double old=line_score(obs,0,q.y,q.x,&statistics);
        if (old<=IMPROVE_EPS) return q;
        for (int pass=0;pass<cfg.max_axis_passes;++pass) {
            const int axis=pass%2;
            const double current=axis==0 ? q.x:q.y, fixed=axis==0 ? q.y:q.x;
            const double hi=axis==0 ? L-wh[0]:width-wh[1];
            const auto step=minimize_line(obs,axis,fixed,0.0,std::max(0.0,hi),current,false,&statistics);
            if (step.score<old-IMPROVE_EPS) {
                if (axis==0) q.x=step.position; else q.y=step.position;
                old=step.score;
                if (old<=IMPROVE_EPS) return q;
            } else if (pass>0) return q;
        }
        ++statistics.axis_budget_hits;
        return q;
    }

    std::vector<Placement> construct() {
        std::vector<Placement> p(n);
        std::vector<std::size_t> order(n);
        std::iota(order.begin(),order.end(),0);
        double L=1.0;
        for (std::size_t i=0;i<n;++i) {
            for (std::size_t o=1;o<choices[i].size();++o)
                if (dimensions[choices[i][o]][0]<size(i,p[i])[0]-EPS) p[i].orientation=static_cast<int>(o);
            L+=size(i,p[i])[0];
        }
        std::stable_sort(order.begin(),order.end(),[&](std::size_t i,std::size_t j) {
            return size(i,p[i])[0]>size(j,p[j])[0];
        });
        std::vector<bool> used(n,false);
        for (std::size_t i:order) {
            const auto wh=size(i,p[i]);
            p[i].x=L-wh[0]; p[i].y=width-wh[1];
            const auto obs=obstacles(i,p[i],p,nullptr,&used);
            // Every step is monotone in x or y; vertices supply the finite set
            // of candidate contacts.  The generous cap is a numerical guard.
            for (int pass=0;pass<1000;++pass) {
                const double oldx=p[i].x,oldy=p[i].y;
                auto a=minimize_line(obs,0,p[i].y,0.0,p[i].x,p[i].x,true,&statistics);
                if (a.score>IMPROVE_EPS) throw std::runtime_error("Construct lost a feasible x position");
                p[i].x=a.position;
                auto b=minimize_line(obs,1,p[i].x,0.0,p[i].y,p[i].y,true,&statistics);
                if (b.score>IMPROVE_EPS) throw std::runtime_error("Construct lost a feasible y position");
                p[i].y=b.position;
                if (std::abs(oldx-p[i].x)+std::abs(oldy-p[i].y)<=EPS) break;
                if (pass==999) throw std::runtime_error("Construct translation guard reached");
            }
            used[i]=true;
        }
        if (total(p)>IMPROVE_EPS) throw std::runtime_error("Construct is not overlap-free");
        shift_left(p);
        return p;
    }

    // First-improvement search with the active-subneighborhood rule in §6.1.
    // The best unweighted candidate is retained even if its weighted score does
    // not permit replacing the current weighted local-search trajectory.
    std::vector<Placement> improve(std::vector<Placement>& p,const std::vector<double>& weights,double L) {
        ++statistics.local_searches;
        std::vector<Placement> best=p;
        double raw=total(p),best_raw=raw;
        std::vector<bool> active(n,true);
        const std::size_t budget=static_cast<std::size_t>(cfg.max_sweeps)*n;
        for (std::size_t visit=0;visit<budget;++visit) {
            std::vector<std::size_t> available;
            for (std::size_t i=0;i<n;++i) if (active[i]) available.push_back(i);
            if (available.empty() || best_raw<=IMPROVE_EPS) return best;
            const std::size_t k=available[std::uniform_int_distribution<std::size_t>(0,available.size()-1)(rng)];
            ++statistics.neighbor_visits;
            std::vector<int> orientations(choices[k].size());
            std::iota(orientations.begin(),orientations.end(),0);
            std::shuffle(orientations.begin(),orientations.end(),rng);
            const double old_weighted=local_score(k,p[k],p,&weights);
            const double old_raw=local_score(k,p[k],p,nullptr);
            bool accepted=false;
            for (int orientation:orientations) {
                if (dimensions[choices[k][orientation]][0]>L+EPS) continue;
                const Placement candidate=search_neighbor(k,orientation,p,weights,L);
                const double candidate_raw=std::max(0.0,raw-old_raw+local_score(k,candidate,p,nullptr));
                if (candidate_raw<best_raw-IMPROVE_EPS) {
                    best=p; best[k]=candidate; best_raw=candidate_raw;
                    if (best_raw<=IMPROVE_EPS) return best;
                }
                const double candidate_weighted=local_score(k,candidate,p,&weights);
                if (candidate_weighted<old_weighted-IMPROVE_EPS) {
                    for (std::size_t j=0;j<n;++j) if (j!=k &&
                        (pair_penalty(k,p[k],j,p[j])>EPS || pair_penalty(k,candidate,j,p[j])>EPS)) active[j]=true;
                    p[k]=candidate; raw=candidate_raw; accepted=true;
                    ++statistics.accepted_moves;
                    break;
                }
            }
            if (!accepted) active[k]=false;
        }
        ++statistics.sweep_budget_hits;
        return best;
    }

    std::vector<Placement> minimize_overlap(std::vector<Placement> current,double L,double& final_weighted) {
        std::vector<double> weights(n*n,1.0);
        std::vector<Placement> best=current;
        double best_raw=total(best);
        int stagnation=0;
        for (int call=0;call<cfg.max_gls && stagnation<cfg.max_stagnation;++call) {
            ++statistics.gls_calls;
            auto candidate=improve(current,weights,L);
            const double candidate_raw=total(candidate);
            if (candidate_raw<best_raw-IMPROVE_EPS) {
                best=std::move(candidate); best_raw=candidate_raw; stagnation=0;
            } else ++stagnation;
            if (best_raw<=IMPROVE_EPS) { final_weighted=0.0; return best; }
            double maximum=0.0;
            std::vector<double> overlaps(n*n,0.0);
            for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j) {
                const double f=pair_penalty(i,current[i],j,current[j]);
                overlaps[i*n+j]=f; maximum=std::max(maximum,f);
            }
            if (maximum<=EPS) { final_weighted=0.0; return current; }
            // Equation (29): w_ij <- w_ij + f_ij / max_kl f_kl.
            for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j) if (overlaps[i*n+j]>EPS) {
                weights[i*n+j]+=overlaps[i*n+j]/maximum;
                weights[j*n+i]=weights[i*n+j];
                statistics.max_weight=std::max(statistics.max_weight,weights[i*n+j]);
            }
            ++statistics.weight_updates;
        }
        final_weighted=total(current,&weights);
        return best;
    }

    void relocate_protruding(std::vector<Placement>& p,double L) {
        for (std::size_t i=0;i<n;++i) {
            auto wh=size(i,p[i]);
            if (p[i].x+wh[0]<=L+EPS) continue;
            if (wh[0]>L+EPS) {
                std::vector<int> available;
                for (std::size_t o=0;o<choices[i].size();++o)
                    if (dimensions[choices[i][o]][0]<=L+EPS) available.push_back(static_cast<int>(o));
                if (available.empty()) throw std::runtime_error("No orientation fits the lower-bound length");
                p[i].orientation=available[std::uniform_int_distribution<std::size_t>(0,available.size()-1)(rng)];
                wh=size(i,p[i]);
            }
            p[i].x=std::uniform_real_distribution<double>(0.0,std::max(0.0,L-wh[0]))(rng);
            p[i].y=std::uniform_real_distribution<double>(0.0,std::max(0.0,width-wh[1]))(rng);
        }
    }

public:
    Solver(double w,const std::vector<Point>& dims,const std::vector<std::vector<int>>& allowed,
           const std::vector<std::vector<Point>>& anchors,const std::vector<Rings>& rings,
           const std::vector<double>& piece_areas,std::uint64_t seed,const Config& config)
        : width(w),dimensions(dims),choices(allowed),offsets(anchors),areas(piece_areas),rng(seed),cfg(config),
          n(allowed.size()),nshapes(dims.size()) {
        if (!std::isfinite(width) || width<=0.0 || n==0 || nshapes==0 || rings.size()!=nshapes*nshapes ||
            areas.size()!=n || offsets.size()!=n) throw std::invalid_argument("Invalid packing model dimensions");
        for (const auto& dim:dimensions) if (dim[0]<=0.0 || dim[1]<=0.0 ||
            !std::isfinite(dim[0]) || !std::isfinite(dim[1])) throw std::invalid_argument("Invalid shape dimensions");
        for (std::size_t i=0;i<n;++i) {
            if (choices[i].empty() || offsets[i].size()!=choices[i].size()) throw std::invalid_argument("Missing orientation");
            for (int shape:choices[i]) if (shape<0 || static_cast<std::size_t>(shape)>=nshapes ||
                dimensions[shape][1]>width+EPS) throw std::invalid_argument("An orientation exceeds the strip width");
        }
        nfps.reserve(rings.size());
        for (const auto& r:rings) nfps.emplace_back(r);
    }

    RunResult run() {
        const auto started=Clock::now();
        RunResult out;
        auto current=construct();
        out.initial_positions=current; out.initial_length=length(current);
        out.positions=current; out.length=out.initial_length;
        out.lower_bound=std::accumulate(areas.begin(),areas.end(),0.0)/width;
        for (std::size_t i=0;i<n;++i) {
            double minimum=INF;
            for (int shape:choices[i]) minimum=std::min(minimum,dimensions[shape][0]);
            out.lower_bound=std::max(out.lower_bound,minimum);
        }
        double L=out.length,overlap=0.0;
        out.trace.push_back({0,L,out.length,0.0,0.0,0.0,0,0,true});
        for (int outer=1;outer<=cfg.max_outer && out.length>out.lower_bound+IMPROVE_EPS;++outer) {
            if (overlap<=IMPROVE_EPS) { shift_left(current); L=length(current); }
            else L*=1.0+cfg.r_inc;
            if (L>=out.length-EPS) {
                L=std::max((1.0-cfg.r_dec)*out.length,out.lower_bound);
                current=out.positions;
                relocate_protruding(current,L);
            }
            overlap=total(current);
            double weighted=overlap;
            const auto calls_before=statistics.gls_calls,updates_before=statistics.weight_updates;
            if (overlap>IMPROVE_EPS) current=minimize_overlap(current,L,weighted);
            overlap=total(current);
            const bool feasible=overlap<=IMPROVE_EPS;
            if (feasible) {
                shift_left(current);
                const double candidate_length=length(current);
                if (candidate_length<out.length-EPS) { out.length=candidate_length; out.positions=current; }
            }
            const double seconds=std::chrono::duration<double>(Clock::now()-started).count();
            out.trace.push_back({outer,L,out.length,overlap,weighted,seconds,
                statistics.gls_calls-calls_before,statistics.weight_updates-updates_before,feasible});
        }
        out.seconds=std::chrono::duration<double>(Clock::now()-started).count();
        out.statistics=statistics;
        return out;
    }
};

Config read_config(const nb::dict& d) {
    Config c;
    auto integer=[&](const char* key,int& value,int minimum) {
        if (d.contains(key)) value=nb::cast<int>(d[key]);
        if (value<minimum) throw std::invalid_argument(std::string(key)+" is below its permitted minimum");
    };
    integer("max_outer",c.max_outer,0); integer("max_gls",c.max_gls,1);
    integer("max_sweeps",c.max_sweeps,1); integer("max_axis_passes",c.max_axis_passes,2);
    integer("max_stagnation",c.max_stagnation,1);
    if (d.contains("r_dec")) c.r_dec=nb::cast<double>(d["r_dec"]);
    if (d.contains("r_inc")) c.r_inc=nb::cast<double>(d["r_inc"]);
    if (!(c.r_dec>0.0 && c.r_dec<1.0 && c.r_inc>0.0 && c.r_inc<1.0))
        throw std::invalid_argument("r_dec and r_inc must lie strictly between zero and one");
    return c;
}

nb::list placements_to_python(const std::vector<Placement>& positions) {
    nb::list out;
    for (const auto& p:positions) out.append(nb::make_tuple(p.x,p.y,p.orientation));
    return out;
}
}  // namespace

NB_MODULE(_polygon,m) {
    m.doc()="Continuous no-fit-polygon FITS / guided local search kernel";
    m.def("directional_depth",[](const Rings& rings,double x,double y) {
        const Nfp nfp(rings);
        const Point d=nfp.depths(x,y);
        return nb::make_tuple(d[0],d[1],std::min(d[0],d[1]));
    },nb::arg("rings"),nb::arg("x"),nb::arg("y"));
    m.def("line_minimum",[](const std::vector<Rings>& rings,const std::vector<Point>& offsets,
                            const std::vector<double>& weights,int axis,double fixed,double lower,
                            double upper,double current) {
        if (rings.size()!=offsets.size() || rings.size()!=weights.size())
            throw std::invalid_argument("NFPs, offsets and weights must have matching lengths");
        for (double w:weights) if (!(w>=0.0) || !std::isfinite(w))
            throw std::invalid_argument("Weights must be finite and nonnegative");
        std::vector<Nfp> nfps; nfps.reserve(rings.size());
        for (const auto& r:rings) nfps.emplace_back(r);
        std::vector<Obstacle> obstacles;
        for (std::size_t i=0;i<nfps.size();++i) obstacles.push_back({&nfps[i],offsets[i],weights[i]});
        const auto best=minimize_line(obstacles,axis,fixed,lower,upper,current,false);
        return nb::make_tuple(best.position,best.score);
    },nb::arg("rings"),nb::arg("offsets"),nb::arg("weights"),nb::arg("axis"),nb::arg("fixed"),
       nb::arg("lower"),nb::arg("upper"),nb::arg("current"));
    m.def("solve",[](double width,const std::vector<Point>& dimensions,
                     const std::vector<std::vector<int>>& choices,
                     const std::vector<std::vector<Point>>& offsets,const std::vector<Rings>& nfps,
                     const std::vector<double>& areas,std::uint64_t seed,const nb::dict& settings) {
        const Config config=read_config(settings);
        Solver solver(width,dimensions,choices,offsets,nfps,areas,seed,config);
        RunResult run;
        { nb::gil_scoped_release release; run=solver.run(); }
        nb::dict out;
        out["length"]=run.length; out["initial_length"]=run.initial_length;
        out["lower_bound"]=run.lower_bound; out["native_seconds"]=run.seconds;
        out["positions"]=placements_to_python(run.positions);
        out["initial_positions"]=placements_to_python(run.initial_positions);
        nb::list trace;
        for (const auto& t:run.trace) {
            nb::dict row;
            row["iteration"]=t.iteration; row["trial_length"]=t.trial_length;
            row["length"]=t.best_length; row["best_length"]=t.best_length;
            row["overlap"]=t.overlap; row["weighted_overlap"]=t.weighted_overlap;
            row["elapsed_seconds"]=t.seconds; row["gls_iterations"]=t.gls_calls;
            row["penalty_updates"]=t.weight_updates; row["feasible"]=t.feasible;
            trace.append(row);
        }
        out["trace"]=trace;
        nb::dict diagnostics;
        const auto& s=run.statistics;
        diagnostics["line_searches"]=s.line_searches; diagnostics["line_events"]=s.line_events;
        diagnostics["local_searches"]=s.local_searches; diagnostics["neighbor_visits"]=s.neighbor_visits;
        diagnostics["penalty_evaluations"]=s.penalty_evaluations;
        diagnostics["accepted_moves"]=s.accepted_moves; diagnostics["gls_calls"]=s.gls_calls;
        diagnostics["weight_updates"]=s.weight_updates; diagnostics["max_weight"]=s.max_weight;
        diagnostics["sweep_budget_hits"]=s.sweep_budget_hits; diagnostics["axis_budget_hits"]=s.axis_budget_hits;
        out["diagnostics"]=diagnostics;
        return out;
    },nb::arg("width"),nb::arg("dimensions"),nb::arg("choices"),nb::arg("offsets"),nb::arg("nfps"),
       nb::arg("areas"),nb::arg("seed"),nb::arg("config"));
}

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

struct Interval { double lo, hi; };
struct Knot { double pose[3][4]; double sag; };
struct Plane { double a,b,c,d; };
struct Slice { double a,b,c,d; };
struct Prism { uint32_t lo, hi; };
static constexpr int row[]={0,1,2,2,0,1,0,1};
static constexpr int sign[]={-1,1,1,-1,1,-1,1,-1};
static constexpr int off[]={1,0,0,1,5,5,0,1};
static constexpr double pad=1e-10;
static constexpr uint32_t unit=1u<<28;

// Given linear bounds x_world >= a*x+c and y_world-1 <= b*x+d,
// split time by the sign of a*d-b*c to enclose the forbidden intervals.
void sweep(Slice l, Slice r, Interval keep, int depth, std::vector<Interval>& holes) {
    const double d0=l.a*l.d-l.b*l.c;
    const double d1=r.a*r.d-r.b*r.c;
    const double dm=(l.a*r.d+r.a*l.d-l.b*r.c-r.b*l.c)*0.5;
    if(std::max({d0,d1,dm})< -pad) return;
    if(std::min({d0,d1,dm})<=pad) {
        if(depth>0) {
            Slice mid{(l.a+r.a)*0.5,(l.b+r.b)*0.5,(l.c+r.c)*0.5,(l.d+r.d)*0.5};
            sweep(l,mid,keep,depth-1,holes);
            sweep(mid,r,keep,depth-1,holes);
            return;
        }
    }
    // Each endpoint of the forbidden interval is linear-fractional and monotone.
    Interval hole{
        std::max(keep.lo,std::min(-l.d/l.b,-r.d/r.b)-pad),
        std::min(keep.hi,std::max(-l.c/l.a,-r.c/r.a)+pad)
    };
    if(hole.lo>=hole.hi) return;
    if(!holes.empty() && hole.lo<=holes.back().hi && hole.hi>=holes.back().lo) {
        holes.back().lo=std::min(holes.back().lo,hole.lo);
        holes.back().hi=std::max(holes.back().hi,hole.hi);
    } else holes.push_back(hole);
}

struct Segment {
    std::array<Plane,6> outer[2];
    Plane x[2],y[2];
};

std::vector<Segment> make_segments(const std::vector<Knot>& knots, double hy, double hz) {
    std::vector<Segment> segments;
    for(size_t k=0;k+1<knots.size();++k) {
        auto &s=segments.emplace_back();
        for(int e=0;e<2;++e) {
            const auto plane=[&](int w){
                auto &p=knots[k+e].pose[row[w]];
                const double b=sign[w]*p[1], c=sign[w]*p[2];
                const double margin=std::abs(b)*hy+std::abs(c)*hz+knots[k].sag+2*pad;
                return Plane{sign[w]*p[0],b,c,sign[w]*p[3]+off[w]-margin};
            };
            for(int w=0;w<6;++w) s.outer[e][w]=plane(w);
            s.x[e]=plane(6);
            s.y[e]=plane(7);
            // Use positive slopes for x_world and y_world-1.
            s.y[e].a=-s.y[e].a; s.y[e].b=-s.y[e].b;
            s.y[e].c=-s.y[e].c; s.y[e].d=-s.y[e].d;
            const double new_x=std::max(1e-12,s.x[e].a), new_y=std::max(1e-12,s.y[e].a);
            s.y[e].d+=4*(new_y-s.y[e].a);
            s.x[e].a=new_x; s.y[e].a=new_y;
        }
    }
    return segments;
}

void enclose_column(const std::vector<Segment>& segments, double y, double z,
                    std::vector<Interval>& holes, std::vector<Prism>& prisms,
                    const std::vector<Plane>* filtered_outer=nullptr, Interval keep={-4,0}) {
    const auto cut=[&](Plane p){
        const double b=p.b*y+p.c*z+p.d;
        if(std::abs(p.a)<1e-14) return b>=0;
        const double x=-b/p.a;
        if(p.a>0) keep.lo=std::max(keep.lo,x+pad);
        else keep.hi=std::min(keep.hi,x-pad);
        return keep.lo<keep.hi;
    };
    bool okay=true;
    if (filtered_outer) {
        for (Plane plane : *filtered_outer) if (!cut(plane)) { okay=false; break; }
    } else {
        for(const auto& s:segments) {
            for(int e=0;e<2 && okay;++e)
                for(int w=0;w<6 && okay;++w) okay=cut(s.outer[e][w]);
            if(!okay) break;
        }
    }
    if(okay) {
        holes.clear();
        for(const auto& s:segments) {
            const auto project=[&](int e) {
                const Plane p=s.x[e],q=s.y[e];
                return Slice{p.a,q.a,p.b*y+p.c*z+p.d,q.b*y+q.c*z+q.d};
            };
            sweep(project(0),project(1),keep,6,holes);
        }
        std::sort(holes.begin(),holes.end(),[](Interval l,Interval r){return l.lo<r.lo;});
        const auto append=[&](double l,double h) {
            if(l>=h) return;
            const double a=(l+4)*unit,b=(h+4)*unit;
            uint32_t lo=std::ceil(a);
            uint32_t hi=std::floor(b);
            if(hi<=lo) return;
            prisms.push_back({lo,hi});
        };
        double l=keep.lo;
        for(auto h:holes) {
            append(l,h.lo);
            l=std::max(l,h.hi);
        }
        append(l,keep.hi);
    }
}

// Filter constraints that cannot cut any center in a tile. The guard is
// larger than the longitudinal rounding cushion and the arithmetic noise.
struct Tile {
    Interval extent{-4,0};
    std::vector<Plane> outer;
    std::vector<Segment> corner;
};

Tile tile_constraints(const std::vector<Segment>& segments, double y, double z,
                      double hy, double hz) {
    constexpr double guard = 1e-8;
    const auto bounds=[&](Plane p) {
        const double mid = p.b*y+p.c*z+p.d;
        const double span = std::abs(p.b)*hy+std::abs(p.c)*hz;
        return Interval{mid-span-guard, mid+span+guard};
    };
    Interval possible{-4,0};
    for (const auto& s : segments) for (int e=0; e<2; ++e) for (Plane p : s.outer[e]) {
        const double best = bounds(p).hi;
        if (p.a>1e-14) possible.lo=std::max(possible.lo,-best/p.a-guard);
        if (p.a< -1e-14) possible.hi=std::min(possible.hi,-best/p.a+guard);
    }
    Tile tile;
    if (possible.lo>possible.hi) {
        // Leave the regular cutter responsible for rejecting the column.
        for (const auto& s : segments) for (int e=0; e<2; ++e)
            tile.outer.insert(tile.outer.end(),s.outer[e].begin(),s.outer[e].end());
        tile.corner=segments;
        return tile;
    }
    tile.extent=possible;
    for (const auto& s : segments) {
        for (int e=0; e<2; ++e) for (Plane p : s.outer[e]) {
            const double edge = p.a>=0 ? possible.lo : possible.hi;
            if (p.a*edge+bounds(p).lo<=guard) tile.outer.push_back(p);
        }
        const auto left_x=bounds(s.x[0]), right_x=bounds(s.x[1]);
        const auto left_y=bounds(s.y[0]), right_y=bounds(s.y[1]);
        if (left_x.lo+s.x[0].a*possible.lo>guard && right_x.lo+s.x[1].a*possible.lo>guard)
            continue;
        if (left_y.hi+s.y[0].a*possible.hi< -guard && right_y.hi+s.y[1].a*possible.hi< -guard)
            continue;
        // An upper bound for all three Bernstein coefficients over the tile.
        if (s.x[0].a*left_y.hi-s.y[0].a*left_x.lo< -guard &&
            s.x[1].a*right_y.hi-s.y[1].a*right_x.lo< -guard &&
            (s.x[0].a*right_y.hi+s.x[1].a*left_y.hi
             -s.y[0].a*right_x.lo-s.y[1].a*left_x.lo)/2< -guard) continue;
        tile.corner.push_back(s);
    }
    return tile;
}

// Follow face contacts from the interior outwards. Each retained interval
// either overlaps an existing prism or has a chain of face contacts to one.
void run_strips(const std::vector<Knot>& knots, const std::vector<Knot>& finer, int n) {
    constexpr int sub = 32;
    constexpr int threads = 8;
    const double cell = 1./n;
    const auto regular = make_segments(knots, cell/2, cell/2);
    const auto thin_y = make_segments(finer, cell/(2*sub), cell/2);
    const auto thin_z = make_segments(finer, cell/2, cell/(2*sub));
    std::array<uint64_t,threads> lengths{}, counts{};
    std::vector<std::thread> pool;
    for (int worker=0; worker<threads; ++worker) pool.emplace_back([&,worker]{
        std::vector<Interval> holes;
        std::vector<Prism> neighbors, additions;
        for (bool along_y : {true, false}) {
            const auto& thin = along_y ? thin_y : thin_z;
            for (bool upper : {false, true}) {
                const double interior_center = upper ? 1-1.5*cell : 1.5*cell;
                for (int j=worker+1; j<n-1; j+=threads) {
                    const double transverse = (j+.5)*cell;
                    neighbors.clear();
                    enclose_column(regular, along_y ? interior_center : transverse,
                                   along_y ? transverse : interior_center, holes, neighbors);
                    for (int k=sub-1; k>=0 && !neighbors.empty(); --k) {
                        additions.clear();
                        const double distance = (k+.5)*cell/sub;
                        const double center = upper ? 1-distance : distance;
                        enclose_column(thin, along_y ? center : transverse,
                                       along_y ? transverse : center, holes, additions);
                        additions.erase(std::remove_if(additions.begin(), additions.end(),
                            [&](Prism candidate) {
                                return std::none_of(neighbors.begin(), neighbors.end(), [&](Prism adjacent) {
                                    return std::max(candidate.lo,adjacent.lo)
                                           <= std::min(candidate.hi,adjacent.hi);
                                });
                            }), additions.end());
                        for (Prism prism : additions) {
                            lengths[worker] += prism.hi-prism.lo;
                            ++counts[worker];
                        }
                        neighbors.swap(additions);
                    }
                }
            }
        }
    });
    for (auto& worker : pool) worker.join();
    const uint64_t length = std::accumulate(lengths.begin(),lengths.end(),uint64_t{0});
    const uint64_t count = std::accumulate(counts.begin(),counts.end(),uint64_t{0});
    const uint64_t denominator = uint64_t(sub)*n*n*unit;
    std::cout << "STRIPS " << length << "/" << denominator
              << " (" << count << " attached prisms)" << std::endl;
}

void run_refinement(const std::vector<Knot>& knots, int n) {
    constexpr int threads = 8;
    const double cell = 1./n;
    const auto regular = make_segments(knots, cell/2, cell/2);
    const auto finer = make_segments(knots, cell/4, cell/4);
    // Refine a band of interior rows. The original prisms remain in the body.
    std::array<uint64_t,threads> lengths{}, counts{};
    std::vector<std::thread> pool;
    for (int worker=0; worker<threads; ++worker) pool.emplace_back([&,worker]{
        std::vector<Interval> holes;
        std::vector<Prism> parent, children;
        constexpr int block=32;
        for (int first=n/2+worker*block; first<n/2+n/8; first+=threads*block) {
            const int last=std::min(first+block,n/2+n/8);
            for (int left=1; left<n-1; left+=block) {
                const int right=std::min(left+block,n-1);
                const double yc=(first+last)*cell/2, zc=(left+right)*cell/2;
                const auto coarse_tile=tile_constraints(regular,yc,zc,
                    (last-first-1)*cell/2,(right-left-1)*cell/2);
                const auto fine_tile=tile_constraints(finer,yc,zc,
                    (last-first-.5)*cell/2,(right-left-.5)*cell/2);
                for (int i=first; i<last; ++i) for (int j=left; j<right; ++j) {
                    parent.clear();
                    enclose_column(coarse_tile.corner,(i+.5)*cell,(j+.5)*cell,
                                   holes,parent,&coarse_tile.outer,coarse_tile.extent);
                    if (parent.empty()) continue;
                    for (double y : {.25,.75}) for (double z : {.25,.75}) {
                        children.clear();
                        enclose_column(fine_tile.corner,(i+y)*cell,(j+z)*cell,
                                       holes,children,&fine_tile.outer,fine_tile.extent);
                        for (Prism child : children) {
                            uint64_t uncovered = child.hi-child.lo;
                            bool attached = false;
                            for (Prism base : parent) {
                                const auto lo = std::max(base.lo,child.lo);
                                const auto hi = std::min(base.hi,child.hi);
                                if (lo<=hi) {
                                    attached = true;
                                    uncovered -= hi-lo;
                                }
                            }
                            if (attached && uncovered>0) {
                                lengths[worker] += uncovered;
                                ++counts[worker];
                            }
                        }
                    }
                }
            }
        }
    });
    for (auto& worker : pool) worker.join();
    const uint64_t length = std::accumulate(lengths.begin(),lengths.end(),uint64_t{0});
    const uint64_t count = std::accumulate(counts.begin(),counts.end(),uint64_t{0});
    const uint64_t denominator = uint64_t(4)*n*n*unit;
    std::cout << "REFINEMENT " << length << "/" << denominator
              << " (" << count << " extending prisms)" << std::endl;
}

void run(const std::vector<Knot>& knots,int n,const std::array<double,3>& anchor) {
    const auto segments = make_segments(knots, 1./(2*n), 1./(2*n));
    constexpr int threads=8;
    std::vector<uint64_t> counts(threads);
    std::vector<std::vector<Prism>> rows(n);
    std::vector<std::vector<uint32_t>> offsets(n);
    std::vector<std::thread> pool;
    constexpr int block=32;
    for(int worker=0;worker<threads;++worker) pool.emplace_back([&,worker]{
        std::vector<Interval> holes;
        holes.reserve(segments.size());
        for(int first=worker*block;first<n;first+=threads*block) {
            const int last=std::min(first+block,n);
            std::vector<Tile> tiles;
            for(int j=0;j<n;j+=block) {
                const int end=std::min(j+block,n);
                tiles.push_back(tile_constraints(segments,(first+last)/(2.*n),(j+end)/(2.*n),
                                                 (last-first-1)/(2.*n),(end-j-1)/(2.*n)));
            }
            for(int i=first;i<last;++i) {
                offsets[i].push_back(0);
                for(int j=0;j<n;++j) {
                    const auto& tile=tiles[j/block];
                    const auto start=rows[i].size();
                    enclose_column(tile.corner,(i+.5)/n,(j+.5)/n,holes,rows[i],&tile.outer,tile.extent);
                    for(size_t k=start;k<rows[i].size();++k)
                        counts[worker]+=rows[i][k].hi-rows[i][k].lo;
                    offsets[i].push_back(rows[i].size());
                }
            }
        }
    });
    for(auto &thread:pool) thread.join();
    uint64_t total=0;
    for(auto count:counts) total+=count;
    const uint64_t denom=uint64_t(n)*n*unit;
    std::cout<<std::fixed<<std::setprecision(12)
             <<"LOWER "<<double(total)/denom<<" = "<<total<<"/"<<denom<<std::endl;
    // A prism is connected to its face neighbor exactly when their x intervals overlap.
    std::vector<uint32_t> start(n+1);
    for(int i=0;i<n;++i) start[i+1]=start[i]+rows[i].size();
    std::vector<uint32_t> parent(start[n]);
    for(uint32_t i=0;i<parent.size();++i) parent[i]=i;
    const auto find=[&](uint32_t i) {
        while(parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
        return i;
    };
    const auto join=[&](int i,int j,int k,int l){
        uint32_t p=offsets[i][j], q=offsets[k][l];
        while(p<offsets[i][j+1] && q<offsets[k][l+1]) {
            auto a=rows[i][p],b=rows[k][q];
            if(std::max(a.lo,b.lo)<=std::min(a.hi,b.hi)) {
                uint32_t u=find(start[i]+p),v=find(start[k]+q);
                parent[std::max(u,v)]=std::min(u,v);
            }
            if(a.hi<b.hi) ++p; else ++q;
        }
    };
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
        if(i) join(i,j,i-1,j);
        if(j) join(i,j,i,j-1);
    }
    // Use the witness bridge's endpoint to choose the component.
    const int i=static_cast<int>(anchor[1]*n), j=static_cast<int>(anchor[2]*n);
    const double ax=(anchor[0]+4)*unit;
    uint32_t root=start[n];
    for(uint32_t p=offsets[i][j];p<offsets[i][j+1];++p) {
        if(rows[i][p].lo<ax && ax<rows[i][p].hi) root=find(start[i]+p);
    }
    if(root==start[n]) {
        std::cerr<<"The witness bridge does not meet the certified component.\n";
        std::exit(2);
    }
    uint64_t connected=0,prisms=0;
    for(int i=0;i<n;++i) for(uint32_t p=0;p<rows[i].size();++p) {
        if(find(start[i]+p)!=root) continue;
        connected+=rows[i][p].hi-rows[i][p].lo;
        ++prisms;
    }
    std::cout<<"CONNECTED "<<double(connected)/denom<<" = "<<connected<<"/"<<denom
             <<"  ("<<prisms<<" of "<<start[n]<<" prisms)"<<std::endl;
}
bool read_knots(std::istream& in, std::vector<Knot>& knots) {
    int count;
    if (!(in>>count) || count<2) return false;
    knots.resize(count);
    for (auto& knot : knots) {
        for (auto& row : knot.pose)
            for (double& a : row)
                if (!(in>>a) || !std::isfinite(a)) return false;
        if (!(in>>knot.sag) || !std::isfinite(knot.sag) || knot.sag<0) return false;
    }
    return true;
}
// Intersect an interval with a strict affine half-line, leaving a small
// buffer on the safe side before treating a point as excluded.
void require_negative(Interval& cut, double slope, double constant) {
    if (std::abs(slope)<1e-14) {
        if (constant+4*std::abs(slope)>=0) cut={1,0};
    } else {
        const double root=-constant/slope;
        if (slope>0) cut.hi=std::min(cut.hi,root-1e-10);
        else cut.lo=std::max(cut.lo,root+1e-10);
    }
}
void run_fixed_upper(const std::vector<Knot>& knots, int n) {
    constexpr int threads=8;
    std::array<uint64_t,threads> sums{};
    std::vector<std::thread> pool;
    for (int w=0;w<threads;++w) pool.emplace_back([&,w]{
        std::vector<Interval> excluded;
        for (int i=w;i<n;i+=threads) for (int j=0;j<n;++j) {
            const double y=(i+.5)/n,z=(j+.5)/n;
            const auto mid=[&](const double* a) { return a[1]*y+a[2]*z+a[3]; };
            const auto spread=[&](const double* a) {
                return (std::abs(a[1])+std::abs(a[2]))/(2*n)+1e-9;
            };
            Interval keep{-4,0};
            for (const auto& k:knots) {
                for (int axis=0;axis<3;++axis) {
                    const auto a=k.pose[axis];
                    const double min=axis==0 ? -5 : 0;
                    const double max=axis==1 ? 5 : 1;
                    const auto clip=[&](double slope,double bias) {
                        if (std::abs(slope)<1e-14) {
                            if (bias+4*std::abs(slope)<0) keep={1,0};
                        } else if (slope>0) keep.lo=std::max(keep.lo,-bias/slope-1e-10);
                        else keep.hi=std::min(keep.hi,-bias/slope+1e-10);
                    };
                    clip(a[0],mid(a)+spread(a)-min);
                    clip(-a[0],max-mid(a)+spread(a));
                }
                if (keep.lo>=keep.hi) break;
            }
            if (keep.lo>=keep.hi) continue;
            excluded.clear();
            for (const auto& k:knots) {
                Interval cut=keep;
                const auto a=k.pose[0], b=k.pose[1];
                require_negative(cut,a[0],mid(a)+spread(a));
                require_negative(cut,-b[0],1-mid(b)+spread(b));
                if (cut.lo<cut.hi) excluded.push_back(cut);
            }
            std::sort(excluded.begin(),excluded.end(),[](Interval a,Interval b){return a.lo<b.lo;});
            double low=keep.lo;
            const auto append=[&](double high) {
                if (low<high)
                    sums[w] += std::ceil((high+4)*unit)-std::floor((low+4)*unit);
            };
            for (Interval cut:excluded) {
                append(cut.lo);
                low=std::max(low,cut.hi);
            }
            append(keep.hi);
        }
    });
    for (auto& thread:pool) thread.join();
    const uint64_t length=std::accumulate(sums.begin(),sums.end(),uint64_t{0});
    const uint64_t denom=uint64_t(n)*n*unit;
    std::cout << "FIXED UPPER " << length << '/' << denom << " = "
              << std::setprecision(14) << double(length)/denom << '\n';
}

int main(int argc,char**argv) {
    if(argc!=6 && argc!=7) return 2;
    const int n=std::stoi(argv[1]);
    if(n<2 || n>32768 || (n&(n-1))) return 2;
    std::ifstream in(argv[2]);
    std::vector<Knot> knots;
    if (!read_knots(in, knots)) return 2;
    std::array<double,3> anchor{std::stod(argv[3]),std::stod(argv[4]),std::stod(argv[5])};
    if(!(anchor[0]>-4 && anchor[0]<0 && anchor[1]>0 && anchor[1]<1 && anchor[2]>0 && anchor[2]<1))
        return 2;
    if (argc==7) {
        const std::string mode(argv[6]);
        if (mode=="--fixed-upper") {
            run_fixed_upper(knots,n);
            return 0;
        }
        if (mode=="--refinement" && n>=128) {
            run_refinement(knots,n);
            return 0;
        }
        if (mode!="--strips" || n<4) return 2;
        std::vector<Knot> finer;
        if (!read_knots(in, finer)) return 2;
        run_strips(knots,finer,n);
    } else {
        run(knots,n,anchor);
    }
}

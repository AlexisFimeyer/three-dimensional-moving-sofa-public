#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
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
                    std::vector<Interval>& holes, std::vector<Prism>& prisms) {
    Interval keep{-4,0};
    const auto cut=[&](Plane p){
        const double b=p.b*y+p.c*z+p.d;
        if(std::abs(p.a)<1e-14) return b>=0;
        const double x=-b/p.a;
        if(p.a>0) keep.lo=std::max(keep.lo,x+pad);
        else keep.hi=std::min(keep.hi,x-pad);
        return keep.lo<keep.hi;
    };
    bool okay=true;
    for(const auto& s:segments) {
        for(int e=0;e<2 && okay;++e)
            for(int w=0;w<6 && okay;++w) okay=cut(s.outer[e][w]);
        if(!okay) break;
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

void run_strips(const std::vector<Knot>& knots, const std::vector<Knot>& finer, int n) {
    // The regular grid admits no column touching a transverse wall, because the
    // wall checks require a positive margin. Subdivide each outer-row cell into
    // sub sub-cells in the wall-normal direction and enclose each of them with
    // the finer (twelve-division) segments. The sub-cells closest to the wall
    // fail the margin check and contribute nothing; the others recover material.
    constexpr int sub = 32;
    const double cell = 1./n;
    const auto regular = make_segments(knots, cell/2, cell/2);
    std::vector<Interval> holes;
    holes.reserve(regular.size());
    std::vector<Prism> neighbors, additions;
    uint64_t length = 0, count = 0;
    for (bool along_y : {true, false}) {
        const auto thin = make_segments(finer, along_y ? cell/(2*sub) : cell/2,
                                               along_y ? cell/2 : cell/(2*sub));
        for (bool upper : {false, true}) {
            const double near_center = upper ? 1-1.5*cell : 1.5*cell;
            for (int j=1; j<n-1; ++j) {
                const double transverse = (j+.5)*cell;
                neighbors.clear();
                enclose_column(regular, along_y ? near_center : transverse,
                                         along_y ? transverse : near_center, holes, neighbors);
                for (int k=0; k<sub; ++k) {
                    additions.clear();
                    const double near = (k+0.5)*cell/sub;
                    const double far_center = upper ? 1-near : near;
                    enclose_column(thin, along_y ? far_center : transverse,
                                      along_y ? transverse : far_center, holes, additions);
                    for (const auto& a : additions) {
                        const auto attached = std::any_of(neighbors.begin(), neighbors.end(),
                            [&](Prism b) { return std::max(a.lo,b.lo)<=std::min(a.hi,b.hi); });
                        if (attached) {
                            length += a.hi-a.lo;
                            ++count;
                        }
                    }
                }
            }
        }
    }
    // Each attached prism has transverse area 1/(sub*n^2) and longitudinal
    // length (hi-lo)/2^28, so the volume is length/(sub*n^2*2^28).
    const uint64_t numerator = length;
    const uint64_t denominator = uint64_t(sub)*uint64_t(n)*n*unit;
    std::cout << "STRIPS " << numerator << "/" << denominator
              << " (" << count << " attached prisms)" << std::endl;
}

void run(const std::vector<Knot>& knots,int n,const std::array<double,3>& anchor) {
    const auto segments = make_segments(knots, 1./(2*n), 1./(2*n));
    constexpr int threads=8;
    std::vector<uint64_t> counts(threads);
    std::vector<std::vector<Prism>> rows(n);
    std::vector<std::vector<uint32_t>> offsets(n);
    std::vector<std::thread> pool;
    for(int worker=0;worker<threads;++worker) pool.emplace_back([&,worker]{
        std::vector<Interval> holes;
        holes.reserve(segments.size());
        for(int i=worker;i<n;i+=threads) {
            offsets[i].push_back(0);
            for(int j=0;j<n;++j) {
                const double y=(i+.5)/n,z=(j+.5)/n;
                const auto start = rows[i].size();
                enclose_column(segments, y, z, holes, rows[i]);
                for (size_t k=start; k<rows[i].size(); ++k)
                    counts[worker] += rows[i][k].hi-rows[i][k].lo;
                offsets[i].push_back(rows[i].size());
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
        if (std::string(argv[6])!="--strips" || n<4) return 2;
        std::vector<Knot> finer;
        if (!read_knots(in, finer)) return 2;
        run_strips(knots,finer,n);
    } else {
        run(knots,n,anchor);
    }
}

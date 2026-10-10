#include "tdd.hpp"
#include "../../src/geom/coupled_alpha_2d.hpp"
#include "../../src/geom/cech_complex.hpp"
#include "../../src/geom/alpha_complex.hpp"
#include <array>
#include <map>
#include <numeric>
#include <set>

namespace {
using Cloud = std::vector<std::array<double,2>>;
using Complex = std::map<unsigned,double>;
std::vector<double> flat(const Cloud& p) {
  std::vector<double> v;
  for (auto a:p) { v.push_back(a[0]); v.push_back(a[1]); }
  return v;
}
unsigned mask(const std::vector<int>& v) {
  unsigned m=0; for (int i:v) m |= 1u<<i; return m;
}
template<class Range> Complex as_complex(const Range& r) {
  Complex c; for (auto& s:r) c[mask(s.vertices)]=s.filtration; return c;
}
Complex coupled(const Cloud& p,const std::vector<int>& colors,int d=2,double cap=INFINITY) {
  return as_complex(tdageom::coupled_alpha_complex_2d(flat(p),colors,cap,d));
}
Complex cech(const Cloud& p) {
  auto c=as_complex(tdageom::cech_complex(flat(p),2,100,2));
  for (auto& s:c) s.second *= s.second;
  return c;
}
Complex below(const Complex& c,double t) {
  Complex r; for (auto s:c) if(s.second<=t) r.insert(s); return r;
}
Complex restrict_to(const Complex& c,unsigned labels) {
  Complex r; for(auto s:c) if((s.first & labels)==s.first) r.insert(s); return r;
}
Complex relabel(const Complex& c,const std::vector<int>& labels) {
  Complex r;
  for (auto s:c) { unsigned m=0;
    for (unsigned i=0;i<labels.size();++i) if(s.first&(1u<<i)) m|=1u<<labels[i];
    r[m]=s.second;
  }
  return r;
}
void same(const Complex& a,const Complex& b,double tol=1e-9) {
  CHECK(a.size()==b.size());
  for(auto s:a) { auto it=b.find(s.first); CHECK(it!=b.end());
    if(it!=b.end()) CHECK_CLOSE(s.second,it->second,tol*(1+std::abs(s.second)));
  }
}
void closed(const Complex& c) {
  for(auto s:c) if(__builtin_popcount(s.first)>1) {
    for(unsigned bit=1;bit;bit<<=1) if(s.first&bit) {
      auto f=c.find(s.first^bit); CHECK(f!=c.end());
      if(f!=c.end()) CHECK(f->second<=s.second);
    }
  }
}

// Independent feasibility oracle: intersect equal-radius DISKS and raw
// nearest-site inequalities at a supplied radius. Enumerate arrangement
// vertices (circle/circle, circle/line, line/line), not minimax active-set
// optima. No production geometry helper or normalized cell predicate used.
struct Line { double a,b,c; };
double d2(std::array<double,2> p,std::array<double,2> q) {
  return (p[0]-q[0])*(p[0]-q[0])+(p[1]-q[1])*(p[1]-q[1]);
}
bool disk_feasible(const Cloud& p,const std::vector<int>& colors,unsigned selected,double r2) {
  std::vector<int> ids;
  std::vector<Line> lines;
  for(unsigned i=0;i<p.size();++i) if(selected&(1u<<i)) {
    ids.push_back(int(i));
    for(unsigned j=0;j<p.size();++j) if(colors[i]==colors[j] && p[i]!=p[j]) {
      lines.push_back({p[j][0]-p[i][0],p[j][1]-p[i][1],
        (p[j][0]*p[j][0]+p[j][1]*p[j][1]-p[i][0]*p[i][0]-p[i][1]*p[i][1])/2});
    }
  }
  const auto valid=[&](std::array<double,2> x) {
    if(!std::isfinite(x[0]) || !std::isfinite(x[1])) return false;
    for(int i:ids) {
      const double own=d2(x,p[std::size_t(i)]);
      if(own>r2+1e-11*(1+r2)) return false;
      for(unsigned j=0;j<p.size();++j) if(colors[std::size_t(i)]==colors[j])
        if(own>d2(x,p[j])+1e-11*(1+own)) return false;
    }
    return true;
  };
  for(int i:ids) if(valid(p[std::size_t(i)])) return true;
  for(unsigned i=0;i<ids.size();++i) for(unsigned j=i+1;j<ids.size();++j) {
    auto a=p[std::size_t(ids[i])],b=p[std::size_t(ids[j])];
    const double dd=d2(a,b); if(dd==0) continue;
    const double h2=r2-dd/4; if(h2 < -1e-12) continue;
    const double h=std::sqrt(std::max(0.0,h2)/dd);
    std::array<double,2> m{(a[0]+b[0])/2,(a[1]+b[1])/2};
    if(valid({m[0]+h*(b[1]-a[1]),m[1]-h*(b[0]-a[0])}) ||
       valid({m[0]-h*(b[1]-a[1]),m[1]+h*(b[0]-a[0])})) return true;
  }
  for(auto l:lines) {
    const double norm2=l.a*l.a+l.b*l.b;
    for(int i:ids) {
      auto a=p[std::size_t(i)];
      const double signed_d=(l.a*a[0]+l.b*a[1]-l.c)/norm2;
      std::array<double,2> foot{a[0]-signed_d*l.a,a[1]-signed_d*l.b};
      const double h2=r2-signed_d*signed_d*norm2;
      if(h2 < -1e-12) continue;
      const double h=std::sqrt(std::max(0.0,h2)/norm2);
      if(valid({foot[0]+h*l.b,foot[1]-h*l.a}) ||
         valid({foot[0]-h*l.b,foot[1]+h*l.a})) return true;
    }
  }
  for(unsigned i=0;i<lines.size();++i) for(unsigned j=i+1;j<lines.size();++j) {
    auto a=lines[i],b=lines[j]; const double det=a.a*b.b-a.b*b.a;
    if(det!=0 && valid({(a.c*b.b-a.b*b.c)/det,(a.a*b.c-a.c*b.a)/det})) return true;
  }
  return false;
}
double disk_birth(const Cloud& p,const std::vector<int>& colors,unsigned m) {
  if(!disk_feasible(p,colors,m,64)) return INFINITY;
  double lo=0,hi=64;
  for(int step=0;step<45;++step) {
    double mid=(lo+hi)/2;
    if(disk_feasible(p,colors,m,mid)) hi=mid; else lo=mid;
  }
  return hi;
}

// Independent F2 chain algebra in original labels. This checks inclusion
// map image ranks, not only individual Betti numbers or barcodes.
int edge_index(int i,int j,int n) { if(i>j) std::swap(i,j); return i*n-i*(i+1)/2+j-i-1; }
using Bits=std::uint64_t;
int rank(std::vector<Bits> columns) {
  std::array<Bits,64> piv{}; int r=0;
  for(Bits v:columns) for(int i=63;i>=0;--i) if(v&(Bits(1)<<i)) {
    if(piv[std::size_t(i)]) v^=piv[std::size_t(i)];
    else { piv[std::size_t(i)]=v; ++r; break; }
  }
  return r;
}
std::vector<Bits> cycles(const Complex& c,int n) {
  std::array<Bits,24> piv{},chain{}; std::vector<Bits> z;
  for(auto s:c) if(__builtin_popcount(s.first)==2) {
    int i=__builtin_ctz(s.first),j=__builtin_ctz(s.first^(1u<<i));
    Bits v=s.first,a=Bits(1)<<edge_index(i,j,n);
    for(int k=n-1;k>=0;--k) if(v&(Bits(1)<<k)) {
      if(piv[std::size_t(k)]) {v^=piv[std::size_t(k)];a^=chain[std::size_t(k)];}
      else {piv[std::size_t(k)]=v;chain[std::size_t(k)]=a;break;}
    }
    if(v==0) z.push_back(a);
  }
  return z;
}
std::vector<Bits> boundaries(const Complex& c,int n) {
  std::vector<Bits> b;
  for(auto s:c) if(__builtin_popcount(s.first)==3) {
    std::vector<int> v; for(int i=0;i<n;++i) if(s.first&(1u<<i)) v.push_back(i);
    b.push_back((Bits(1)<<edge_index(v[0],v[1],n))^
                (Bits(1)<<edge_index(v[0],v[2],n))^
                (Bits(1)<<edge_index(v[1],v[2],n)));
  }
  return b;
}
std::array<int,2> image(const Complex& lower,const Complex& upper,int n) {
  for(auto s:lower) CHECK(upper.count(s.first)==1);
  std::vector<int> parent(static_cast<std::size_t>(n)); std::iota(parent.begin(),parent.end(),0);
  std::function<int(int)> find=[&](int i){return parent[std::size_t(i)]==i?i:parent[std::size_t(i)]=find(parent[std::size_t(i)]);};
  for(auto s:upper) if(__builtin_popcount(s.first)==2) {
    int i=__builtin_ctz(s.first),j=__builtin_ctz(s.first^(1u<<i)); parent[std::size_t(find(i))]=find(j);
  }
  std::set<int> hit;
  for(auto s:lower) if(__builtin_popcount(s.first)==1) hit.insert(find(__builtin_ctz(s.first)));
  auto b=boundaries(upper,n); int rb=rank(b); auto z=cycles(lower,n);
  b.insert(b.end(),z.begin(),z.end());
  return {int(hit.size()),rank(b)-rb};
}
void compare_cech_diagram(const Cloud& p,const std::vector<int>& colors) {
  const int n=int(p.size()); auto upper=coupled(p,colors),ball_upper=cech(p);
  Cloud q; std::vector<int> ids; unsigned survivor_mask=0;
  for(int i=0;i<n;++i) if(colors[std::size_t(i)]==0) {q.push_back(p[std::size_t(i)]);ids.push_back(i);survivor_mask|=1u<<i;}
  auto lower=restrict_to(upper,survivor_mask),ball_lower=relabel(cech(q),ids);
  std::vector<double> scales{0.03,0.19,0.37,0.61,0.91,1.27,2.11,4.31};
  for(unsigned i=0;i<scales.size();++i) {
    auto a=below(lower,scales[i]),b=below(upper,scales[i]);
    auto x=below(ball_lower,scales[i]),y=below(ball_upper,scales[i]);
    CHECK(image(a,a,n)==image(x,x,n)); CHECK(image(b,b,n)==image(y,y,n));
    CHECK(image(a,b,n)==image(x,y,n));
    if(i+1<scales.size()) {
      CHECK(image(a,below(lower,scales[i+1]),n)==image(x,below(ball_lower,scales[i+1]),n));
      CHECK(image(b,below(upper,scales[i+1]),n)==image(y,below(ball_upper,scales[i+1]),n));
      CHECK(image(a,below(upper,scales[i+1]),n)==image(x,below(ball_upper,scales[i+1]),n));
    }
  }
}
}

TEST(analytic_births_not_flag_or_parent_alpha_restriction) {
  const Cloud p{{1,0},{0,1},{-1,0},{0,-1},{0,0}};
  auto c=coupled(p,{0,0,0,0,1},3);
  CHECK_CLOSE(c.at(3),0.5,1e-12); CHECK_CLOSE(c.at(7),1,1e-12);
  CHECK_CLOSE(c.at(17),0.25,1e-12); CHECK_CLOSE(c.at(19),0.5,1e-12);
  auto layer=below(c,0.75); auto lower=restrict_to(layer,15);
  CHECK((image(lower,lower,5)==std::array<int,2>{1,1}));
  CHECK((image(layer,layer,5)==std::array<int,2>{1,0}));
  CHECK((image(lower,layer,5)==std::array<int,2>{1,0}));
  const Cloud triangle{{0,0},{1,0},{.5,std::sqrt(3.0)/2}};
  auto t=coupled(triangle,{0,0,0});
  CHECK_CLOSE(t.at(3),.25,1e-12); CHECK_CLOSE(t.at(7),1.0/3,1e-12);
  CHECK((image(below(t,.3),below(t,.3),3)==std::array<int,2>{1,1}));
}

TEST(independent_disk_arrangement_birth_oracle) {
  const std::vector<Cloud> clouds{
    {{-.91,.13},{-.41,-.83},{.37,-.69},{1.07,.19},{.21,.94},{-.23,.22}},
    {{1,0},{0,1},{-1,0},{0,-1},{0,0}},
    {{0,0},{0,0},{1,0},{0,1},{.2,.3}},
    {{-1,0},{-.3,0},{.4,0},{1.2,0}}
  };
  for(const auto& p:clouds) {
    std::vector<int> colors;for(unsigned i=0;i<p.size();++i)colors.push_back(int(i%2));
    auto c=coupled(p,colors,3); closed(c);
    for(unsigned m=1;m<(1u<<p.size());++m) if(__builtin_popcount(m)<=4) {
      double b=disk_birth(p,colors,m); auto s=c.find(m);
      CHECK((s!=c.end())==std::isfinite(b));
      if(s!=c.end() && std::isfinite(b)) CHECK_CLOSE(s->second,b,2e-7*(1+b));
    }
  }
}

TEST(cech_homology_and_natural_inclusion_ranks) {
  compare_cech_diagram({{1,0},{0,1},{-1,0},{0,-1},{0,0}},{0,0,0,0,1});
  compare_cech_diagram({{-.91,.13},{-.41,-.83},{.37,-.69},{1.07,.19},{.21,.94},{-.23,.22}},{0,1,0,1,0,1});
  compare_cech_diagram({{0,0},{0,0},{1,0},{0,1},{.2,.3}},{0,1,0,1,0});
  compare_cech_diagram({{-1,0},{-.3,0},{.4,0},{1.2,0}},{0,1,0,1});
}

TEST(monochromatic_restriction_and_ordinary_alpha_generic_match) {
  const Cloud p{{-.91,.13},{-.41,-.83},{.37,-.69},{1.07,.19},{.21,.94},{-.23,.22}};
  auto all=coupled(p,{0,0,0,0,0,0});
  std::vector<double> xyzw;for(auto a:p)xyzw.insert(xyzw.end(),{a[0],a[1],0,0});
  same(all,as_complex(tdageom::weighted_alpha_complex_3d(xyzw)));
  auto binary=coupled(p,{0,1,0,1,0,1},3);
  same(restrict_to(binary,21),relabel(coupled({p[0],p[2],p[4]},{0,0,0}),{0,2,4}));
  same(binary,coupled(p,{1,0,1,0,1,0},3));
}

TEST(labels_degeneracies_skeleton_and_cutoff_closure) {
  const Cloud p{{1,0},{0,1},{-1,0},{0,-1}};
  auto tetra=coupled(p,{0,1,0,1},3); CHECK_CLOSE(tetra.at(15),1,1e-12);
  auto two=coupled(p,{0,1,0,1},2); CHECK(two.count(15)==0); CHECK(tetra.size()==two.size()+1);
  closed(two); closed(tetra);
  auto duplicates=coupled({{0,0},{0,0},{0,0},{0,0},{0,0}},{0,0,0,0,0},2,0);
  CHECK(duplicates.size()==25); for(auto s:duplicates)CHECK(s.second==0); closed(duplicates);
  auto zero=coupled(p,{0,1,0,1},3,0); CHECK(zero.size()==4);
  same(coupled(p,{0,1,0,1},2,.5),below(two,.5));
  closed(coupled(p,{0,1,0,1},3,.5));
  CHECK(coupled({},{}).empty());
}

TEST(rigid_motion_scale_and_label_permutation) {
  const Cloud p{{-.91,.13},{-.41,-.83},{.37,-.69},{1.07,.19},{.21,.94},{-.23,.22}};
  auto c=coupled(p,{0,1,0,1,0,1},3);
  Cloud moved;for(auto a:p)moved.push_back({3*a[1]+1234,-3*a[0]-537});
  auto b=coupled(moved,{0,1,0,1,0,1},3); for(auto& s:b)s.second/=9; same(c,b);
  std::vector<int> perm{5,2,0,4,1,3}; Cloud reordered;std::vector<int> colors;
  for(int i:perm){reordered.push_back(p[std::size_t(i)]);colors.push_back(i%2);}
  same(c,relabel(coupled(reordered,colors,3),perm));
}

TEST(validation_and_bounded_enumeration) {
  using tdageom::coupled_alpha_complex_2d;
  CHECK_THROWS(coupled_alpha_complex_2d({0,0,1},{0}));
  CHECK_THROWS(coupled_alpha_complex_2d({0,0},{0,1}));
  CHECK_THROWS(coupled_alpha_complex_2d({NAN,0},{0}));
  CHECK_THROWS(coupled_alpha_complex_2d({0,INFINITY},{0}));
  CHECK_THROWS(coupled_alpha_complex_2d({0,0},{2}));
  CHECK_THROWS(coupled_alpha_complex_2d({0,0},{0},-1));
  CHECK_THROWS(coupled_alpha_complex_2d({0,0},{0},NAN));
  CHECK_THROWS(coupled_alpha_complex_2d({0,0},{0},INFINITY,4));
  CHECK_THROWS(coupled_alpha_complex_2d(std::vector<double>(50,0),std::vector<int>(25,0)));
  CHECK(coupled_alpha_complex_2d(std::vector<double>(48,0),std::vector<int>(24,0),0,0).size()==24);
  CHECK_THROWS(coupled_alpha_complex_2d({-1e308,0,1e308,0},{0,1}));
}

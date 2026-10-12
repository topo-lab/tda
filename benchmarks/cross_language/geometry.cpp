#include "worker.hpp"
#include "geom/alpha_complex.hpp"
#include "geom/delaunay_cech.hpp"
#include "geom/witness_complex.hpp"
template<class C> V flatten(C c){std::sort(c.begin(),c.end(),[](auto&a,auto&b){if(a.filtration!=b.filtration)return a.filtration<b.filtration;if(a.vertices.size()!=b.vertices.size())return a.vertices.size()<b.vertices.size();return a.vertices<b.vertices;});V v;for(auto&s:c){v.push_back(s.vertices.size());v.push_back(s.filtration);for(auto x:s.vertices)v.push_back(x);}return v;}
V bulk(const tdageom::AlphaFiltration& f,const tdageom::AlphaFiltrationOrder& o){V out;for(auto id:o.order){int d=0;while(d<3&&id>=o.base[d+1])++d;size_t i=id-o.base[d];out.push_back(d+1);out.push_back(f.values[d][i]);for(int k=0;k<=d;++k)out.push_back(f.simplices[d][i*(d+1)+k]);}return out;}
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x");std::string f=s["fn"];V weighted;for(size_t i=0;i<x.size()/3;++i){weighted.insert(weighted.end(),x.begin()+3*i,x.begin()+3*i+3);weighted.push_back(0.);}
return serve([&]()->V{
 if(f=="alphaComplex"){auto c=tdageom::weighted_alpha_filtration_3d(weighted);return bulk(c,tdageom::filtration_order(c));}
 if(f=="dcechComplex"){auto c=tdageom::delaunay_cech_filtration(x,3).filtration;return bulk(c,tdageom::delaunay_cech_order(c,s["radius"],3));}
 if(f=="witnessComplex")return flatten(tdageom::euclidean_weak_witness_complex(x,3,s["landmarks"],s["relaxation"],3));
 throw std::runtime_error("unsupported");});}

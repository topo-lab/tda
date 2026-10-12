#include "worker.hpp"
#include "geom/alpha_complex.hpp"
#include "geom/delaunay_cech.hpp"
#include "geom/witness_complex.hpp"
template<class C> V flatten(const C& c){V v;for(auto&s:c){v.push_back(s.vertices.size());v.push_back(s.filtration);for(auto x:s.vertices)v.push_back(x);}return v;}
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x");std::string f=s["fn"];V weighted;for(size_t i=0;i<x.size()/3;++i){weighted.insert(weighted.end(),x.begin()+3*i,x.begin()+3*i+3);weighted.push_back(0.);}
return serve([&]()->V{
 if(f=="alphaComplex")return flatten(tdageom::weighted_alpha_complex_3d(weighted));
 if(f=="dcechComplex")return flatten(tdageom::delaunay_cech_complex(x,3,s["radius"],3));
 if(f=="witnessComplex")return flatten(tdageom::euclidean_weak_witness_complex(x,3,s["landmarks"],s["relaxation"],3));
 throw std::runtime_error("unsupported");});}

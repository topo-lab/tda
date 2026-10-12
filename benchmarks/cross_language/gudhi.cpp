#include "worker.hpp"
#include <gudhi/Simplex_tree.h>
#include <gudhi/Rips_complex.h>
#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_base.h>
#include <gudhi/Alpha_complex.h>
#include <gudhi/MEB_filtration.h>
#include <gudhi/Bottleneck.h>
#include <gudhi/Euclidean_witness_complex.h>
#include <gudhi/choose_n_farthest_points.h>
#include <CGAL/Epick_d.h>
using ST=Gudhi::Simplex_tree<>;
template<class C> V diagram(C& c,int top){
 Gudhi::persistent_cohomology::Persistent_cohomology<C,Gudhi::persistent_cohomology::Field_Zp> p(c,true);
 p.init_coefficients(2);p.compute_persistent_cohomology();V v;
 for(int d=0;d<=top;++d)for(auto x:p.intervals_in_dimension(d)){v.push_back(d);v.push_back(std::get<0>(x));v.push_back(std::get<1>(x));}return v;
}
V complex(ST& c){V out;for(auto h:c.filtration_simplex_range()){std::vector<int> vs;for(auto v:c.simplex_vertex_range(h))vs.push_back(v);std::sort(vs.begin(),vs.end());out.push_back(vs.size());out.push_back(c.filtration(h));for(int v:vs)out.push_back(v);}return out;}
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x"),y=readbin<double>(s,"y");int n=s["n"];std::string fn=s["fn"];
 std::vector<std::vector<double>> pts;for(size_t i=0;i<x.size()/3;++i)pts.push_back({x[3*i],x[3*i+1],x[3*i+2]});
 using K=CGAL::Epick_d<CGAL::Dynamic_dimension_tag>;std::vector<K::Point_d> kp;for(auto p:pts)kp.emplace_back(p.begin(),p.end());
 auto vs=readbin<int32_t>(s,"vertices");auto os=readbin<uint32_t>(s,"offsets");auto fs=readbin<double>(s,"filtrations");
 std::vector<std::pair<double,double>> a,b;for(size_t i=0;i<x.size()/2;++i)a.emplace_back(x[2*i],x[2*i+1]);for(size_t i=0;i<y.size()/2;++i)b.emplace_back(y[2*i],y[2*i+1]);
 return serve([&]()->V{
 if(fn=="bottleneck")return {Gudhi::persistence_diagram::bottleneck_distance(a,b,0.)};
 if(fn=="cubicalT"||fn=="cubicalV"||fn=="cubical3"){
 using C=Gudhi::cubical_complex::Bitmap_cubical_complex<Gudhi::cubical_complex::Bitmap_cubical_complex_base<double>>;
 std::vector<unsigned> dims(fn=="cubical3"?3:2,n);C c(dims,x,fn!="cubicalV");return diagram(c,fn=="cubical3"?2:1);}
 ST c;
 if(fn=="rips"||fn=="ripsComplex"){auto dist=[](auto&a,auto&b){double q=0;for(int i=0;i<3;++i)q+=(a[i]-b[i])*(a[i]-b[i]);return std::sqrt(q);};Gudhi::rips_complex::Rips_complex<double> r(pts,s.at("threshold").get<double>(),dist);r.create_complex(c,fn=="rips"?2:3);}
 else if(fn=="alphaComplex"||fn=="alpha"){Gudhi::alpha_complex::Alpha_complex<K> ac(kp);ac.create_complex(c);}
 else if(fn=="dcechComplex"){Gudhi::alpha_complex::Alpha_complex<K> ac(kp);ac.create_complex(c,0.,false,true);Gudhi::cech_complex::assign_MEB_filtration<false>(K(),c,kp,false);c.prune_above_filtration(s["radius"].get<double>());}
 else if(fn=="witnessComplex"){std::vector<K::Point_d> lm;Gudhi::subsampling::choose_n_farthest_points(K().squared_distance_d_object(),kp,s["landmarks"].get<int>(),0,std::back_inserter(lm));Gudhi::witness_complex::Euclidean_witness_complex<K> wc(lm,kp);wc.create_complex(c,s["relaxation"].get<double>(),3);}
 else if(fn=="persistence"){for(size_t i=0;i<fs.size();++i){std::vector<int> v(vs.begin()+os[i],vs.begin()+os[i+1]);c.insert_simplex_and_subfaces(v,fs[i]);}}
 else throw std::runtime_error("unsupported function");
 if(fn=="alphaComplex"||fn=="ripsComplex"||fn=="witnessComplex"||fn=="dcechComplex")return complex(c);return diagram(c,fn=="rips"?1:3);
 });}

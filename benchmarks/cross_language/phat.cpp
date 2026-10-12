#include "worker.hpp"
#include <map>
#include <phat/compute_persistence_pairs.h>
#include <phat/representations/vector_vector.h>
#include <phat/algorithms/twist_reduction.h>
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto vs=readbin<int32_t>(s,"vertices");auto os=readbin<uint32_t>(s,"offsets");auto fs=readbin<double>(s,"filtrations");
phat::boundary_matrix<phat::vector_vector> m;m.set_num_cols(fs.size());std::map<std::vector<int>,int> index;std::vector<int> dims;
 for(size_t i=0;i<fs.size();++i){std::vector<int> v(vs.begin()+os[i],vs.begin()+os[i+1]);std::sort(v.begin(),v.end());index[v]=i;dims.push_back(v.size()-1);m.set_dim(i,v.size()-1);std::vector<phat::index> bd;if(v.size()>1)for(size_t j=0;j<v.size();++j){auto face=v;face.erase(face.begin()+j);bd.push_back(index.at(face));}std::sort(bd.begin(),bd.end());m.set_col(i,bd);}
 return serve([&]()->V{
 auto work=m;phat::persistence_pairs pairs;phat::compute_persistence_pairs<phat::twist_reduction>(pairs,work);V out;std::vector<bool> used(fs.size(),false);
 for(phat::index i=0;i<pairs.get_num_pairs();++i){auto p=pairs.get_pair(i);used[p.first]=used[p.second]=true;if(fs[p.second]>fs[p.first])out.insert(out.end(),{double(dims[p.first]),fs[p.first],fs[p.second]});}
 for(size_t i=0;i<fs.size();++i)if(!used[i])out.insert(out.end(),{double(dims[i]),fs[i],INFINITY});return out;});}

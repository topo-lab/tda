#include "worker.hpp"
#include <unordered_map>
#include <dionysus/fields/z2.h>
#include <dionysus/zigzag-persistence.h>
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x");
struct Op{int type,id,dim;std::vector<int> bd;};std::vector<Op> ops;for(size_t i=0;i<x.size();){Op o{int(x[i]),int(x[i+1]),int(x[i+2]),{}};int k=x[i+4];i+=5;while(k--)o.bd.push_back(x[i++]);ops.push_back(o);}
return serve([&]()->V{using F=dionysus::Z2Field;using ZZ=dionysus::ZigzagPersistence<F>;using Entry=dionysus::ChainEntry<F,int>;ZZ zz{F()};std::unordered_map<int,int> live,dims;std::vector<int> born_dims;int next=0;V out;
for(size_t i=0;i<ops.size();++i){auto&o=ops[i];int pair,dim;if(o.type==0){std::vector<Entry> bd;for(int j:o.bd)bd.emplace_back(1,live.at(j));std::sort(bd.begin(),bd.end(),[](auto&a,auto&b){return a.index()<b.index();});pair=zz.add(bd);live[o.id]=next++;dims[o.id]=o.dim;dim=o.dim-1;born_dims.push_back(o.dim);}else{dim=dims.at(o.id);pair=zz.remove(live.at(o.id));live.erase(o.id);born_dims.push_back(dim-1);}if(pair!=ZZ::unpaired())out.insert(out.end(),{double(dim),double(pair),double(i)});}
for(int b:zz.alive_ops())out.insert(out.end(),{double(born_dims[b]),double(b),INFINITY});return out;});}

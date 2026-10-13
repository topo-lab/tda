#include "worker.hpp"
#include "persistence.h"
#include "dense_cubical_grids.h"
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x");int n=s["n"];std::string fn=s["fn"];int d=fn=="cubical3"?3:2;
return serve([&]()->V{Config c;c.maxdim=d-1;c.num_threads=1;c.tconstruction=fn!="cubicalV";DenseCubicalGrids g(c,d,n,n,d==3?n:1);auto p=compute_persistence(g,x.data(),false,c);V out;for(auto&a:p.pairs)if(a.death>a.birth)out.insert(out.end(),{double(a.dim),a.birth,a.death==DBL_MAX?INFINITY:a.death});return out;});}

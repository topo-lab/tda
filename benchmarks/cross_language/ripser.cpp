#include "worker.hpp"
#include <memory>
static V collected;
static size_t cross_epoch=0;
#define main ripser_unused_main
#include "ripser_collector.cpp"
#undef main
int main(int argc,char**argv){J s;std::ifstream(argv[1])>>s;auto x=readbin<double>(s,"x");std::vector<std::vector<value_t>> pts;for(size_t i=0;i<x.size()/3;++i)pts.push_back({value_t(x[3*i]),value_t(x[3*i+1]),value_t(x[3*i+2])});value_t t=s["threshold"];
return serve([&]()->V{++cross_epoch;collected.clear();auto p=pts;sparse_distance_matrix d(euclidean_distance_matrix(std::move(p)),t);ripser<sparse_distance_matrix>(std::move(d),1,t,1.,2).compute_barcodes();return collected;});}

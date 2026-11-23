#include "../ProductionFoilTruthRecoMatchUtils.hh"
#include <cassert>
#include <limits>
int main() {
  using mu2e::production_foil::contains;
  using mu2e::production_foil::exactSurface;
  // Finite slab, inner hole, edge misses, tolerance, and arbitrary normal.
  assert(contains({2,0,0.04},{0,0,0},{0,0,2},1,3,0.05,0));
  assert(!contains({0,0,0},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(!contains({4,0,0},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(!contains({2,0,0.1},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(contains({2,0,0.055},{0,0,0},{0,0,1},1,3,0.05,0.01));
  assert(contains({100.04,202,300},{100,200,300},{1,0,0},1,3,0.05,0));
  assert(!contains({2,0,0},{0,0,0},{0,0,0},1,3,0.05,0));
  assert(!contains({2,0,std::numeric_limits<double>::quiet_NaN()},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(!exactSurface(104,-1,104,3)); // wildcard must not count
  assert(!exactSurface(103,3,104,3)); // right index, wrong surface
  assert(!exactSurface(104,2,104,3)); // wrong foil
  assert(exactSurface(104,3,104,3));
  // Raw entries deliberately count repeats; usable count is a subset.
  int raw=0,usable=0;
  struct Record { int type,index;bool inbounds,gap; };
  for(auto r:{Record{104,3,true,false},Record{104,3,false,false},Record{104,3,true,true},Record{104,-1,true,false}})
    if(exactSurface(r.type,r.index,104,3)) {++raw;usable+=r.inbounds&&!r.gap;}
  assert(raw==3 && usable==1);
}

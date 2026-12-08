//----------------------------------------------------------------------------------
//
// test_geometry.cc
//
// Purpose:
//   Exercise the same pure geometry and surface-identity helpers used by the
//   analyzer, without loading ART, ROOT, or a Mu2e geometry service.
//
// Test conventions:
//   Coordinates and slab dimensions are synthetic and expressed in mm. The
//   assertions cover finite thickness, annular boundaries, tolerance, shifted
//   centers, arbitrary normal direction, invalid values, and exact foil IDs.
//   A final record-count example distinguishes raw matches from usable matches.
//
// Usage from the package directory:
//   c++ -std=c++17 -Wall -Wextra -Werror tests/test_geometry.cc -o /tmp/pft_geometry_test
//   /tmp/pft_geometry_test
//
//   Keep assertions enabled. Success returns zero without a printout; a failed
//   assertion terminates the executable at the violated condition.
//
//----------------------------------------------------------------------------------

#include "../ProductionFoilTruthRecoMatchUtils.hh"
#include <cassert>
#include <limits>
int main() {
  using mu2e::production_foil::contains;
  using mu2e::production_foil::exactSurface;
  //========================================================================
  // Finite Slab, Radial Boundaries, and Tolerance
  //========================================================================

  // Finite slab, inner hole, edge misses, tolerance, and arbitrary normal.
  assert(contains({2,0,0.04},{0,0,0},{0,0,2},1,3,0.05,0));
  assert(!contains({0,0,0},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(!contains({4,0,0},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(!contains({2,0,0.1},{0,0,0},{0,0,1},1,3,0.05,0));
  assert(contains({2,0,0.055},{0,0,0},{0,0,1},1,3,0.05,0.01));
  // Rotate the slab axis to x and move its center away from the origin. This
  // catches implementations that accidentally assume a z-normal foil at zero.
  assert(contains({100.04,202,300},{100,200,300},{1,0,0},1,3,0.05,0));
  // A zero normal or nonfinite point must fail closed instead of matching.
  assert(!contains({2,0,0},{0,0,0},{0,0,0},1,3,0.05,0));
  assert(!contains({2,0,std::numeric_limits<double>::quiet_NaN()},{0,0,0},{0,0,1},1,3,0.05,0));

  //========================================================================
  // Exact Surface Type and Foil Index
  //========================================================================

  assert(!exactSurface(104,-1,104,3)); // wildcard must not count
  assert(!exactSurface(103,3,104,3)); // right index, wrong surface
  assert(!exactSurface(104,2,104,3)); // wrong foil
  assert(exactSurface(104,3,104,3));

  //========================================================================
  // Saved Entry Multiplicity and Usability
  //========================================================================

  // Raw entries deliberately count repeats; usable count is a subset.
  // Three entries name foil 3, but only one is both in bounds and not a gap.
  // The wildcard entry must contribute to neither count.
  int raw=0,usable=0;
  struct Record { int type,index;bool inbounds,gap; };
  for(auto r:{Record{104,3,true,false},Record{104,3,false,false},Record{104,3,true,true},Record{104,-1,true,false}})
    if(exactSurface(r.type,r.index,104,3)) {++raw;usable+=r.inbounds&&!r.gap;}
  assert(raw==3 && usable==1);
}


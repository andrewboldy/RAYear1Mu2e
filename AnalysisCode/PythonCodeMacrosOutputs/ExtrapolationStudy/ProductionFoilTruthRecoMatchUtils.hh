#ifndef Analyses_ProductionFoilTruthRecoMatchUtils_hh
#define Analyses_ProductionFoilTruthRecoMatchUtils_hh
//----------------------------------------------------------------------------------
//
// ProductionFoilTruthRecoMatchUtils.hh
//
// Purpose:
//   Supply the geometry-membership and surface-identity tests shared by the
//   production-foil analyzer and its standalone C++ regression test.
//
// Geometry conventions:
//   A foil is a finite annular slab centered at the supplied point. Its normal
//   sets the slab axis and may have any finite nonzero length. Point and center
//   must use the same coordinate frame; lengths and tolerance are in mm.
//   Membership includes both faces and radial boundaries, expanded by tolerance.
//
// Matching conventions:
//   A saved intersection must identify the exact surface type and production
//   index. SurfaceId wildcard equality is unsuitable for assigning a record to
//   one particular foil, so the check compares the integer components directly.
//
// Usage:
//   Include from the analyzer installed in Offline/Analyses/inc/, or include
//   directly from tests/test_geometry.cc for an ART/ROOT-independent check.
//
//----------------------------------------------------------------------------------

// The only helper header: small pure functions, independently testable without
// ART/ROOT. Install in Offline/Analyses/inc/. No new libraries or dictionaries.
#include <algorithm>
#include <array>
#include <cmath>
namespace mu2e { namespace production_foil {
//============================================================================
// Finite Annular-Slab Membership
//============================================================================

// Point/center in the SAME frame, distances in mm. Normal need not be unit.
// The finite annular slab includes the production volume, even when the
// particle never crosses its midplane. Invalid inputs must never match.
inline bool contains(std::array<double,3> const& point,
                     std::array<double,3> const& center,
                     std::array<double,3> const& normal,
                     double rin, double rout, double half, double tolerance) {
  // Reject malformed geometry before arithmetic. A tolerance cannot repair
  // negative dimensions, reversed radii, or nonfinite input values.
  if(!std::isfinite(rin)||!std::isfinite(rout)||!std::isfinite(half)||
     !std::isfinite(tolerance)||rin<0||rout<rin||half<0||tolerance<0) return false;
  double norm2=0, dot=0;
  std::array<double,3> d;
  // Work relative to the foil center. dot is the projection onto the supplied
  // normal before normalization, so a scaled normal gives the same result.
  for(unsigned i=0;i<3;++i) {
    if(!std::isfinite(point[i])||!std::isfinite(center[i])||!std::isfinite(normal[i])) return false;
    d[i]=point[i]-center[i];norm2+=normal[i]*normal[i];dot+=d[i]*normal[i];
  }
  if(!(norm2>0) || !std::isfinite(norm2)) return false;
  // Separate axial distance from distance within the foil plane. Dividing by
  // norm2 below removes the component parallel to a possibly nonunit normal.
  double axial=dot/std::sqrt(norm2), radial2=0;
  for(unsigned i=0;i<3;++i) {
    double transverse=d[i]-dot*normal[i]/norm2;radial2+=transverse*transverse;
  }
  double radius=std::sqrt(radial2);
  // Apply the same length tolerance to the two faces, central hole, and outer
  // rim. The caller handles points compatible with more than one foil.
  return std::abs(axial)<=half+tolerance && radius>=rin-tolerance && radius<=rout+tolerance;
}
//============================================================================
// Exact Production-Foil Surface Identity
//============================================================================

// SurfaceId::operator== permits wildcard index -1. A stored wildcard is NOT
// evidence that a particular production foil has a saved intersection.
inline bool exactSurface(int type,int index,int foilType,int productionIndex) {
  return productionIndex>=0 && index==productionIndex && type==foilType;
}
}}
#endif


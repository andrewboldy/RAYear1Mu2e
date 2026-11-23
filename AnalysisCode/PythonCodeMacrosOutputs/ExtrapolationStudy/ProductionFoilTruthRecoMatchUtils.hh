#ifndef Analyses_ProductionFoilTruthRecoMatchUtils_hh
#define Analyses_ProductionFoilTruthRecoMatchUtils_hh
// The only helper header: small pure functions, independently testable without
// ART/ROOT. Install in Offline/Analyses/inc/. No new libraries or dictionaries.
#include <algorithm>
#include <array>
#include <cmath>
namespace mu2e { namespace production_foil {
// Point/center in the SAME frame, distances in mm. Normal need not be unit.
// The finite annular slab includes the production volume, even when the
// particle never crosses its midplane. Invalid inputs must never match.
inline bool contains(std::array<double,3> const& point,
                     std::array<double,3> const& center,
                     std::array<double,3> const& normal,
                     double rin, double rout, double half, double tolerance) {
  if(!std::isfinite(rin)||!std::isfinite(rout)||!std::isfinite(half)||
     !std::isfinite(tolerance)||rin<0||rout<rin||half<0||tolerance<0) return false;
  double norm2=0, dot=0;
  std::array<double,3> d;
  for(unsigned i=0;i<3;++i) {
    if(!std::isfinite(point[i])||!std::isfinite(center[i])||!std::isfinite(normal[i])) return false;
    d[i]=point[i]-center[i];norm2+=normal[i]*normal[i];dot+=d[i]*normal[i];
  }
  if(!(norm2>0) || !std::isfinite(norm2)) return false;
  double axial=dot/std::sqrt(norm2), radial2=0;
  for(unsigned i=0;i<3;++i) {
    double transverse=d[i]-dot*normal[i]/norm2;radial2+=transverse*transverse;
  }
  double radius=std::sqrt(radial2);
  return std::abs(axial)<=half+tolerance && radius>=rin-tolerance && radius<=rout+tolerance;
}
// SurfaceId::operator== permits wildcard index -1. A stored wildcard is NOT
// evidence that a particular production foil has a saved intersection.
inline bool exactSurface(int type,int index,int foilType,int productionIndex) {
  return productionIndex>=0 && index==productionIndex && type==foilType;
}
}}
#endif

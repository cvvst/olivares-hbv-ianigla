// Snow and ice routines of v13: snow_seasonal.cpp plus sublimation (subl, mm/d), applied
// after snowfall and melt. Over snow it is limited by the available snow water equivalent;
// over bare ice it is removed in full. It removes mass but generates no runoff. With
// subl = 0 it is equivalent to snow_seasonal.cpp.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

inline double sfac(int doy, double alpha) { return 1.0 + 0.5 * alpha * std::sin(2.0 * M_PI * (doy - 264.0) / 365.0); }

// [[Rcpp::export]]
NumericMatrix snow_soil_s(NumericVector T, NumericVector P, IntegerVector doy, double SWE0, NumericVector p) {
  // p = sfcf, tr, tt, fm, alpha[, subl]
  double sub = p.size() > 5 ? p[5] : 0.0;
  int n = T.size(); NumericMatrix out(n, 5); double SWE = SWE0;
  for (int i = 0; i < n; ++i) {
    double Prain, Psnow, Msnow = 0.0;
    if (T[i] > p[1]) { Prain = P[i]; Psnow = 0.0; } else { Prain = 0.0; Psnow = P[i] * p[0]; }
    if (T[i] > p[2] && SWE != 0.0) Msnow = std::min((T[i] - p[2]) * p[3] * sfac(doy[i], p[4]), SWE);
    SWE += Psnow - Msnow;
    SWE -= std::min(sub, SWE);
    out(i, 0) = Prain; out(i, 1) = Psnow; out(i, 2) = SWE; out(i, 3) = Msnow; out(i, 4) = Msnow + Prain;
  }
  colnames(out) = CharacterVector::create("Prain", "Psnow", "SWE", "Msnow", "Total");
  return out;
}

// [[Rcpp::export]]
NumericMatrix snow_ice_s(NumericVector T, NumericVector P, IntegerVector doy, double SWE0, double rel, NumericVector p) {
  // p = sfcf, tr, tt, fm, fi, alpha[, subl]
  double sub = p.size() > 6 ? p[6] : 0.0;
  int n = T.size(); NumericMatrix out(n, 10); double SWE = SWE0;
  for (int i = 0; i < n; ++i) {
    double Prain, Psnow, Msnow = 0.0, Mice = 0.0, S;
    if (T[i] > p[1]) { Prain = P[i]; Psnow = 0.0; } else { Prain = 0.0; Psnow = P[i] * p[0]; }
    if (T[i] > p[2]) {
      double s = sfac(doy[i], p[5]);
      if (SWE == 0.0) Mice = (T[i] - p[2]) * p[4] * s; else Msnow = std::min((T[i] - p[2]) * p[3] * s, SWE);
    }
    double Mtot = Msnow + Mice; SWE += Psnow - Msnow;
    if (SWE > 0.0) { S = std::min(sub, SWE); SWE -= S; } else S = sub;
    out(i, 0) = Prain; out(i, 1) = Psnow; out(i, 2) = SWE; out(i, 3) = Msnow; out(i, 4) = Mice;
    out(i, 5) = Mtot; out(i, 6) = Psnow - Mtot - S; out(i, 7) = Mtot + Prain; out(i, 8) = (Mtot + Prain) * rel; out(i, 9) = S;
  }
  colnames(out) = CharacterVector::create("Prain", "Psnow", "SWE", "Msnow", "Mice", "Mtot", "Cum", "Total", "TotScal", "Subl");
  return out;
}

// Snow and ice routines of HBV.IANIGLA (Toum et al., 2021, GPL-3) with a seasonal
// degree-day factor (Girons Lopez et al., 2020, eq. 11; phase shifted 183 d for the
// southern hemisphere): f(n) = f0 * (1 + 0.5 * alpha * sin(2*pi*(n - 264)/365)).
// alpha = 0 reproduces SnowGlacier_HBV(model = 1) exactly.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

inline double sfac(int doy, double alpha) { return 1.0 + 0.5 * alpha * std::sin(2.0 * M_PI * (doy - 264.0) / 365.0); }

// [[Rcpp::export]]
NumericMatrix snow_soil_s(NumericVector T, NumericVector P, IntegerVector doy, double SWE0, NumericVector p) {
  // p = sfcf, tr, tt, fm, alpha
  int n = T.size(); NumericMatrix out(n, 5); double SWE = SWE0;
  for (int i = 0; i < n; ++i) {
    double Prain, Psnow, Msnow = 0.0;
    if (T[i] > p[1]) { Prain = P[i]; Psnow = 0.0; } else { Prain = 0.0; Psnow = P[i] * p[0]; }
    if (T[i] > p[2] && SWE != 0.0) Msnow = std::min((T[i] - p[2]) * p[3] * sfac(doy[i], p[4]), SWE);
    SWE += Psnow - Msnow;
    out(i, 0) = Prain; out(i, 1) = Psnow; out(i, 2) = SWE; out(i, 3) = Msnow; out(i, 4) = Msnow + Prain;
  }
  colnames(out) = CharacterVector::create("Prain", "Psnow", "SWE", "Msnow", "Total");
  return out;
}

// [[Rcpp::export]]
NumericMatrix snow_ice_s(NumericVector T, NumericVector P, IntegerVector doy, double SWE0, double rel, NumericVector p) {
  // p = sfcf, tr, tt, fm, fi, alpha
  int n = T.size(); NumericMatrix out(n, 9); double SWE = SWE0;
  for (int i = 0; i < n; ++i) {
    double Prain, Psnow, Msnow = 0.0, Mice = 0.0;
    if (T[i] > p[1]) { Prain = P[i]; Psnow = 0.0; } else { Prain = 0.0; Psnow = P[i] * p[0]; }
    if (T[i] > p[2]) {
      double s = sfac(doy[i], p[5]);
      if (SWE == 0.0) Mice = (T[i] - p[2]) * p[4] * s; else Msnow = std::min((T[i] - p[2]) * p[3] * s, SWE);
    }
    double Mtot = Msnow + Mice; SWE += Psnow - Msnow;
    out(i, 0) = Prain; out(i, 1) = Psnow; out(i, 2) = SWE; out(i, 3) = Msnow; out(i, 4) = Mice;
    out(i, 5) = Mtot; out(i, 6) = Psnow - Mtot; out(i, 7) = Mtot + Prain; out(i, 8) = (Mtot + Prain) * rel;
  }
  colnames(out) = CharacterVector::create("Prain", "Psnow", "SWE", "Msnow", "Mice", "Mtot", "Cum", "Total", "TotScal");
  return out;
}

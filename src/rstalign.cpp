// Part of RSTalign, released under the GNU GPL, version 3 (see LICENSE). Derived from STalign
// (https://github.com/JEFworks-Lab/STalign, GPL-3, commit 8a84bf1): STalign/_cpp/module.cpp.
// Modified, 2026-12-05: the pybind11 binding of the original is rewritten as an Rcpp binding for R.
// See inst/COPYRIGHTS for the notices of the code this package contains.

// Rcpp bindings of the STalign C++ LDDMM engine (engine.hpp, fft.hpp, pool.hpp and pocketfft are
// the unmodified sources of the Python package).  This file is the R counterpart of
// STalign/_cpp/module.cpp.
//
// The engine works on C-contiguous (row-major) float64 arrays.  R arrays are column-major, so the
// R side passes aperm(x) (all axes reversed), whose column-major memory is exactly the row-major
// memory of x; arrays coming back carry the reversed shape as their "dim" attribute, and the R
// side applies aperm() once more to restore the natural shape.
#include <Rcpp.h>

#include <memory>
#include <string>
#include <vector>

#include "stalign/engine.hpp"

using namespace Rcpp;
using stalign::i64;

namespace {

// ------------------------------------------------------------------------- argument helpers
bool has(const List& a, const char* name) {
  return a.containsElementNamed(name) && !Rf_isNull(a[name]);
}

SEXP get(const List& a, const char* name) {
  if (!a.containsElementNamed(name)) stop("missing engine argument '%s'", name);
  return a[name];
}

NumericVector vec(const List& a, const char* name) { return as<NumericVector>(get(a, name)); }
double num(const List& a, const char* name) { return as<double>(get(a, name)); }

// the engine reads these arrays unchecked: every length is verified here
void check_len(const NumericVector& x, double expected, const char* name) {
  if ((double)x.size() != expected)
    stop("'%s' has length %.0f, expected %.0f", name, (double)x.size(), expected);
}

// row-major data -> R vector whose "dim" is the reversed shape (the R side applies aperm())
NumericVector rowmajor(const double* p, i64 n, const std::vector<int>& shape) {
  NumericVector out(p, p + n);
  if (shape.size() > 1) out.attr("dim") = IntegerVector(shape.rbegin(), shape.rend());
  return out;
}

// ------------------------------------------------------------------------- the engine
class EngineBase {
 public:
  virtual ~EngineBase() = default;
  virtual void run(int n) = 0;
  virtual List state() = 0;
};

template <int D>
class REngine : public EngineBase {
 public:
  REngine(const List& a, int num_threads) : I_(vec(a, "I")), J_(vec(a, "J")) {
    const IntegerVector dI = as<IntegerVector>(get(a, "dI")), dJ = as<IntegerVector>(get(a, "dJ")),
                        dv = as<IntegerVector>(get(a, "dv"));
    if (dI.size() != D + 1 || dJ.size() != D + 1 || dv.size() != D + 2 || dv[D + 1] != D)
      stop("I and J need (channels, %d spatial axes) and v needs (nt, %d spatial axes, %d)", D, D, D);
    const List xI = get(a, "xI"), xJ = get(a, "xJ"), xv = get(a, "xv");
    if (xI.size() != D || xJ.size() != D || xv.size() != D)
      stop("xI, xJ and xv need one coordinate vector per axis");

    stalign::Inputs<D> in;
    in.nt = dv[0];
    in.CI = dI[0];
    in.CJ = dJ[0];
    double NI = 1, NJ = 1, NV = 1;
    for (int d = 0; d < D; ++d) {
      in.nI[d] = dI[1 + d];
      in.nJ[d] = dJ[1 + d];
      in.nV[d] = dv[1 + d];
      if (in.nI[d] < 2 || in.nJ[d] < 1 || in.nV[d] < 2)
        stop("need at least 2 source pixels and 2 velocity grid points along every axis");
      NI *= in.nI[d];
      NJ *= in.nJ[d];
      NV *= in.nV[d];
      const NumericVector xi = as<NumericVector>(xI[d]), xj = as<NumericVector>(xJ[d]),
                          xw = as<NumericVector>(xv[d]);
      check_len(xi, (double)in.nI[d], "xI[[d]]");
      check_len(xj, (double)in.nJ[d], "xJ[[d]]");
      check_len(xw, (double)in.nV[d], "xv[[d]]");
      in.xI0[d] = xi[0];
      in.xIl[d] = xi[in.nI[d] - 1];
      in.xV0[d] = xw[0];
      in.xVl[d] = xw[in.nV[d] - 1];
      in.xJ[d].assign(xj.begin(), xj.end());
      shapeJ_.push_back((int)in.nJ[d]);
    }
    check_len(I_, in.CI * NI, "I");
    check_len(J_, in.CJ * NJ, "J");
    const NumericVector v = vec(a, "v"), L = vec(a, "L"), T = vec(a, "T"), K = vec(a, "K"),
                        LL = vec(a, "LL"), WM = vec(a, "WM"), WA = vec(a, "WA"), WB = vec(a, "WB");
    check_len(v, in.nt * NV * D, "v");
    check_len(L, D * D, "L");
    check_len(T, D, "T");
    check_len(K, NV, "K");
    check_len(LL, NV, "LL");
    check_len(WM, NJ, "WM");
    check_len(WA, NJ, "WA");
    check_len(WB, NJ, "WB");
    NumericVector muA, muB, pointsI, pointsJ;
    if (has(a, "muA")) check_len(muA = vec(a, "muA"), in.CJ, "muA");
    if (has(a, "muB")) check_len(muB = vec(a, "muB"), in.CJ, "muB");
    if (has(a, "pointsI") != has(a, "pointsJ")) stop("pointsI and pointsJ must be given together");
    if (has(a, "pointsI")) {
      pointsI = vec(a, "pointsI");
      pointsJ = vec(a, "pointsJ");
      if (pointsI.size() % D != 0) stop("pointsI must have %d columns", D);
      in.NP = pointsI.size() / D;
      check_len(pointsJ, (double)pointsI.size(), "pointsJ");
      if (in.NP > 0) {
        in.pointsI = pointsI.begin();
        in.pointsJ = pointsJ.begin();
      }
    }
    landmarks_ = in.NP > 0;

    in.I = I_.begin();
    in.J = J_.begin();
    in.v = v.begin();
    in.L = L.begin();
    in.T = T.begin();
    in.K = K.begin();
    in.LL = LL.begin();
    in.WM = WM.begin();
    in.WA = WA.begin();
    in.WB = WB.begin();
    in.muA = has(a, "muA") ? muA.begin() : nullptr;
    in.muB = has(a, "muB") ? muB.begin() : nullptr;
    in.params.sigmaM = num(a, "sigmaM");
    in.params.sigmaA = num(a, "sigmaA");
    in.params.sigmaB = num(a, "sigmaB");
    in.params.sigmaR = num(a, "sigmaR");
    in.params.sigmaP = num(a, "sigmaP");
    in.params.epL = num(a, "epL");
    in.params.epT = num(a, "epT");
    in.params.epV = num(a, "epV");
    in.params.diffeo_start = (int)num(a, "diffeo_start");
    in.params.DV = num(a, "DV");
    in.params.affine_step_control = as<bool>(get(a, "affine_step_control"));
    in.params.landmark_exact = as<bool>(get(a, "landmark_exact"));
    // the engine copies everything but I and J, which stay alive as I_ and J_
    e_ = std::make_unique<stalign::Engine<D>>(in, num_threads);
  }

  void run(int n) override { e_->run(n); }

  // State and the last evaluation (cf. CppEngine.snapshot in _lddmm_cpp.py).
  List state() override {
    const auto& E = *e_;
    const i64 NJ = E.NJ;
    std::vector<double> AI(E.CI * NJ), fAI(E.CJ * NJ), Xs(NJ * D);
    for (i64 j = 0; j < NJ; ++j) {
      for (int c = 0; c < E.CI; ++c) AI[c * NJ + j] = E.AIbuf[j * E.CI + c];
      for (int c = 0; c < E.CJ; ++c) {
        double f = E.coeffs[c];
        for (int i = 0; i < E.CI; ++i) f += E.AIbuf[j * E.CI + i] * E.coeffs[(1 + i) * E.CJ + c];
        fAI[c * NJ + j] = f;
      }
      for (int d = 0; d < D; ++d) Xs[j * D + d] = E.Xbuf[j * (E.nt + 1) * D + d];
    }
    // energies of every iteration: E, EM, ER (and EP with landmarks)
    const int nc = landmarks_ ? 4 : 3;
    const i64 nit = (i64)E.Ehist.size() / 4;
    std::vector<double> Esave(nit * nc);
    for (i64 i = 0; i < nit; ++i)
      for (int c = 0; c < nc; ++c) Esave[i * nc + c] = E.Ehist[i * 4 + c];

    const std::vector<int> jI = with_lead(E.CI), jJ = with_lead(E.CJ);
    std::vector<int> sXs = with_lead(0);
    sXs.push_back(D);
    return List::create(
        _["A"] = rowmajor(&E.A_eval[0][0], (D + 1) * (D + 1), {D + 1, D + 1}),
        _["v"] = rowmajor(E.v_eval.data(), E.v_eval.size(), vshape()),
        _["WM"] = rowmajor(E.WM.data(), NJ, with_lead(0)),
        _["WB"] = rowmajor(E.WB.data(), NJ, with_lead(0)),
        _["WA"] = rowmajor(E.WA.data(), NJ, with_lead(0)),
        _["AI"] = rowmajor(AI.data(), AI.size(), jI),
        _["fAI"] = rowmajor(fAI.data(), fAI.size(), jJ),
        _["Xs"] = D == 3 ? (SEXP)rowmajor(Xs.data(), Xs.size(), sXs) : R_NilValue,
        _["pointsIt"] = landmarks_ ? (SEXP)rowmajor(E.pIt.data(), E.pIt.size(), {(int)(E.pIt.size() / D), D})
                                   : R_NilValue,
        _["Esave"] = rowmajor(Esave.data(), Esave.size(), {(int)nit, nc}),
        _["iteration"] = E.it,
        _["landmark_unconverged"] = (double)E.lm_unconverged);
  }

 private:
  std::vector<int> vshape() const {
    std::vector<int> s{e_->nt};
    for (int d = 0; d < D; ++d) s.push_back((int)e_->gV.n[d]);
    s.push_back(D);
    return s;
  }
  // shape (lead, *nJ); no lead axis if lead == 0
  std::vector<int> with_lead(int lead) const {
    std::vector<int> s;
    if (lead) s.push_back(lead);
    s.insert(s.end(), shapeJ_.begin(), shapeJ_.end());
    return s;
  }

  NumericVector I_, J_;  // read in place by the engine
  std::vector<int> shapeJ_;
  bool landmarks_ = false;
  std::unique_ptr<stalign::Engine<D>> e_;
};

EngineBase& engine_of(SEXP ptr) { return *XPtr<EngineBase>(ptr); }

}  // namespace

// [[Rcpp::export(name = ".engine_new")]]
SEXP engine_new(int D, List args, int num_threads) {
  if (num_threads < 1) stop("num_threads must be >= 1");
  EngineBase* e;
  if (D == 2) e = new REngine<2>(args, num_threads);
  else if (D == 3) e = new REngine<3>(args, num_threads);
  else stop("only 2D and 3D problems are supported");
  return XPtr<EngineBase>(e, true);
}

// [[Rcpp::export(name = ".engine_run")]]
void engine_run(SEXP ptr, int n) { engine_of(ptr).run(n); }

// [[Rcpp::export(name = ".engine_state")]]
List engine_state(SEXP ptr) { return engine_of(ptr).state(); }

// Stops the worker threads of the engine's pool (called when the package is unloaded, so that no
// thread is left running code of an unmapped shared library).
// [[Rcpp::export(name = ".pool_shutdown")]]
void pool_shutdown() { stalign::global_pool().resize(1); }

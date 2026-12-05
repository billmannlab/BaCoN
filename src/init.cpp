#include <Rcpp.h>
#include <R_ext/Rdynload.h>

RcppExport SEXP _BaCoN_fast_bacon_cpp(SEXP input, SEXP cf);

static const R_CallMethodDef CallEntries[] = {
  {"_BaCoN_fast_bacon_cpp", (DL_FUNC) &_BaCoN_fast_bacon_cpp, 2},
  {NULL, NULL, 0}
};

RcppExport void R_init_BaCoN(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

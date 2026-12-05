#include <Rcpp.h>
#include <algorithm>
#include <vector>

// [[Rcpp::export]]
Rcpp::NumericMatrix fast_bacon_cpp(Rcpp::NumericMatrix input, double cf) {
  const int nr = input.nrow();
  const int nc = input.ncol();
  const double y = static_cast<double>(nr) + nc;
  Rcpp::NumericMatrix output(nr, nc);
  std::vector<double> values;
  values.reserve(std::max(nr, nc));

  for (int i = 0; i < nr; ++i) {
    values.clear();
    for (int j = 0; j < nc; ++j) {
      if (!Rcpp::NumericVector::is_na(input(i, j))) values.push_back(input(i, j));
    }
    std::sort(values.begin(), values.end());
    for (int j = 0; j < nc; ++j) {
      const double x = input(i, j);
      if (Rcpp::NumericVector::is_na(x)) {
        output(i, j) = NA_REAL;
      } else if (x >= 0) {
        output(i, j) = values.end() - std::upper_bound(values.begin(), values.end(), x - cf);
      } else {
        output(i, j) = std::lower_bound(values.begin(), values.end(), x + cf) - values.begin();
      }
    }
  }

  for (int j = 0; j < nc; ++j) {
    values.clear();
    for (int i = 0; i < nr; ++i) {
      if (!Rcpp::NumericVector::is_na(input(i, j))) values.push_back(input(i, j));
    }
    std::sort(values.begin(), values.end());
    for (int i = 0; i < nr; ++i) {
      const double x = input(i, j);
      if (Rcpp::NumericVector::is_na(x)) continue;
      if (x >= 0) {
        const double count = output(i, j) + (values.end() - std::upper_bound(values.begin(), values.end(), x - cf));
        output(i, j) = 1 - count / y;
      } else {
        const double count = output(i, j) + (std::lower_bound(values.begin(), values.end(), x + cf) - values.begin());
        output(i, j) = -1 + count / y;
      }
    }
  }
  return output;
}

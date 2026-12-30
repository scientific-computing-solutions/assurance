// Negative binomial fit for two-group count data.
//
// The regression coefficients are known in closed form (see fit.nb), so only
// the dispersion parameter is found numerically.

#include <cpp11.hpp>

#include <cmath>
#include <stdexcept>
#include <vector>

#include "optimize.h"

namespace {

std::vector<double> exponential(const cpp11::doubles& x) {
  std::vector<double> result;
  result.reserve(x.size());
  for (const double value : x) {
    result.push_back(std::exp(value));
  }
  return result;
}

// Second derivatives of the log-likelihood with respect to the log rate. The
// information matrix needs only their sum over all patients and their sum over
// the patients in the treatment group.
struct Hessian {
  double all = 0.0;
  double treated = 0.0;
};

class NegBinData {
 public:
  NegBinData(const cpp11::doubles& count, const cpp11::doubles& flag,
             const cpp11::doubles& log_lambda, double duration)
      : count_(count),
        flag_(flag),
        log_lambda_(log_lambda),
        lambda_(exponential(log_lambda)),
        duration_(duration) {
    if (count_.size() != flag_.size()) {
      throw std::invalid_argument("count and flag mismatch");
    }
    if (log_lambda_.size() != flag_.size()) {
      throw std::invalid_argument("log_lambda and flag mismatch");
    }
    if (duration_ <= 0) {
      throw std::invalid_argument("negative duration");
    }
  }

  // Negative log-likelihood at dispersion epsilon.
  [[nodiscard]] double cost(double epsilon) const {
    const double delta = 1 / epsilon;
    if (delta <= 0) {
      return R_PosInf;
    }

    const double delta_log_delta = delta * std::log(delta);
    const double lgamma_delta = std::lgamma(delta);
    const double log_duration = std::log(duration_);

    double total = 0.0;
    for (R_xlen_t i = 0; i < count_.size(); ++i) {
      const double shift_count = count_[i] + delta;
      const double lcomb = std::lgamma(shift_count) -
                           (lgamma_delta + std::lgamma(1 + count_[i]));
      total -= count_[i] * (log_duration + log_lambda_[i]) + delta_log_delta +
               lcomb - shift_count * std::log(delta + lambda_[i] * duration_);
    }
    return total;
  }

  // Maximum likelihood estimate of the dispersion: bracket the minimum of the
  // cost by halving and doubling from start, then refine.
  [[nodiscard]] double best_dispersion(double start) const {
    double start_cost = cost(start);

    double low = 0.5 * start;
    double low_cost = cost(low);
    while (low_cost < start_cost) {
      start = low;
      start_cost = low_cost;
      low *= 0.5;
      low_cost = cost(low);
    }

    double high = 2 * start;
    double high_cost = cost(high);
    while (high_cost < start_cost) {
      start = high;
      start_cost = high_cost;
      high *= 2;
      high_cost = cost(high);
    }

    return assurance::minimize(
        [this](double epsilon) { return cost(epsilon); }, low, high);
  }

  // Covariance matrix of the intercept and treatment effect.
  [[nodiscard]] cpp11::writable::doubles_matrix<> covariance(double epsilon) const {
    const Hessian summed = hessian(1 / epsilon);
    const double t1 = -summed.all;
    const double t2 = -summed.treated;
    const double inverse_det = 1 / (t2 * (t1 - t2));

    cpp11::writable::doubles_matrix<> res(2, 2);
    res(0, 0) = t2 * inverse_det;
    res(1, 1) = t1 * inverse_det;
    res(0, 1) = -t2 * inverse_det;
    res(1, 0) = -t2 * inverse_det;
    return res;
  }

 private:
  [[nodiscard]] Hessian hessian(double delta) const {
    Hessian summed;
    for (R_xlen_t i = 0; i < count_.size(); ++i) {
      const double lambda = lambda_[i];
      const double shift_count = count_[i] + delta;
      const double shift_delta = delta + lambda * duration_;
      const double d_dlambda =
          count_[i] / lambda - shift_count * duration_ / shift_delta;
      const double d_dloglambda = lambda * d_dlambda;
      const double d2_dlambda2 =
          -count_[i] / (lambda * lambda) +
          shift_count * duration_ * duration_ / (shift_delta * shift_delta);
      const double d2_dloglambda2 =
          lambda * lambda * d2_dlambda2 + d_dloglambda;

      summed.all += d2_dloglambda2;
      summed.treated += flag_[i] * d2_dloglambda2;
    }
    return summed;
  }

  const cpp11::doubles count_;
  const cpp11::doubles flag_;
  const cpp11::doubles log_lambda_;
  const std::vector<double> lambda_;
  const double duration_;
};

}  // namespace

[[cpp11::register]]
cpp11::list fitNegBinData(cpp11::doubles coeff, cpp11::doubles count,
                          cpp11::doubles flag, cpp11::doubles log_lambda,
                          double duration) {
  using namespace cpp11::literals;

  const NegBinData data(count, flag, log_lambda, duration);
  if (coeff.size() != 1) {
    throw std::invalid_argument("Bad size for coefficients.");
  }

  cpp11::writable::doubles par{data.best_dispersion(coeff[0])};

  return cpp11::writable::list(
      {"par"_nm = par, "cov"_nm = data.covariance(par[0])});
}

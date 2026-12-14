// -*-c++-*-
#ifndef ODELIA_INTERPOLATOR_HPP
#define ODELIA_INTERPOLATOR_HPP

#include <algorithm>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>
#include <type_traits>
#include <odelia/spline.hpp>
#include <odelia/ode_util.hpp>

namespace odelia {
namespace interpolator {

// Refuses u outside [lo, hi], naming the point, how far out it fell, and the
// domain, so an out-of-domain failure is read rather than bisected: without them,
// which end was crossed and by how much is found only by instrumenting the
// callers. The caller's own identity is the one thing this layer cannot know --
// consumers that build several interpolants should catch and say which.
//
// ⚠️ Do NOT "tidy" the test into `not (u >= lo and u <= hi)`. Every comparison
// against NaN is false, so as written a non-finite `u` passes, and the read comes
// back non-finite -- which callers rely on to carry an NA input through as NA.
// Negating an in-range test turns that into a throw: it reads as a tightening and
// is a behaviour change.
inline void check_in_domain(double u, double lo, double hi) {
  if (u < lo or u > hi)
  {
    const bool below = u < lo;
    util::stop(std::string("Extrapolation disabled and evaluation point "
                           "outside of interpolated domain: u = ") +
               util::format_double(u) + " lies " +
               util::format_double(below ? lo - u : u - hi) +
               " beyond the " + (below ? "lower" : "upper") + " end of [" +
               util::format_double(lo) + ", " + util::format_double(hi) + "].");
  }
}

// The integral over [a, b] where that interval is empty or not an interval: zero
// when a == b, NaN when either bound is NaN (carried through, as a read carries
// it), and a refusal when b < a.
inline double integral_unless_ordered(double a, double b) {
  if (b < a)
  {
    util::stop("integral: the upper bound " + util::format_double(b) +
               " is below the lower bound " + util::format_double(a));
  }
  return a == b ? 0.0 : std::numeric_limits<double>::quiet_NaN();
}

// The front end every consumer names: hermite_spline<S> from spline.hpp with
// the calls the family has always made on an interpolator -- init(x, y) from
// values alone, eval with an out-of-domain refusal, deriv, min/max, r_eval --
// added on top. init(x, y) fits the natural cubic spline. Templated on the
// scalar S of the knot VALUES (knot positions stay double); `Interpolator`
// below pins S = double. A caller that has slopes
// to give uses init(x, y, m), or any of the base class's own calls.
template <typename S>
class hermite_interpolator : public hermite_spline<S> {
  using base = hermite_spline<S>;
public:
  using base::init;   // init(x, y, m): a slope at each knot, supplied

  // From values alone: the natural cubic spline's own knot slopes, so the
  // interpolant is the natural cubic spline odelia has always read here.
  void init(const std::vector<double> &x_, const std::vector<S> &y_) {
    util::check_length(y_.size(), x_.size());
    if (x_.size() < 3)
    {
      util::stop("insufficient number of points");
    }
    check_sorted(x_);
    base::init(x_, y_, natural_slopes<S>(x_, y_));
  }

  // Support for adding points in turn, then initialise(). Assumes increasing x.
  void add_point(double xi, S yi) {
    pending_x.push_back(xi);
    pending_y.push_back(yi);
  }
  void initialise() {
    init(pending_x, pending_y);
    pending_x.clear();
    pending_y.clear();
  }

  // Remove all the contents, being ready to be refilled.
  void clear() {
    pending_x.clear();
    pending_y.clear();
    *static_cast<base*>(this) = base();
  }

  // Compute the value of the interpolated function at point `x=u`
  S eval(double u) const {
    check_active();
    if (not extrapolate)
    {
      check_in_domain(u, min(), max());
    }
    return base::eval(u);
  }

  // eval() without its checks: no domain refusal and no initialisation check, so
  // reading an empty interpolator is undefined. For hot loops whose caller has
  // already bounded u.
  //
  // Any scalar, not double only: a caller reading at an ACTIVE position needs the
  // query's own derivative to reach the value, and the backend's eval carries it.
  // A plain number takes the unchecked read.
  template <typename U>
  S operator()(const U& u) const {
    if constexpr (std::is_arithmetic_v<U>) {
      return base::eval_unchecked(static_cast<double>(u));
    } else {
      return base::eval(u);
    }
  }

  // Analytic first derivative dy/du at u (exact derivative of the interpolating
  // polynomial). Useful for exact/smooth gradients.
  S deriv(double u) const {
    check_active();
    return base::slope(u);
  }

  // The exact integral of what eval() reads, over [a, b]: per span, the closed
  // form h (y0 + y1) / 2 + h^2 (m0 - m1) / 12, or the integral of the Hermite
  // basis over the part of a span that [a, b] covers; beyond the knots, the end
  // line eval() extends. Summed in long double. Refuses a bound outside the knots
  // unless extrapolating, as eval() does. Double knot data only: an integral at an
  // active scalar is not needed by any reader and is not offered.
  double integral(double a, double b) const {
    static_assert(std::is_arithmetic_v<S>,
                  "hermite_interpolator::integral is taken in double only.");
    check_active();
    if (not extrapolate)
    {
      check_in_domain(a, min(), max());
      check_in_domain(b, min(), max());
    }
    if (!(a < b))
    {
      return integral_unless_ordered(a, b);
    }
    const std::vector<double>& x = this->knots();
    const std::vector<S>& y = this->values();
    const std::vector<S>& m = this->slopes();
    const std::size_t n = x.size();
    // The integral of the end line through (x[k], y[k]) with slope m[k] over [p, q].
    auto line = [&](std::size_t k, double p, double q) {
      return (q - p) * (y[k] + m[k] * ((p + q) / 2 - x[k]));
    };
    // The Hermite basis integrated from the span's start to its local coordinate t,
    // times h, so that a span's piece is the difference of two of these.
    auto upto = [&](std::size_t k, double t) {
      const double h = x[k + 1] - x[k], t2 = t * t, t3 = t2 * t, t4 = t3 * t;
      return h * (y[k] * (t - t3 + t4 / 2) +
                  h * m[k] * (t2 / 2 - 2 * t3 / 3 + t4 / 4) +
                  y[k + 1] * (t3 - t4 / 2) + h * m[k + 1] * (t4 / 4 - t3 / 3));
    };
    auto piece = [&](double p, double q) {
      const double mid = (p + q) / 2;
      if (mid < x.front()) return line(0, p, q);
      if (mid > x.back()) return line(n - 1, p, q);
      const std::size_t k = std::min<std::size_t>(
        std::upper_bound(x.begin(), x.end(), mid) - x.begin() - 1, n - 2);
      const double h = x[k + 1] - x[k];
      if (p == x[k] && q == x[k + 1])
      {
        return h * (y[k] + y[k + 1]) / 2 + h * h * (m[k] - m[k + 1]) / 12;
      }
      return upto(k, (q - x[k]) / h) - upto(k, (p - x[k]) / h);
    };
    long double total = 0.0;
    double from = a;
    for (auto k = std::upper_bound(x.begin(), x.end(), a); k != x.end() && *k < b;
         ++k)
    {
      total += piece(from, *k);
      from = *k;
    }
    total += piece(from, b);
    return static_cast<double>(total);
  }

  // These are chosen so that if a Interpolator is empty, functions
  // looking to see if they will fall outside of the covered range will
  // always find they do.  This is the same principle as R's
  // range(numeric(0)) -> c(Inf, -Inf)
  double min() const {
    return this->size() > 0 ? this->knots().front()
                            : std::numeric_limits<double>::infinity();
  }

  double max() const {
    return this->size() > 0 ? this->knots().back()
                            : -std::numeric_limits<double>::infinity();
  }

  void set_extrapolate(bool e) {
    extrapolate = e;
  }

  std::vector<double> get_x() const {
    return this->knots();
  }

  std::vector<S> get_y() const {
    return this->values();
  }

  // Compute the value of the interpolated function at a vector of
  // points `x=u`, returning a vector of the same length.
  std::vector<S> r_eval(std::vector<double> u) const {
    check_active();
    auto ret = std::vector<S>();
    ret.reserve(u.size());
    for (auto const &x : u)
    {
      ret.push_back(eval(x));
    }
    return ret;
  }

private:
  static void check_sorted(const std::vector<double> &x) {
    // https://stackoverflow.com/questions/17769114/stdis-sorted-and-strictly-less-comparison
    if (not std::is_sorted(x.begin(), x.end(), std::less_equal<double>()))
    {
      util::stop("spline control points must be unique and in ascending order");
    }
  }

  void check_active() const {
    if (this->size() == 0)
    {
      util::stop("Interpolator not initialised -- cannot evaluate");
    }
  }

  std::vector<double> pending_x;
  std::vector<S> pending_y;
  bool extrapolate = true;
};

// A piecewise-linear interpolant: straight between knots and exact at them.
// Beyond the knots, when extrapolating, it holds the end values, as R's
// approx(rule = 2) does, where hermite_interpolator extends the end span's line.
//
// Its slope jumps at every interior knot. A solve that reads it inside a
// right-hand side should therefore have the knots as step boundaries (stop times,
// or a schedule through them): a kink inside a step costs the stepper its order,
// and error control spends steps chasing it.
//
// Reads take a double position. The slope at a knot has no single value, so a
// read that carried the position's own derivative would carry a one-sided slope
// there; none is offered.
class linear_interpolator {
public:
  // At least two knots, strictly ascending.
  void init(const std::vector<double> &x_, const std::vector<double> &y_) {
    util::check_length(y_.size(), x_.size());
    if (x_.size() < 2)
    {
      util::stop("insufficient number of points");
    }
    for (std::size_t i = 1; i < x_.size(); ++i)
    {
      if (!(x_[i] > x_[i - 1]))
      {
        util::stop("control points must be unique and in ascending order");
      }
    }
    x = x_;
    y = y_;
  }

  double eval(double u) const {
    check_active();
    if (not extrapolate)
    {
      check_in_domain(u, min(), max());
    }
    return value_at(u);
  }

  // dy/du at u, taken from the right: at an interior knot, the slope of the span
  // that starts there. Beyond the knots it is zero, the slope of the end value held
  // there, and at the last knot zero when extrapolating and the last span's slope
  // when not, as nothing lies to the right of it then. Refuses u outside the knots
  // unless extrapolating, as eval() does; hermite_interpolator::deriv() does not
  // refuse, and reads the end line beyond the knots.
  double deriv(double u) const {
    check_active();
    if (not extrapolate)
    {
      check_in_domain(u, min(), max());
    }
    if (!util::is_finite(u))
    {
      return u == u ? 0.0 : u;
    }
    if (u < x.front() || (u >= x.back() && extrapolate))
    {
      return 0.0;
    }
    const std::size_t k = u >= x.back() ? x.size() - 2 : span_of(u);
    return (y[k + 1] - y[k]) / (x[k + 1] - x[k]);
  }

  // The exact integral of what eval() reads, over [a, b]: the trapezium on the
  // knots inside [a, b], and on the two end pieces, summed in long double.
  // Refuses a bound outside the knots unless extrapolating, as eval() does.
  double integral(double a, double b) const {
    check_active();
    if (not extrapolate)
    {
      check_in_domain(a, min(), max());
      check_in_domain(b, min(), max());
    }
    if (!(a < b))
    {
      return integral_unless_ordered(a, b);
    }
    long double total = 0.0;
    double from = a, before = value_at(a);
    for (auto k = std::upper_bound(x.begin(), x.end(), a); k != x.end() && *k < b;
         ++k)
    {
      const double after = y[k - x.begin()];
      total += (*k - from) * (before + after) / 2;
      from = *k;
      before = after;
    }
    total += (b - from) * (before + value_at(b)) / 2;
    return static_cast<double>(total);
  }

  double min() const {
    return x.empty() ? std::numeric_limits<double>::infinity() : x.front();
  }
  double max() const {
    return x.empty() ? -std::numeric_limits<double>::infinity() : x.back();
  }

  void set_extrapolate(bool e) { extrapolate = e; }

  std::size_t size() const { return x.size(); }
  const std::vector<double>& knots() const { return x; }
  const std::vector<double>& values() const { return y; }

private:
  // A knot reads back its own value: the interpolation formula at the right end
  // of a span need not round to it.
  double value_at(double u) const {
    if (u <= x.front()) return y.front();
    if (u >= x.back()) return y.back();
    if (!util::is_finite(u)) return u;
    const std::size_t k = span_of(u);
    if (u == x[k]) return y[k];
    return y[k] + (y[k + 1] - y[k]) * ((u - x[k]) / (x[k + 1] - x[k]));
  }

  // The span with x[k] <= u < x[k + 1], for u strictly inside the knots.
  std::size_t span_of(double u) const {
    return static_cast<std::size_t>(
      std::upper_bound(x.begin(), x.end(), u) - x.begin() - 1);
  }

  void check_active() const {
    if (x.empty())
    {
      util::stop("Interpolator not initialised -- cannot evaluate");
    }
  }

  std::vector<double> x, y;
  bool extrapolate = true;
};

// Default interpolator (knot values in double), the type the drivers use.
using Interpolator = hermite_interpolator<double>;

}
}

#endif

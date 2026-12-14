#ifndef ODELIA_DRIVERS_H
#define ODELIA_DRIVERS_H

#include <algorithm>
#include <string>
#include <unordered_map>
#include <vector>
#include <odelia/interpolator.hpp>

namespace odelia {
namespace drivers {

// How a driver given as values alone is read between them. `natural` is the
// natural cubic spline, the default and what odelia has always read. `monotone`
// (Fritsch-Carlson) keeps every span inside the two values bracketing it, so a
// series that is never negative -- rainfall -- is never read negative between its
// points; a natural spline beside a wet day can dip below zero. `linear` reads
// straight lines between the points (interpolator::linear_interpolator), for a
// series that is itself piecewise linear and whose points a solve lands on.
//
// Beyond the points, when extrapolating, the two cubics extend the end span's
// line and `linear` holds the end values, as R's approx(rule = 2) does.
enum class Slopes { natural, monotone, linear };

// A driver: a constant, or a series read between its control points as `Slopes`
// says. Reads take and return double: no driver is read at a scalar that carries
// a derivative.
//
// is_constant(), get_x(), get_y(), slopes() and extrapolate() are everything it
// was built from: Function(get_x(), get_y(), slopes()) followed by
// set_extrapolate(extrapolate()) rebuilds a series exactly, and Function(get_y()[0])
// a constant, whose get_x() is empty.
class Function
{
public:
  Function() = default;

  Function(std::vector<double> const &x, std::vector<double> const &y,
           Slopes slopes = Slopes::natural)
    : form(slopes), is_variable(true)
  {
    if (slopes == Slopes::linear)
    {
      line.init(x, y);
    }
    else if (slopes == Slopes::monotone)
    {
      variable.init(x, y, interpolator::monotone_slopes<double>(x, y));
    }
    else
    {
      variable.init(x, y);
    }
    set_extrapolate(false);
  }

  Function(double k)
  {
    constant = k;
    is_variable = false;
  }

  double evaluate(double u) const
  {
    if (!is_variable)
    {
      return constant;
    }
    return form == Slopes::linear ? line.eval(u) : variable.eval(u);
  }

  std::vector<double> evaluate_range(const std::vector<double> &u) const
  {
    if (!is_variable)
    {
      return std::vector<double>(u.size(), constant);
    }
    if (form != Slopes::linear)
    {
      return variable.r_eval(u);
    }
    std::vector<double> ret;
    ret.reserve(u.size());
    for (const double v : u)
    {
      ret.push_back(line.eval(v));
    }
    return ret;
  }

  // d(value)/du at u. A constant's is zero. A linear series takes the slope from
  // the right and refuses u outside the points unless extrapolating, see
  // linear_interpolator::deriv; the cubics do not refuse, and read the end line
  // beyond the points.
  double deriv(double u) const
  {
    if (!is_variable)
    {
      return 0.0;
    }
    return form == Slopes::linear ? line.deriv(u) : variable.deriv(u);
  }

  // The exact integral of what evaluate() reads, over [from, to].
  double integral(double from, double to) const
  {
    if (!is_variable)
    {
      return from < to ? constant * (to - from)
                       : interpolator::integral_unless_ordered(from, to);
    }
    return form == Slopes::linear ? line.integral(from, to)
                                  : variable.integral(from, to);
  }

  void set_extrapolate(bool extrapolate)
  {
    extrapolate_ = extrapolate;
    variable.set_extrapolate(extrapolate);
    line.set_extrapolate(extrapolate);
  }

  bool is_constant() const { return !is_variable; }
  Slopes slopes() const { return form; }
  bool extrapolate() const { return extrapolate_; }
  std::vector<double> get_x() const
  {
    if (!is_variable)
    {
      return {};
    }
    return form == Slopes::linear ? line.knots() : variable.knots();
  }
  std::vector<double> get_y() const
  {
    if (!is_variable)
    {
      return {constant};
    }
    return form == Slopes::linear ? line.values() : variable.values();
  }

  // The control points in (from, to) where the series changes from one piece to
  // the next: all but those between two constant spans.
  std::vector<double> knots(double from, double to) const
  {
    std::vector<double> out;
    if (!is_variable)
    {
      return out;
    }
    const bool linear = form == Slopes::linear;
    const std::vector<double>& x = linear ? line.knots() : variable.knots();
    const std::vector<double>& y = linear ? line.values() : variable.values();
    const std::vector<double>& m = variable.slopes();
    auto constant = [&](std::size_t i) {
      return y[i] == y[i + 1] && (linear || (m[i] == 0.0 && m[i + 1] == 0.0));
    };
    for (auto i = static_cast<std::size_t>(
           std::upper_bound(x.begin(), x.end(), from) - x.begin());
         i < x.size() && x[i] < to; ++i)
    {
      if (!(i > 0 && i + 1 < x.size() && constant(i - 1) && constant(i)))
      {
        out.push_back(x[i]);
      }
    }
    return out;
  }

private:
  interpolator::Interpolator variable;
  interpolator::linear_interpolator line;
  Slopes form = Slopes::natural;
  double constant = 0.0;
  bool is_variable = false;
  bool extrapolate_ = false;
};

class Drivers {
  
public:
  // this will override any previously defined drivers with the same name
  void set_constant(std::string driver_name, double k) {
   
    if (drivers.find(driver_name) != drivers.end()) 
    {
      drivers.erase(driver_name);
    }
    drivers.insert({driver_name, drivers::Function(k)});
  }

  // initialise driver with x, y control points; `slopes` says how it is read
  // between them (see Slopes)
  void set_variable(std::string driver_name, std::vector<double> const &x,
                    std::vector<double> const &y,
                    Slopes slopes = Slopes::natural) {
    if (drivers.find(driver_name) != drivers.end())
    {
      drivers.erase(driver_name);
    }
    drivers.insert({driver_name, drivers::Function(x, y, slopes)});
  }

  void set_extrapolate(std::string driver_name, bool extrapolate) {
    drivers.at(driver_name).set_extrapolate(extrapolate);
  }

  // evaluate/query interpolated spline for driver at point u, return s(x), where s is interpolated function
  double evaluate(std::string driver_name, double x) const {

    return drivers.at(driver_name).evaluate(x);
  }

  // evaluate/query interpolated spline for driver at vector of points, return vector of values
  std::vector<double> evaluate_range(std::string driver_name, std::vector<double> x) const {
    return drivers.at(driver_name).evaluate_range(x);
  }

  // d(value)/du at x; see Function::deriv.
  double deriv(const std::string& driver_name, double x) const {
    return drivers.at(driver_name).deriv(x);
  }

  // The integral over [from, to]; see Function::integral.
  double integral(const std::string& driver_name, double from, double to) const {
    return drivers.at(driver_name).integral(from, to);
  }

  // The driver's knots in (from, to); see Function::knots.
  std::vector<double> knots(const std::string& driver_name, double from,
                            double to) const {
    return drivers.at(driver_name).knots(from, to);
  }

  // returns the name of each active driver - useful for R output
  std::vector<std::string> get_names() const {
    auto ret = std::vector<std::string>();
    for (auto const &driver: drivers) {
      ret.push_back(driver.first);
    }
    return ret;
  }

  void clear() {
    drivers.clear();
  }

  // Get pointer to Function for repeated use (returns nullptr if not found)
  const Function *get_function_ptr(const std::string &driver_name) const
  {
    auto it = drivers.find(driver_name);
    if (it != drivers.end())
    {
      return &(it->second);
    }
    return nullptr;
  }

private:
  std::unordered_map <std::string, drivers::Function> drivers;
};
}

}

#endif //ODELIA_DRIVERS_H

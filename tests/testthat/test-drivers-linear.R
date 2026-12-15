# Tests for the linear form of a driver (Slopes::linear), and for the exact
# integral and derivative every driver offers.

x_lin <- c(0, 1, 3, 4, 7)
y_lin <- c(1, 3, -1, -1, 2)

linear_driver <- function(extrapolate = FALSE) {
  drv <- Drivers$new()
  drv$set_variable("f", x_lin, y_lin, slopes = "linear")
  drv$set_extrapolate("f", extrapolate)
  drv
}

test_that("a linear driver is exact at its knots and straight between them", {
  drv <- linear_driver()
  expect_identical(drv$evaluate_range("f", x_lin), y_lin)
  expect_equal(drv$evaluate_range("f", c(0.25, 2, 3.5, 5.5)),
               c(1.5, 1, -1, 0.5))
  u <- seq(0, 7, length.out = 301)
  expect_equal(drv$evaluate_range("f", u), approx(x_lin, y_lin, u)$y,
               tolerance = 1e-15)
})

test_that("a linear driver refuses outside its knots, or holds the end values", {
  drv <- linear_driver()
  expect_error(drv$evaluate("f", -0.1), "outside of interpolated domain")
  expect_error(drv$evaluate("f", 7.1), "outside of interpolated domain")
  expect_identical(drv$evaluate("f", 7), 2)

  drv$set_extrapolate("f", TRUE)
  u <- c(-5, -1e-9, 7 + 1e-9, 100)
  expect_identical(drv$evaluate_range("f", u), c(1, 1, 2, 2))
  expect_identical(drv$evaluate_range("f", u),
                   approx(x_lin, y_lin, u, rule = 2)$y)
  # The cubics extend the end span's line instead.
  drv$set_variable("g", x_lin, y_lin)
  drv$set_extrapolate("g", TRUE)
  expect_false(drv$evaluate("g", 9) == drv$evaluate("g", 7))
})

test_that("a linear driver's derivative is its segment's slope, from the right at a kink", {
  drv <- linear_driver()
  expect_identical(drv$deriv("f", c(0.5, 2, 3.5, 5)), c(2, -2, 0, 1))
  # At each interior knot, the slope of the span that starts there.
  expect_identical(drv$deriv("f", c(0, 1, 3, 4)), c(2, -2, 0, 1))
  # At the last knot nothing lies to the right within the domain.
  expect_identical(drv$deriv("f", 7), 1)
  expect_error(drv$deriv("f", 7.5), "outside of interpolated domain")
  expect_error(drv$deriv("f", -0.5), "outside of interpolated domain")
  # NA and NaN come back as themselves, as a read carries them.
  expect_identical(drv$evaluate("f", NA_real_), NA_real_)
  expect_identical(drv$deriv("f", NA_real_), NA_real_)
  expect_identical(drv$evaluate("f", NaN), NaN)
  expect_identical(drv$deriv("f", NaN), NaN)

  drv$set_extrapolate("f", TRUE)
  expect_identical(drv$deriv("f", c(-1, 7, 8)), c(0, 0, 0))
  expect_identical(drv$deriv("f", 0), 2)
  expect_identical(drv$deriv("f", NA_real_), NA_real_)
})

test_that("a linear driver integrates exactly", {
  drv <- linear_driver()
  # Spans: (1 + 3) / 2, 2 (3 - 1) / 2, -1, 3 (-1 + 2) / 2.
  expect_identical(drv$integral("f", 0, 7), 2 + 2 - 1 + 1.5)
  # Both bounds inside a span, and across spans from inside one.
  expect_equal(drv$integral("f", 0.25, 0.75), 0.5 * (1.5 + 2.5) / 2)
  expect_equal(drv$integral("f", 0.5, 3.5), 0.5 * (2 + 3) / 2 + 2 - 0.5)
  expect_equal(drv$integral("f", 2, 5.5), (1 + -1) / 2 + -1 + 1.5 * (-1 + 0.5) / 2)
  expect_identical(drv$integral("f", 2, 2), 0)
  expect_identical(drv$integral("f", NA_real_, 2), NA_real_)
  expect_identical(drv$integral("f", 2, NA_real_), NA_real_)
  expect_error(drv$integral("f", 3, 2), "below the lower bound")
  expect_error(drv$integral("f", -1, 2), "outside of interpolated domain")
  # Each bound is checked as a read is, so one outside the knots is refused
  # even when the other is NA.
  expect_error(drv$integral("f", NA_real_, 100), "outside of interpolated domain")
  expect_error(drv$integral("f", -1, NA_real_), "outside of interpolated domain")
  expect_error(drv$integral("f", 2, 8), "outside of interpolated domain")

  drv$set_extrapolate("f", TRUE)
  expect_identical(drv$integral("f", -2, 0), 2)
  expect_identical(drv$integral("f", 7, 10), 6)
  expect_equal(drv$integral("f", -2, 10), 2 + 4.5 + 6)
  # Both bounds beyond the same end: the end value held.
  expect_identical(drv$integral("f", -5, -2), 3)
  expect_identical(drv$integral("f", 8, 10), 4)
  expect_error(drv$integral("f", 10, 7), "below the lower bound")
})

test_that("a linear driver on two points, the fewest it takes, reads and integrates", {
  drv <- Drivers$new()
  drv$set_variable("f", c(0, 1), c(2, 5), slopes = "linear")
  expect_identical(drv$evaluate_range("f", c(0, 0.5, 1)), c(2, 3.5, 5))
  expect_identical(drv$deriv("f", c(0, 0.5, 1)), c(3, 3, 3))
  expect_identical(drv$integral("f", 0, 1), 3.5)
  expect_identical(drv$integral("f", 0.5, 1), 2.125)
})

test_that("the cubic drivers integrate what they read", {
  x <- c(0, 0.7, 1.5, 3, 4.2, 6)
  y <- c(0, 2, 0.5, 0.5, 4, 1)
  for (slopes in c("natural", "monotone")) {
    drv <- Drivers$new()
    drv$set_variable("f", x, y, slopes = slopes)
    drv$set_extrapolate("f", TRUE)
    f <- function(u) drv$evaluate_range("f", u)
    for (b in list(c(0, 6), c(0.2, 0.5), c(1, 5.1), c(-1, 7), c(-2, -1),
                   c(7, 8))) {
      expect_equal(drv$integral("f", b[1], b[2]),
                   integrate(f, b[1], b[2], subdivisions = 1000L,
                             rel.tol = 1e-13)$value,
                   tolerance = 1e-11, info = paste(slopes, b[1], b[2]))
    }
    # A short interval keeps its relative accuracy: inside the curved span
    # [3, 4.2], and straddling the knot at 4.2. Compared per unit width, so the
    # tolerance stays relative however small the integral.
    for (w in c(1e-6, 1e-9, 1e-12)) {
      for (a in c(3.5, 4.2 - w / 2)) {
        expect_equal(drv$integral("f", a, a + w) / w,
                     integrate(f, a, a + w, rel.tol = 1e-14)$value / w,
                     tolerance = 1e-13, info = paste(slopes, w, a))
      }
    }
    # Each span in closed form, h (y0 + y1) / 2 + h^2 (m0 - m1) / 12.
    h <- diff(x)
    m <- drv$deriv("f", x)
    expect_equal(drv$integral("f", 0, 6),
                 sum(h * (head(y, -1) + y[-1]) / 2 +
                       h^2 * (head(m, -1) - m[-1]) / 12),
                 tolerance = 1e-14)
  }
  drv <- Drivers$new()
  drv$set_variable("f", x, y)
  expect_error(drv$integral("f", -1, 2), "outside of interpolated domain")
  expect_identical(drv$integral("f", 2, 2), 0)
  expect_error(drv$integral("f", 3, 2), "below the lower bound")
  expect_identical(drv$integral("f", NA_real_, 2), NA_real_)

  drv$set_constant("k", 2.5)
  expect_identical(drv$integral("k", 1, 3), 5)
  expect_identical(drv$deriv("k", 1), 0)
  expect_error(drv$integral("k", 3, 1), "below the lower bound")
  expect_identical(drv$integral("k", NA_real_, 1), NA_real_)
})

test_that("a driver rebuilt from its recipe is the same driver", {
  x <- c(0, 0.7, 1.5, 3, 4.2, 6)
  y <- c(0, 2, 0.5, 0.5, 4, 1)
  u <- seq(-1, 7, length.out = 97)
  for (slopes in c("natural", "monotone", "linear")) {
    drv <- Drivers$new()
    drv$set_variable("f", x, y, slopes = slopes)
    drv$set_extrapolate("f", TRUE)
    recipe <- drv$get_recipe("f")
    expect_identical(recipe, list(x = x, y = y, slopes = slopes,
                                  extrapolate = TRUE))

    rebuilt <- Drivers$new()
    rebuilt$set_variable("f", recipe$x, recipe$y, slopes = recipe$slopes)
    rebuilt$set_extrapolate("f", recipe$extrapolate)
    expect_identical(rebuilt$evaluate_range("f", u), drv$evaluate_range("f", u))
    expect_identical(rebuilt$deriv("f", u), drv$deriv("f", u))
  }
  drv$set_constant("k", 3)
  expect_identical(drv$get_recipe("k"), list(value = 3))
  expect_error(drv$get_recipe("missing"), "No driver named")
  expect_error(drv$set_variable("f", x, y, slopes = "cubic"), "Unknown slopes")
  expect_error(drv$set_variable("g", 1, 1, slopes = "linear"),
               "insufficient number of points")
  expect_error(drv$set_variable("g", c(0, 1, 1, 2), 1:4, slopes = "linear"),
               "unique and in ascending order")
  expect_error(drv$set_variable("g", c(0, 1, Inf), 1:3, slopes = "linear"),
               "must be finite")
  expect_error(drv$set_variable("g", c(-Inf, 0, 1), 1:3, slopes = "linear"),
               "must be finite")

  # A flat linear series with extrapolation off comes back the same, refusals
  # included.
  drv$set_variable("flat", c(0, 2, 5), c(4, 4, 4), slopes = "linear")
  recipe <- drv$get_recipe("flat")
  expect_identical(recipe, list(x = c(0, 2, 5), y = c(4, 4, 4),
                                slopes = "linear", extrapolate = FALSE))
  rebuilt <- Drivers$new()
  rebuilt$set_variable("flat", recipe$x, recipe$y, slopes = recipe$slopes)
  rebuilt$set_extrapolate("flat", recipe$extrapolate)
  expect_identical(rebuilt$evaluate_range("flat", c(0, 1, 5)), c(4, 4, 4))
  expect_error(rebuilt$evaluate("flat", 6), "outside of interpolated domain")
})

# plant's piecewise-linear birth-rate curve, as it stands in
# plant/inst/include/plant/numerics/linear_curve.h, value() and integral()
# verbatim. The linear driver replaces it, so the two must read the same.
compile_plant_linear_curve <- function() {
  withr::local_envvar(PKG_CPPFLAGS = odelia_cppflags(odelia_include_dir()))
  Rcpp::sourceCpp(code = '
    // [[Rcpp::plugins(cpp20)]]
    #include <Rcpp.h>
    #include <cstddef>
    #include <vector>
    #include <odelia/drivers.hpp>

    struct linear_curve {
      std::vector<double> x;
      std::vector<double> y;

      double value(double v) const {
        size_t i = 0, j = x.size() - 1;
        if (v < x[i]) return y[i];
        if (v > x[j]) return y[j];
        while (i + 1 < j) {
          const size_t ij = (i + j) / 2;
          if (v < x[ij]) j = ij; else i = ij;
        }
        if (v == x[j]) return y[j];
        if (v == x[i]) return y[i];
        return y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]));
      }

      double integral(double from, double to) const {
        if (!(to > from)) {
          return 0.0;
        }
        std::vector<double> at = {from};
        for (double k : x) {
          if (k > from && k < to) at.push_back(k);
        }
        at.push_back(to);
        long double total = 0.0;
        double before = value(at[0]);
        for (size_t k = 1; k < at.size(); ++k) {
          const double after = value(at[k]);
          total += (at[k] - at[k - 1]) * (before + after) / 2;
          before = after;
        }
        return static_cast<double>(total);
      }
    };

    // [[Rcpp::export]]
    Rcpp::List linear_against_plant(std::vector<double> x, std::vector<double> y,
                                    std::vector<double> u,
                                    std::vector<double> from,
                                    std::vector<double> to) {
      const linear_curve c{x, y};
      odelia::drivers::Function f(x, y, odelia::drivers::Slopes::linear);
      f.set_extrapolate(true);
      std::vector<double> v_plant, v_odelia, i_plant, i_odelia;
      for (double ui : u) {
        v_plant.push_back(c.value(ui));
        v_odelia.push_back(f.evaluate(ui));
      }
      for (std::size_t k = 0; k < from.size(); ++k) {
        i_plant.push_back(c.integral(from[k], to[k]));
        i_odelia.push_back(f.integral(from[k], to[k]));
      }
      return Rcpp::List::create(
        Rcpp::Named("value_plant") = v_plant,
        Rcpp::Named("value_odelia") = v_odelia,
        Rcpp::Named("integral_plant") = i_plant,
        Rcpp::Named("integral_odelia") = i_odelia);
    }
  ', env = environment(), cacheDir = tempfile())
  linear_against_plant
}

test_that("a linear driver reads as plant's linear birth-rate curve", {
  linear_against_plant <- compile_plant_linear_curve()
  set.seed(916)
  # A birth rate in the shape plant builds: constant stretches joined by short
  # ramps, on an irregular grid, and a rough series besides.
  ramps <- list(x = c(0, 4.9, 5.1, 12.3, 12.4, 30), y = c(0.2, 0.2, 1.7, 1.7, 0.6, 0.6))
  rough <- list(x = cumsum(runif(60, 0.01, 2)), y = rexp(60))
  for (s in list(ramps, rough)) {
    lo <- min(s$x) - 1
    hi <- max(s$x) + 1
    u <- c(s$x, runif(2000, lo, hi), lo, hi)
    n <- length(s$x)
    # Random bounds, then bounds on knots and bounds both beyond one end.
    from <- c(runif(500, lo, hi), s$x[-n], s$x[1], lo - 2, s$x[n] + 0.5)
    to <- c(head(from, 500) + rexp(500, 1 / (hi - lo) * 4), s$x[-1], s$x[n],
            lo - 1, hi + 3)
    got <- linear_against_plant(s$x, s$y, u, from, to)
    expect_identical(got$value_odelia, got$value_plant)
    expect_identical(got$integral_odelia, got$integral_plant)
  }
})

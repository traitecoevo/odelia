# Drivers R6 Class

R6 wrapper for external forcing data (drivers)

## Public fields

- `ptr`:

  External pointer to the underlying C++ Drivers object.

## Methods

### Public methods

- [`Drivers$new()`](#method-Drivers-initialize)

- [`Drivers$set_constant()`](#method-Drivers-set_constant)

- [`Drivers$set_variable()`](#method-Drivers-set_variable)

- [`Drivers$set_extrapolate()`](#method-Drivers-set_extrapolate)

- [`Drivers$evaluate()`](#method-Drivers-evaluate)

- [`Drivers$evaluate_range()`](#method-Drivers-evaluate_range)

- [`Drivers$deriv()`](#method-Drivers-deriv)

- [`Drivers$integral()`](#method-Drivers-integral)

- [`Drivers$get_recipe()`](#method-Drivers-get_recipe)

- [`Drivers$get_names()`](#method-Drivers-get_names)

- [`Drivers$clear()`](#method-Drivers-clear)

- [`Drivers$clone()`](#method-Drivers-clone)

------------------------------------------------------------------------

### `Drivers$new()`

Initialize a \`Drivers\` instance.

#### Usage

    Drivers$new()

------------------------------------------------------------------------

### `Drivers$set_constant()`

Set a constant driver value.

#### Usage

    Drivers$set_constant(name, value)

#### Arguments

- `name`:

  Driver variable name.

- `value`:

  Constant driver value.

------------------------------------------------------------------------

### `Drivers$set_variable()`

Set a variable driver from paired vectors.

#### Usage

    Drivers$set_variable(name, x, y, slopes = "natural")

#### Arguments

- `name`:

  Driver variable name.

- `x`:

  Numeric vector of input coordinates (e.g., time).

- `y`:

  Numeric vector of values corresponding to \`x\`.

- `slopes`:

  How a variable driver is read between its points: \`"natural"\`
  (natural cubic spline, the default), \`"monotone"\` (Fritsch-Carlson
  cubic, never leaving the two values bracketing a span) or \`"linear"\`
  (straight lines). Beyond the points, when extrapolating, the cubics
  extend the end span's line and \`"linear"\` holds the end values, as
  \`approx(rule = 2)\` does. A linear driver has a kink at every point,
  so a solve that reads it should stop at the points.

------------------------------------------------------------------------

### `Drivers$set_extrapolate()`

Configure extrapolation behavior for a driver.

#### Usage

    Drivers$set_extrapolate(name, extrapolate)

#### Arguments

- `name`:

  Driver variable name.

- `extrapolate`:

  Logical flag controlling extrapolation beyond data range.

------------------------------------------------------------------------

### `Drivers$evaluate()`

Evaluate a driver at one input value.

#### Usage

    Drivers$evaluate(name, x)

#### Arguments

- `name`:

  Driver variable name.

- `x`:

  Numeric vector of input coordinates (e.g., time).

------------------------------------------------------------------------

### `Drivers$evaluate_range()`

Evaluate a driver over a vector of input values.

#### Usage

    Drivers$evaluate_range(name, x)

#### Arguments

- `name`:

  Driver variable name.

- `x`:

  Numeric vector of input coordinates (e.g., time).

------------------------------------------------------------------------

### `Drivers$deriv()`

The derivative of a driver at each input value. A linear driver's is
taken from the right of a point, is zero beyond the points, and refuses
an input outside them unless extrapolating.

#### Usage

    Drivers$deriv(name, x)

#### Arguments

- `name`:

  Driver variable name.

- `x`:

  Numeric vector of input coordinates (e.g., time).

------------------------------------------------------------------------

### `Drivers$integral()`

The exact integral of a driver from \`from\` to \`to\`.

#### Usage

    Drivers$integral(name, from, to)

#### Arguments

- `name`:

  Driver variable name.

- `from, to`:

  Bounds of an integral.

------------------------------------------------------------------------

### `Drivers$get_recipe()`

What a driver was built from: \`list(value = )\` for a constant,
\`list(x = , y = , slopes = , extrapolate = )\` for a series. Passing
these back to \`set_constant()\`, or to \`set_variable()\` and
\`set_extrapolate()\`, rebuilds it exactly.

#### Usage

    Drivers$get_recipe(name)

#### Arguments

- `name`:

  Driver variable name.

------------------------------------------------------------------------

### `Drivers$get_names()`

Return names of configured drivers.

#### Usage

    Drivers$get_names()

------------------------------------------------------------------------

### `Drivers$clear()`

Remove all configured drivers.

#### Usage

    Drivers$clear()

------------------------------------------------------------------------

### `Drivers$clone()`

The objects of this class are cloneable with this method.

#### Usage

    Drivers$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

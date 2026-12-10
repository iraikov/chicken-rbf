# rbf: Radial Basis Function Interpolation for CHICKEN Scheme

CHICKEN Scheme bindings to John Burkardt's `rbf_interp_nd` routines.
Given values of a function at scattered points in any number of
dimensions, the library builds an interpolant: a weighted sum of
radial basis functions that passes exactly through the given
values. The interpolant can then be evaluated at new points.

## Features

- **Four basis functions**: multiquadric, inverse multiquadric, thin-plate spline and Gaussian
- **Exact interpolation**: the interpolant reproduces the data values at the data points
- **Robust solve**: the weights come from a singular value decomposition (SVD) of the interpolation matrix
- **Recoverable errors**: when the SVD does not converge, `make-interpolant` signals an `(exn rbf)` condition
- **SRFI-4 data**: points and values are passed as `f64vector` objects

## Installation

rbf requires CHICKEN 6 and a C++ compiler.

```bash
chicken-install rbf
```

To build from source and run the tests:

```bash
git clone https://github.com/iraikov/chicken-rbf.git
cd chicken-rbf
chicken-install -test
```

## Quick Start

Interpolate `sin(x)` from 21 samples on [0, 2 pi], then evaluate the
interpolant between the samples:

```scheme
(import scheme (chicken base) srfi-1 srfi-4 rbf)

;; Sample sin(x) at 21 evenly spaced points on [0, 2 pi].
(define n 21)
(define h (/ (* 2. 3.141592653589793) (- n 1)))
(define xd (list->f64vector (list-tabulate n (lambda (i) (* i h)))))
(define fd (list->f64vector (map sin (f64vector->list xd))))

;; Multiquadric basis, dimension 1, scale 1.0.
(define ip (make-interpolant 'mq 1 1.0 xd fd))

;; Evaluate at three new points.
(eval-interpolant ip (f64vector (* 0.5 h) (* 1.5 h) 3.0))
;; => #f64(0.155163957579816 0.454458869487564 0.141136386561657)
;; sin at the same points:
;;    #f64(0.156434465040231 0.453990499739547 0.141120008059867)
```

### Point Layout

Points are stored point by point in one flat `f64vector`. For `m`
dimensions and `n` points, the vector has `m * n` elements:

```
(x1 y1 z1  x2 y2 z2  ...  xn yn zn)      ; m = 3
```

The function values are a separate `f64vector` of length `n`, in the
same point order.

```scheme
;; Four points in the plane and the values of f(x, y) = x + y there.
(define xd (f64vector 0. 0.  1. 0.  0. 1.  1. 1.))
(define fd (f64vector 0. 1.  1. 2.))
(define ip (make-interpolant 'ga 2 1.0 xd fd))
```

### Handling a Failed Solve

```scheme
(import (chicken condition))

(condition-case (make-interpolant 'ga 1 4. xd fd)
  (e (exn rbf)
     ;; The DSVDC error flag; nonzero means the SVD did not converge.
     (get-condition-property e 'rbf 'info)))
```

## Basis Functions

Each basis is a function of the distance `r` between two points and
the scale `r0` passed to `make-interpolant`.

| Symbol | Alias | Basis | phi(r) |
|--------|-------|-------|--------|
| `'mq`  | `'multiquadratic` | multiquadric | `sqrt(r^2 + r0^2)` |
| `'imq` | `'inverse-multiquadratic` | inverse multiquadric | `1 / sqrt(r^2 + r0^2)` |
| `'tp`  | `'thin-plate` | thin-plate spline | `r^2 log(r / r0)`, and 0 at r = 0 |
| `'ga`  | `'gaussian` | Gaussian | `exp(-r^2 / (2 r0^2))` |

### Choosing the Scale

The scale `r0` has a large effect on the result. It should be larger
than the typical distance between neighbouring points, and smaller
than the largest distance between any two points.

- Too small, and the Gaussian and inverse multiquadric interpolants fall back towards zero between the points.
- Too large, and the interpolation matrix becomes nearly singular. This matters most for the Gaussian basis, where the SVD may then fail to converge.

The same scale applies to every coordinate. If the coordinates have
very different ranges, rescale them to comparable ranges first.

## API Reference

```scheme
(make-interpolant basis m scale xpoints ypoints) -> interpolant
```

Computes the weights of an interpolant and returns it as an opaque
record.

- `basis`: one of the symbols in the table above
- `m`: the spatial dimension, a positive integer
- `scale`: the scale `r0`, a positive real number
- `xpoints`: `f64vector` of `m * n` coordinates, in the point layout above
- `ypoints`: `f64vector` of `n` function values

Errors:

- An unknown `basis` signals an error.
- If `ypoints` does not have one value per point, an assertion fails.
- If the SVD does not converge, the procedure signals a composite condition of kinds `exn` and `rbf`. The `rbf` part has the property `info`, the nonzero error flag of the LINPACK routine DSVDC.

The interpolant keeps a reference to `xpoints` and does not copy it.
Do not modify `xpoints` after the call.

```scheme
(eval-interpolant interpolant ipoints) -> f64vector
```

Evaluates the interpolant at the points in `ipoints`, an `f64vector`
of `m * k` coordinates in the same layout. Returns a new `f64vector`
of `k` values. The length of `ipoints` must be a multiple of `m`.

## Examples

`examples/grid-interp.scm` samples a function of two variables on a
coarse grid, interpolates it, and writes the true values, the
interpolated values and the error on a fine grid as CSV. It needs the
`tabular` egg.

```bash
csi -s examples/grid-interp.scm ga grid-ga.csv
```

The arguments are the basis (default `ga`), the output file (default
standard output) and an optional number of extra rings of training
points outside the domain. Training points outside the domain reduce
the error near its edges.

`examples/plot-grid-interp.py` plots these CSV files with pandas and
matplotlib:

```bash
python examples/plot-grid-interp.py . mq imq tp ga
```

## Performance Notes

- `make-interpolant` builds a dense `n` by `n` matrix and factors it with an SVD. Time grows as `n^3`, and peak memory is about `32 n^2` bytes: about 128 MB for 2000 points.
- `eval-interpolant` takes time proportional to `k * n * m` for `k` evaluation points and needs only two scratch arrays of length `n`.
- For large data sets, compile the calling code with `csc`. Loops written in `csi` are much slower than the compiled routines they call.

## Limitations

- The interpolant passes exactly through every data value, so noise in the data is reproduced. There is no smoothing term.
- The interpolant has no added polynomial term. Away from the data points, it does not reproduce constant or linear functions exactly.
- One scale applies to every dimension.
- The library provides no derivatives of the interpolant and no error estimates.
- The cost of the dense solve limits the number of data points to a few thousand.

## License

GPL-3 - see the LICENSE file for details.

The bundled C++ routines (`rbf_interp_nd.cpp`, `r8lib.cpp`) are by
John Burkardt and are distributed under the GNU LGPL.

## Acknowledgments

- John Burkardt, [rbf_interp_nd](https://people.sc.fsu.edu/~jburkardt/cpp_src/rbf_interp_nd/rbf_interp_nd.html): the interpolation routines this egg binds
- William Press, Saul Teukolsky, William Vetterling and Brian Flannery, *Numerical Recipes: The Art of Scientific Computing*, third edition, Cambridge University Press, 2007, section 3.7.1: the method the routines follow

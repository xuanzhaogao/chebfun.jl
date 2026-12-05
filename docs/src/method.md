# Method

Chebfun makes numerical operations on functions look like operations on
vectors and matrices. Its central representation is a finite series
chosen to resolve the function on its domain. See Battles and Trefethen,
*An Extension of MATLAB to Continuous Functions and Operators* (2004), and
Driscoll, Hale, and Trefethen (eds.), *Chebfun Guide* (2014).
[Paper](https://doi.org/10.1137/S1064827503430126) ·
[Guide](https://www.chebfun.org/docs/guide/).

## Interpolants and adaptive construction

For a smooth nonperiodic function on `[a,b]`, map `x` to
``s=(2x-a-b)/(b-a)`` and interpolate in Chebyshev polynomials. The
default second-kind grid includes the endpoints and clusters near them.

```math
p_n(x)=\sum_{k=0}^{n} c_k T_k(s),\qquad
T_k(\cos\theta)=\cos(k\theta),\qquad
s_j=\cos(j\pi/n).
```

For periodic data, use a Fourier interpolant on a uniform grid with one
sample per distinct point in a period. The constructor refines the grid
and examines the coefficient tail. The chopping algorithm looks for a
plateau in the running maximum of tail magnitudes and selects a cutoff
near the requested accuracy. A piecewise representation can resolve
separate smooth intervals. See Trefethen, *Approximation Theory and
Approximation Practice*, extended edition (2019), Wright, Javed,
Montanelli, and Trefethen, *Extension of Chebfun to Periodic Functions*
(2015), and Aurentz and Trefethen, *Chopping a Chebyshev Series* (2017).
[Book](https://people.maths.ox.ac.uk/trefethen/ATAP/) ·
[Periodic functions](https://arxiv.org/abs/1511.00166) ·
[Chopping](https://doi.org/10.1145/2998442).

## Evaluation, transforms, and roots

Barycentric evaluation forms an interpolant directly from samples
``f_j`` and barycentric weights ``w_j``.

```math
p(s)=\frac{\sum_j w_j f_j/(s-s_j)}{\sum_j w_j/(s-s_j)}.
```

At a node, use the sample itself. For Chebyshev coefficients, Clenshaw's
backward recurrence evaluates the series in linear work per point. Fast
cosine transforms convert between samples and Chebyshev coefficients, and
FFTs do the corresponding work for Fourier series. Coefficient operations
provide derivatives and antiderivatives. For polynomial roots, a
Chebyshev colleague matrix has eigenvalues equal to the roots of the
expansion. Subdividing long expansions keeps the eigenproblems small.
See Trefethen (2019), Berrut and Trefethen, *Barycentric Lagrange
Interpolation* (2004), and Boyd, *Computing Zeros on a Real Interval
through Chebyshev Expansion and Polynomial Rootfinding* (2002).
[Book](https://people.maths.ox.ac.uk/trefethen/ATAP/) ·
[Barycentric interpolation](https://doi.org/10.1137/S0036144502417715) ·
[Rootfinding](https://doi.org/10.1137/S0036142901398325).

## Differential operators

A `chebop` combines a differential expression with its domain and
boundary conditions. Rectangular spectral collocation works in values.
It discretizes the operator on a smaller grid and uses the remaining rows
for boundary constraints. The ultraspherical method works in coefficients.
Differentiation maps into successive ultraspherical bases, and sparse
conversions put the operator terms in a common basis. See Driscoll and
Hale, *Rectangular Spectral Collocation* (2016), and Olver and Townsend,
*A Fast and Well-Conditioned Spectral Method* (2013).
[Collocation](https://doi.org/10.1093/imanum/dru062) ·
[Ultraspherical method](https://arxiv.org/abs/1202.1347).

## Rectangles and boxes

Chebfun2 uses pivoted Gaussian elimination on function samples to build an
approximation of the form ``\sum_{j=1}^{r} a_j(x)b_j(y)``. When the
rank ``r`` is small, calculus and evaluation can reuse the 1D factors.
Chebfun3 uses three sets of 1D factors coupled by a small tensor core
in a Tucker representation. Chebfun3t stores a full tensor of
coefficients. See Townsend and Trefethen, *An Extension of Chebfun to Two
Dimensions* (2013), Hashemi and Trefethen, *Chebfun in Three Dimensions*
(2017), and Dolgov, Kressner, and Strössner, *Functional Tucker
Approximation Using Chebyshev Interpolation* (2021).
[2D approximation](https://people.maths.ox.ac.uk/~trefethen/publication/PDF/townsend_trefethen13.pdf) ·
[3D approximation](https://doi.org/10.1137/16M1083803) ·
[Fiber-based approximation](https://arxiv.org/abs/2007.16126).

## Sphere, disk, and ball

The double Fourier sphere method extends longitude and colatitude data to
a doubly periodic rectangle with a symmetry that represents a single
smooth function across the poles. On the disk, signed radius and a
half-turn symmetry give an analogous extension through the origin.
Chebfun represents that radial direction with Chebyshev polynomials
and the angle with Fourier modes. Ballfun combines Chebyshev series
in signed radius with Fourier series in the two angles and preserves the
corresponding geometric symmetries. See Townsend, Wilber, and Wright,
*Computing with Functions in Spherical and Polar Geometries I. The Sphere*
(2016), Wilber, Townsend, and Wright, *Computing with Functions in
Spherical and Polar Geometries II. The Disk* (2017), and Boullé and Townsend,
*Computing with Functions in the Ball* (2020).
[Sphere](https://arxiv.org/abs/1510.08094) ·
[Disk](https://arxiv.org/abs/1604.03061) ·
[Ball](https://arxiv.org/abs/1911.00114).

## Time stepping

SPIN discretizes space spectrally for semilinear PDEs of the form
``u_t=Lu+N(u)``. On periodic boxes with constant coefficients, Fourier
modes diagonalize the stiff linear term. Exponential integrators apply
``e^{hL}`` to propagate that term and approximate the integral of the
nonlinear forcing over each step. The sphere solver uses the double
Fourier representation and offers implicit-explicit schemes. See Kassam
and Trefethen, *Fourth-Order Time-Stepping for Stiff PDEs* (2005),
Montanelli and Bootland, *Solving Periodic Semilinear Stiff PDEs in 1D, 2D
and 3D with Exponential Integrators* (2020), and Montanelli and
Nakatsukasa, *Fourth-Order Time-Stepping for Stiff PDEs on the Sphere*
(2018).
[ETDRK4](https://people.maths.ox.ac.uk/trefethen/fourth-order.pdf) ·
[Periodic SPIN](https://www.sciencedirect.com/science/article/abs/pii/S037847542030210X) ·
[Spherical time stepping](https://arxiv.org/abs/1701.06030).

#ifndef ASSURANCE_OPTIMIZE_H
#define ASSURANCE_OPTIMIZE_H

#include <cmath>
#include <limits>

namespace assurance {

  // Minimise a function of one variable on [ax, bx] by Brent's method.
  template <class T>
  [[nodiscard]] double minimize(const T& cost,
		  double ax, double bx) {
    /*  c is the squared inverse of the golden ratio */
    const double c = (3. - std::sqrt(5.)) * .5;

    /* Local variables */
    double a, b, d, e, p, q, r, u, v, w, x;
    double t2, fu, fv, fw, fx, xm, eps, tol1, tol3;
    const double tol=1e-14;

    /*
      eps will eventually be approximately the square root of the
      relative machine precision.
    */
    eps = std::numeric_limits<double>::epsilon();
    eps = std::sqrt(eps);

    a = ax;
    b = bx;
    v = a + c * (b - a);
    w = v;
    x = v;

    d = 0.;/* -Wall */
    e = 0.;
    fx = cost(x);
    fv = fx;
    fw = fx;
    tol3 = tol / 3.;

    /*  main loop starts here ----------------------------------- */

    for(;;) {
      xm = (a + b) * .5;
      tol1 = eps * std::fabs(x) + tol3;
      t2 = tol1 * 2.;

      /* check stopping criterion */

      if (std::fabs(x - xm) <= t2 - (b - a) * .5) break;
      p = 0.;
      q = 0.;
      r = 0.;
      if (std::fabs(e) > tol1) { /* fit parabola */
	r = (x - w) * (fx - fv);
	q = (x - v) * (fx - fw);
	p = (x - v) * q - (x - w) * r;
	q = (q - r) * 2.;
	if (q > 0.) p = -p; else q = -q;
	r = e;
	e = d;
      }
      if (std::fabs(p) >= std::fabs(q * .5 * r) ||
	  p <= q * (a - x) || p >= q * (b - x)) {
	/* a golden-section step */
	if (x < xm) e = b - x; else e = a - x;
	d = c * e;
      }
      else {
	/* a parabolic-interpolation step */
	d = p / q;
	u = x + d;
	/* f must not be evaluated too close to ax or bx */
	if (u - a < t2 || b - u < t2) {
	  d = tol1;
	  if (x >= xm) d = -d;
	}
      }

      /* f must not be evaluated too close to x */

      if (std::fabs(d) >= tol1)
	u = x + d;
      else if (d > 0.)
	u = x + tol1;
      else
	u = x - tol1;

      fu = cost(u);

      /*  update  a, b, v, w, and x */

      if (fu <= fx) {
	if (u < x) b = x; else a = x;
	v = w;    w = x;   x = u;
	fv = fw; fw = fx; fx = fu;
      } else {
	if (u < x) a = u; else b = u;
	if (fu <= fw || w == x) {
	  v = w; fv = fw;
	  w = u; fw = fu;
	} else if (fu <= fv || v == x || v == w) {
	  v = u; fv = fu;
	}
      }
    }

    /* end of main loop */
    return x;
  }

}  // namespace assurance

#endif

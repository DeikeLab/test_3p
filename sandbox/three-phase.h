#include "vof.h"
#include "heights.h"

scalar f1[], f2[], f3[];
scalar * interfaces = {f1,f2,f3};

double rho1 = 1., mu1 = 0., rho2 = 1., mu2 = 0., rho3 = 1., mu3 = 0.;

face vector alphav[];
scalar rhov[];


event defaults (i = 0) {
  alpha = alphav;
  rho = rhov;

  if (mu1 || mu2|| mu3)
    mu = new face vector;
}

#ifndef rho
//We define rho based on the sum of product of fluid fraction and density
#define rho(f1,f2,f3) (clamp(f3,0.,1.)*rho3 + clamp(f2,0.,1.)*rho2 + clamp(f1,0.,1.)*rho1) 
//We define also rhoM to avoid zero value for rho
#define rhom(f1,f2,f3) max(rho(f1,f2,f3),rho1)
#endif

#ifndef mu
//We define mu based on the sum of product of fluid fraction and viscosity
#define mu(f1,f2,f3) (clamp(f3,0.,1.)*mu3 + clamp(f2,0.,1.)*mu2 + clamp(f1,0.,1.)*mu1) 
//We define also muM to avoid zero value for mu
#define mum(f1,f2,f3) max(mu(f1,f2,f3),mu1)
#endif

#ifdef FILTERED
scalar sf1[], sf2[], sf3[];
#else
# define sf1 f1
# define sf2 f2
# define sf3 f3
#endif



#if dimension == 2
/**
## Sharp face viscosity (1D ghost-fluid treatment)

At each face, the fraction $\theta_i$ of the segment joining the two cell
centres occupied by each phase is computed from the height functions of
$f_1$ (water-ice interface) and $f_3$ (ice-air interface), and the face
viscosity is the exact harmonic mean for a sharp interface,
$\mu_f = 1/\sum_i \theta_i/\mu_i$.
Assumes graph-like interfaces in $y$: water ($f_1$) below, air ($f_3$)
above. Away from the interfaces (no height defined) the cell fractions
are used. */

// fraction of a segment where g > 0, g linear between end values g0, g1
static inline double seg_frac (double g0, double g1) {
  if (g0 >= 0. && g1 >= 0.) return 1.;
  if (g0 <= 0. && g1 <= 0.) return 0.;
  return (g0 > 0. ? g0 : g1)/(fabs(g0) + fabs(g1));
}

#define YINT(h, i, j) (h.y[i,j] != nodata ? y + (j)*Delta + Delta*height(h.y[i,j]) : nodata)

static inline double face_mu (double t1, double t3) {
  t1 = clamp (t1, 0., 1.), t3 = clamp (t3, 0., 1.);
  double t2 = clamp (1. - t1 - t3, 0., 1.);
  return max (1./(t1/mu1 + t2/mu2 + t3/mu3), min(min(mu1,mu2),mu3));
}

static void sharp_face_viscosity (void)
{
  vector h1[], h3[];
  heights (f1, h1);
  heights (f3, h3);
  face vector muv = mu;

  // x-faces: horizontal segment at the cell-centre height y
  foreach_face (x) {
    double a0 = YINT(h1,-1,0), a1 = YINT(h1,0,0);
    double t1 = (a0 != nodata && a1 != nodata) ?
      seg_frac (a0 - y, a1 - y) : (f1[] + f1[-1])/2.;
    double b0 = YINT(h3,-1,0), b1 = YINT(h3,0,0);
    double t3 = (b0 != nodata && b1 != nodata) ?
      seg_frac (y - b0, y - b1) : (f3[] + f3[-1])/2.;
    muv.x[] = fm.x[]*face_mu (t1, t3);
  }

  // y-faces: vertical segment from the centre below (y - Delta/2)
  // to the centre above (y + Delta/2); y is the face position
  foreach_face (y) {
    double yb = y - Delta/2.;
    double a = h1.y[] != nodata ? yb + Delta + Delta*height(h1.y[]) :
      h1.y[0,-1] != nodata ? yb + Delta*height(h1.y[0,-1]) : nodata;
    double t1 = a != nodata ? (a - yb)/Delta : (f1[] + f1[0,-1])/2.;
    double b = h3.y[] != nodata ? yb + Delta + Delta*height(h3.y[]) :
      h3.y[0,-1] != nodata ? yb + Delta*height(h3.y[0,-1]) : nodata;
    double t3 = b != nodata ? (yb + Delta - b)/Delta : (f3[] + f3[0,-1])/2.;
    muv.y[] = fm.y[]*face_mu (t1, t3);
  }
}
#endif

event properties(i++) {

#ifndef sf1
#if dimension <= 2
  foreach()
    sf1[] = (4.*f1[] +
	2.*(f1[0,1] + f1[0,-1] + f1[1,0] + f1[-1,0]) +
	f1[-1,-1] + f1[1,-1] + f1[1,1] + f1[-1,1])/16.;
#else // dimension == 3
  foreach()
    sf1[] = (8.*f1[] +
	4.*(f1[-1] + f1[1] + f1[0,1] + f1[0,-1] + f1[0,0,1] + f1[0,0,-1]) +
	2.*(f1[-1,1] + f1[-1,0,1] + f1[-1,0,-1] + f1[-1,-1] +
	  f1[0,1,1] + f1[0,1,-1] + f1[0,-1,1] + f1[0,-1,-1] +
	  f1[1,1] + f1[1,0,1] + f1[1,-1] + f1[1,0,-1]) +
	f1[1,-1,1] + f1[-1,1,1] + f1[-1,1,-1] + f1[1,1,1] +
	f1[1,1,-1] + f1[-1,-1,-1] + f1[1,-1,-1] + f1[-1,-1,1])/64.;
#endif
#endif

#ifndef sf2
#if dimension <= 2
  foreach()
    sf2[] = (4.*f2[] +
	2.*(f2[0,1] + f2[0,-1] + f2[1,0] + f2[-1,0]) +
	f2[-1,-1] + f2[1,-1] + f2[1,1] + f2[-1,1])/16.;

#else // dimension == 3
  foreach()
    sf2[] = (8.*f2[] +
	4.*(f2[-1] + f2[1] + f2[0,1] + f2[0,-1] + f2[0,0,1] + f2[0,0,-1]) +
	2.*(f2[-1,1] + f2[-1,0,1] + f2[-1,0,-1] + f2[-1,-1] +
	  f2[0,1,1] + f2[0,1,-1] + f2[0,-1,1] + f2[0,-1,-1] +
	  f2[1,1] + f2[1,0,1] + f2[1,-1] + f2[1,0,-1]) +
	f2[1,-1,1] + f2[-1,1,1] + f2[-1,1,-1] + f2[1,1,1] +
	f2[1,1,-1] + f2[-1,-1,-1] + f2[1,-1,-1] + f2[-1,-1,1])/64.;
#endif
#endif

#ifndef sf3
#if dimension <= 2
  foreach()
    sf3[] = (4.*f3[] +
	2.*(f3[0,1] + f3[0,-1] + f3[1,0] + f3[-1,0]) +
	f3[-1,-1] + f3[1,-1] + f3[1,1] + f3[-1,1])/16.;
#else // dimension == 3
  foreach()
    sf3[] = (8.*f3[] +
	4.*(f3[-1] + f3[1] + f3[0,1] + f3[0,-1] + f3[0,0,1] + f3[0,0,-1]) +
	2.*(f3[-1,1] + f3[-1,0,1] + f3[-1,0,-1] + f3[-1,-1] +
	  f3[0,1,1] + f3[0,1,-1] + f3[0,-1,1] + f3[0,-1,-1] +
	  f3[1,1] + f3[1,0,1] + f3[1,-1] + f3[1,0,-1]) +
	f3[1,-1,1] + f3[-1,1,1] + f3[-1,1,-1] + f3[1,1,1] +
	f3[1,1,-1] + f3[-1,-1,-1] + f3[1,-1,-1] + f3[-1,-1,1])/64.;
#endif
#endif


#if TREE
  sf1.prolongation = refine_bilinear;
  sf2.prolongation = refine_bilinear;
  sf3.prolongation = refine_bilinear;

  boundary ({sf1, sf2, sf3});
#endif

  foreach_face() {
    double f1m = (sf1[] + sf1[-1])/2.;
    double f2m = (sf2[] + sf2[-1])/2.;
    double f3m = (sf3[] + sf3[-1])/2.;
    
    alphav.x[] = (fm.x[]/rhom(f1m,f2m,f3m));
    if (mu1 || mu2 || mu3) {
      face vector muv = mu;
      muv.x[] = (fm.x[]*mum(f1m,f2m,f3m));
    }
  }
#if dimension == 2
  if (mu1 || mu2 || mu3)
    sharp_face_viscosity ();
#endif
  foreach(){
    rhov[] = (cm[]*rhom(sf1[],sf2[],sf3[]));
  }

#if TREE  
  sf1.prolongation = fraction_refine;
  sf2.prolongation = fraction_refine;
  sf3.prolongation = fraction_refine;
  boundary ({sf1, sf2, sf3});
#endif
}

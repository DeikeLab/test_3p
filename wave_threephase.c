#include "navier-stokes/centered.h"
// mixture properties (floors with the smallest phase value, harmonic viscosity)
#define rho(f1,f2,f3) (clamp(f3,0.,1.)*rho3 + clamp(f2,0.,1.)*rho2 + clamp(f1,0.,1.)*rho1)
#define rhom(f1,f2,f3) max(rho(f1,f2,f3), min(min(rho1,rho2),rho3))
#define mu(f1,f2,f3) (1./(clamp(f3,0.,1.)/mu3 + clamp(f2,0.,1.)/mu2 + \
                          clamp(f1,0.,1.)/mu1 + 1e-30))
#define mum(f1,f2,f3) max(mu(f1,f2,f3), min(min(mu1,mu2),mu3))
#define FILTERED   // properties from smoothed volume fractions
#include "sandbox/three-phase.h"
#include "sandbox/reduced-3p.h"
#include "heights.h"

double ak = 0.20;
double RE = 100000;
int LEVEL = dimension == 2 ? 9 : 6;
double uemax = 0.005;

#define TEND 5.1     // ~2 open-water periods
#define DTFRAME 0.1
#define NF 384       // uniform output grid

#define RATIO (.9/1)       // ice/water density ratio
#define RATIO_2 (.001/1)   // air/water density ratio
#ifndef MURATIO
#define MURATIO (500/8.9e-4)        // ice/water viscosity ratio
#endif
#define MURATIO_2 (17.4e-6/8.9e-4)  // air/water viscosity ratio

#define k_ (2.*pi)   // wavenumber
#define h_ 0.5       // water depth
#define h_ice 0.1    // ice thickness
#define g_ 1.

int main (int argc, char * argv[])
{
  if (argc > 1)
    LEVEL = atoi (argv[1]);
  if (argc > 2)
    ak = atof (argv[2]);
  if (argc > 3)
    RE = atof (argv[3]);

  L0 = 1 [0];
#ifdef DTMAX
  DT = DTMAX;
#else
  DT = HUGE [0];
#endif
  origin (-L0/2, -L0/2, -L0/2);
  periodic (right);
#if dimension > 2
  periodic (front);
#endif

  rho1 = 1.;
  rho2 = RATIO;
  rho3 = RATIO_2;
  mu1 = 1.0/RE;
  mu2 = 1.0/RE*MURATIO;
  mu3 = 1.0/RE*MURATIO_2;
  G.y = -g_;

#if TREE
  N = 32;
#else
  N = 1 << LEVEL;
#endif
  run();
}

double eta (double x) {
  double a_ = ak/k_;
  double eta1 = a_*cos(k_*x);
  double alpa = 1./tanh(k_*h_);
  double eta2 = 1./4.*alpa*(3.*sq(alpa) - 1.)*sq(a_)*k_*cos(2.*k_*x);
  double eta3 = -3./8.*(cube(alpa)*alpa -
			3.*sq(alpa) + 3.)*cube(a_)*sq(k_)*cos(k_*x) +
    3./64.*(8.*cube(alpa)*cube(alpa) +
	    (sq(alpa) - 1.)*(sq(alpa) - 1.))*cube(a_)*sq(k_)*cos(3.*k_*x);
  return eta1 + ak*eta2 + sq(ak)*eta3;
}

event init (i = 0)
{
  if (!restore ("restart")) {
    refine (fabs(y) < 0.25 && level < LEVEL);
    scalar fa[];
    fraction (f1, eta(x) - y);           // water
    fraction (fa, eta(x) + h_ice - y);   // water + ice
    foreach() {
      f2[] = clamp (fa[] - f1[], 0., 1.);
      f3[] = clamp (1. - fa[], 0., 1.);
    }

    scalar Phi[];
    foreach() {
      double alpa = 1./tanh(k_*h_);
      double a_ = ak/k_;
      double sgma = sqrt(g_*k_*tanh(k_*h_)*
			 (1. + k_*k_*a_*a_*(9./8.*(sq(alpa) - 1.)*
					    (sq(alpa) - 1.) + sq(alpa))));
      double A_ = a_*g_/sgma;
      double phi1 = A_*cosh(k_*(y + h_))/cosh(k_*h_)*sin(k_*x);
      double phi2 = 3.*ak*A_/(8.*alpa)*(sq(alpa) - 1.)*(sq(alpa) - 1.)*
	cosh(2.0*k_*(y + h_))*sin(2.0*k_*x)/cosh(2.0*k_*h_);
      double phi3 = 1./64.*(sq(alpa) - 1.)*(sq(alpa) + 3.)*
	(9.*sq(alpa) - 13.)*
	cosh(3.*k_*(y + h_))/cosh(3.*k_*h_)*a_*a_*k_*k_*A_*sin(3.*k_*x);
      Phi[] = phi1 + ak*phi2 + ak*ak*phi3;
    }
    boundary ({Phi});
    foreach()
      foreach_dimension()
	u.x[] = (Phi[1] - Phi[-1])/(2.0*Delta)*f1[];
    boundary ((scalar *){u});
  }
}

int dissipation_rate (double * rates)
{
  double rateIce = 0., rateWater = 0., rateAir = 0.;
  foreach (reduction(+:rateWater) reduction(+:rateIce) reduction(+:rateAir)) {
    double dudx = (u.x[1]     - u.x[-1]    )/(2.*Delta);
    double dudy = (u.x[0,1]   - u.x[0,-1]  )/(2.*Delta);
    double dudz = (u.x[0,0,1] - u.x[0,0,-1])/(2.*Delta);
    double dvdx = (u.y[1]     - u.y[-1]    )/(2.*Delta);
    double dvdy = (u.y[0,1]   - u.y[0,-1]  )/(2.*Delta);
    double dvdz = (u.y[0,0,1] - u.y[0,0,-1])/(2.*Delta);
    double dwdx = (u.z[1]     - u.z[-1]    )/(2.*Delta);
    double dwdy = (u.z[0,1]   - u.z[0,-1]  )/(2.*Delta);
    double dwdz = (u.z[0,0,1] - u.z[0,0,-1])/(2.*Delta);
    double Sxy = 0.5*(dudy + dvdx), Sxz = 0.5*(dudz + dwdx),
      Syz = 0.5*(dvdz + dwdy);
    double sqterm = 2.*dv()*(sq(dudx) + sq(dvdy) + sq(dwdz) +
			     2.*(sq(Sxy) + sq(Sxz) + sq(Syz)));
    rateWater += mu1/rho1*f1[]*sqterm;
    rateIce   += mu2/rho2*f2[]*sqterm;
    rateAir   += mu3/rho3*f3[]*sqterm;
  }
  rates[0] = rateWater;
  rates[1] = rateIce;
  rates[2] = rateAir;
  return 0;
}

event graphs (i++) {
  static FILE * fpwater = fopen ("budgetWater_threephase.dat", "w");
  static FILE * fpice = fopen ("budgetIce_threephase.dat", "w");
  double ke = 0., gpe = 0., keIce = 0., gpeIce = 0.;
  foreach (reduction(+:ke) reduction(+:gpe)
	   reduction(+:keIce) reduction(+:gpeIce)) {
    double norm2 = 0.;
    foreach_dimension()
      norm2 += sq(u.x[]);
    ke += rho1*norm2*f1[]*dv();
    keIce += rho2*norm2*f2[]*dv();
    gpe += rho1*g_*y*f1[]*dv();
    gpeIce += rho2*g_*y*f2[]*dv();
  }
  double rates[3];
  dissipation_rate (rates);
  if (i == 0) {
    fprintf (fpwater, "t ke gpe dissipation\n");
    fprintf (fpice, "t ke gpe dissipation\n");
  }
  double tn = t/(k_/sqrt(g_*k_));
  fprintf (fpwater, "%g %g %g %g\n", tn, ke/2., gpe + 0.125, rates[0]);
  fprintf (fpice, "%g %g %g %g\n", tn, keIce/2., gpeIce + 0.125, rates[1]);
  fprintf (ferr, "%g %g %g %g\n", tn, ke/2., gpe + 0.125, rates[0]);
}

// interface elevation from height functions: y + Delta*height(h.y[])
static void output_eta (FILE * fp, scalar c, int id)
{
  vector h[];
  heights (c, h);
  foreach (serial)
    if (h.y[] != nodata) {
      double hh = height (h.y[]);
      if (fabs (hh) <= 0.5)
	fprintf (fp, "%g %g %d\n", x, y + Delta*hh, id);
    }
}

// frames/frame_XXXX.bin: f1, f2, f3, u.x, u.y on an NF x NF grid (float32)
// frames/eta_XXXX.dat: x eta id (1: water-ice, 3: ice-air)
event frames (t = 0; t <= TEND; t += DTFRAME) {
  static int nframe = 0;
  char name[80];
  sprintf (name, "frames/frame_%04d.bin", nframe);
  FILE * fp = fopen (name, "wb");
  scalar * list = {f1, f2, f3, u.x, u.y};
  float * buf = malloc (NF*NF*sizeof(float));
  double dx = L0/NF;
  for (int k = 0; k < 5; k++) {
    for (int j = 0; j < NF; j++)
      for (int i = 0; i < NF; i++) {
	double v = interpolate (list[k], X0 + (i + 0.5)*dx, Y0 + (j + 0.5)*dx);
	buf[j*NF + i] = v == nodata ? 0. : v;
      }
    fwrite (buf, sizeof(float), NF*NF, fp);
  }
  free (buf);
  fclose (fp);

  sprintf (name, "frames/eta_%04d.dat", nframe);
  fp = fopen (name, "w");
  output_eta (fp, f1, 1);
  output_eta (fp, f3, 3);
  fclose (fp);

  static FILE * ft = fopen ("frames/times.dat", "w");
  fprintf (ft, "%d %.6f\n", nframe, t);
  fflush (ft);
  nframe++;
}

event snapshot (i += 200) {
  dump();
}

event end (t = TEND) {
  fprintf (fout, "i = %d t = %g\n", i, t);
  dump ("end");
}

#if TREE
event adapt (i++) {
  adapt_wavelet ({f1,f2,u}, (double[]){1e-4,1e-4,uemax,uemax,uemax}, LEVEL, 5);
}
#endif

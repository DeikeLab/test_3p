#include "navier-stokes/centered.h"
/* Density/viscosity floors: the original three-phase.h floors with phase 1,
   max(rho, rho1), which assumes phase 1 is the lightest fluid. In this case
   phase 1 is water (the heaviest), so the floor would be 1 everywhere and
   ice and air would get water inertia. Floor with the smallest phase value
   instead (figure runs only; -DHEADER_FLOORS keeps the header's floors). */
#ifndef HEADER_FLOORS
# define rho(f1,f2,f3) (clamp(f3,0.,1.)*rho3 + clamp(f2,0.,1.)*rho2 + clamp(f1,0.,1.)*rho1)
# define rhom(f1,f2,f3) max(rho(f1,f2,f3), min(min(rho1,rho2),rho3))
# ifdef HARMONIC_MU   /* -DHARMONIC_MU: mixture viscosity = weighted harmonic
                         mean, 1/mu = sum f_i/mu_i (all mu_i > 0 here) */
#  define mu(f1,f2,f3) (1./(clamp(f3,0.,1.)/mu3 + clamp(f2,0.,1.)/mu2 + \
                            clamp(f1,0.,1.)/mu1 + 1e-30))
# else
#  define mu(f1,f2,f3) (clamp(f3,0.,1.)*mu3 + clamp(f2,0.,1.)*mu2 + clamp(f1,0.,1.)*mu1)
# endif
# define mum(f1,f2,f3) max(mu(f1,f2,f3), min(min(mu1,mu2),mu3))
#endif
#include "three-phase.h"
#include "reduced-3p.h" // modify this 


//#include "navier-stokes/perfs.h"
//#include "profiling.h"


double ak = 0.20;
double RE = 100000;

int LEVEL = dimension == 2 ? 9 : 6;

double uemax = 0.005;

/* --- figure output (proposal illustrations) --------------------------
   Every DTFRAME time units, f1 (water), f2 (ice), f3 (air), u.x, u.y
   are sampled on a uniform NF x NF grid and written as float32 binary
   to frames/frame_XXXX.bin (field-major, row = y index, col = x index). */
#ifndef TEND
# define TEND 7.0     // ~2 ice-loaded periods (T ~ 3.1) plus margin
#endif
#ifndef DTFRAME
# define DTFRAME 0.1
#endif
#ifndef NF
# define NF 384
#endif

#define RATIO (.9/1) // ice/water density ratio
#define RATIO_2 (.001/1) // air/water density ratio

//#define MURATIO (1000/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
//#define MURATIO (100/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
#ifndef MURATIO   // override for figures: ./compile.sh ... -DMURATIO=50
#define MURATIO (500/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
#endif
#define MURATIO_2 (17.4e-6/8.9e-4) //air/water viscosity ratio

#define k_ (2.*pi) //wavenumber
#define h_ 0.5 //fluid depth
#define h_ice 0.1 //ice depth
#define g_ 1.

  


int main (int argc, char * argv[])
{
  if (argc > 1)
    LEVEL = atoi (argv[1]);
  if (argc > 2)
    ak = atof(argv[2]);
  if (argc > 3)
    RE = atof(argv[3]);

  L0 = 1 [0];
#ifdef DTMAX   // cap the time step (needed for large ice viscosity, e.g. -DMURATIO=1e4)
  DT = DTMAX;
#else
  DT = HUGE [0];
#endif
  origin (-L0/2, -L0/2, -L0/2);
  periodic (right);
#if dimension > 2
  periodic (front);
#endif

  rho1 = 1.;//water
  rho2 = RATIO; //ice
  rho3 = RATIO_2; //air
  mu1 = 1.0/RE; //using wavelength as length scale, water layer
  mu2 = 1.0/RE*MURATIO; //ice  
  mu3 = 1.0/RE*MURATIO_2; 
  G.y = -g_;



 #if TREE  
  N = 32;
#else
  N = 1 << LEVEL;
#endif
  run();
}

//double eta (double x, double y) {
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


/* --- Two-layer linear surface mode (figure runs) -----------------------
   Water (rho1) for -h_ < y < 0, ice treated as a fluid layer (rho2) for
   0 < y < h_ice, air neglected. Potentials phi_j = P_j(y) sin(kx - w t);
   the interface (y = 0) has amplitude 1, the ice top (y = h_ice) has
   amplitude M2L_TOP. The fast root of the dispersion relation is the
   surface mode; the slow one is the internal (interfacial) mode, which the
   original parallel-interface start excites. Scaled so the ice TOP has
   amplitude a = ak/k. Treats the ice as a fluid layer: off by default. */
#ifndef TWOLAYER_INIT
# define TWOLAYER_INIT 0   // default: Luc's start (potential flow in water only, ice at rest)
#endif
static double m2l_c, m2l_d, m2l_e, m2l_top, m2l_w;
static double m2l_res (double w) {
  double k = k_, h = h_, hi = h_ice, g = g_, r1 = rho1, r2 = rho2;
  m2l_c = w/(k*sinh(k*h));
  m2l_e = w/k;
  m2l_d = (r1*(w*m2l_c*cosh(k*h) - g) + r2*g)/(w*r2);
  m2l_top = (k/w)*(m2l_d*sinh(k*hi) + m2l_e*cosh(k*hi));
  return - w*(m2l_d*cosh(k*hi) + m2l_e*sinh(k*hi)) + g*m2l_top;
}
static void m2l_solve (void) {   // bisection for the surface mode
  double lo = 1.5, hi = 4.;
  for (int n = 0; n < 100; n++) {
    double mid = (lo + hi)/2.;
    if (m2l_res (lo)*m2l_res (mid) <= 0.) hi = mid; else lo = mid;
  }
  m2l_w = (lo + hi)/2.;
  m2l_res (m2l_w);
}

event init (i = 0)
{
  if (!restore ("restart")) {
#if TWOLAYER_INIT
    refine (fabs(y) < 0.25 && level < LEVEL);
    m2l_solve();
    double sc = (ak/k_)/m2l_top;          // interface amplitude
    fprintf (stderr, "# two-layer mode: omega = %g T = %g top/interface = %g\n",
	     m2l_w, 2.*pi/m2l_w, m2l_top);
    fraction (f1, sc*cos(k_*x) - y);
    scalar fa[];
    fraction (fa, h_ice + sc*m2l_top*cos(k_*x) - y);
    foreach() {
      f2[] = clamp (fa[] - f1[], 0., 1.);
      f3[] = clamp (1. - fa[], 0., 1.);
      double k = k_;
      double P1 = m2l_c*cosh(k*(y + h_)), dP1 = m2l_c*k*sinh(k*(y + h_));
      double P2 = m2l_d*cosh(k*y) + m2l_e*sinh(k*y);
      double dP2 = k*(m2l_d*sinh(k*y) + m2l_e*cosh(k*y));
      u.x[] = sc*k*cos(k*x)*(f1[]*P1 + f2[]*P2);
      u.y[] = sc*sin(k*x)*(f1[]*dP1 + f2[]*dP2);
    }
#else
    //do {
    refine (fabs(y) < 0.25 && level < LEVEL);
      foreach() {
	f1[] = f2[] = f3[] = 0.;
      }
      ///*
      foreach(){
	if(y-eta(x) < 0.) {
	  f1[]=1.;
	}
	else if((y - eta(x)) > 0. && (y-eta(x)-h_ice) < 0.) {
	  f2[]=1.;
	}
      }
      //*/
      //fraction (f1, eta(x)-y); // water
      //fraction (f2, intersection(eta(x) + h_ice - y, y - eta(x))); // ice
      foreach() {
	f3[] = clamp(1. - f1[] - f2[], 0., 1.);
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
	    		u.x[] = (Phi[1] - Phi[-1])/(2.0*Delta) * f1[];
 
      boundary ((scalar *){u});
#endif
    }

/*
#if TREE  
    while (adapt_wavelet ({f1,f2,u},
			  (double[]){1.0e-3,1.0e-3,uemax,uemax,uemax}, LEVEL, 5).nf);
#else
    while (0);
#endif
  }
  */
}



int dissipation_rate (double* rates)
{
  double rateIce = 0.0;
  double rateWater = 0.0;
  double rateAir = 0.0;
  foreach (reduction (+:rateWater) reduction(+:rateIce)  reduction (+:rateAir)) {
    double dudx = (u.x[1]     - u.x[-1]    )/(2.*Delta);
    double dudy = (u.x[0,1]   - u.x[0,-1]  )/(2.*Delta);
    double dudz = (u.x[0,0,1] - u.x[0,0,-1])/(2.*Delta);
    double dvdx = (u.y[1]     - u.y[-1]    )/(2.*Delta);
    double dvdy = (u.y[0,1]   - u.y[0,-1]  )/(2.*Delta);
    double dvdz = (u.y[0,0,1] - u.y[0,0,-1])/(2.*Delta);
    double dwdx = (u.z[1]     - u.z[-1]    )/(2.*Delta);
    double dwdy = (u.z[0,1]   - u.z[0,-1]  )/(2.*Delta);
    double dwdz = (u.z[0,0,1] - u.z[0,0,-1])/(2.*Delta);
    double SDeformxx = dudx;
    double SDeformxy = 0.5*(dudy + dvdx);
    double SDeformxz = 0.5*(dudz + dwdx);
    double SDeformyx = SDeformxy;
    double SDeformyy = dvdy;
    double SDeformyz = 0.5*(dvdz + dwdy);
    double SDeformzx = SDeformxz;
    double SDeformzy = SDeformyz;
    double SDeformzz = dwdz; 
    double sqterm = 2.*dv()*(sq(SDeformxx) + sq(SDeformxy) + sq(SDeformxz) +
			     sq(SDeformyx) + sq(SDeformyy) + sq(SDeformyz) +
			     sq(SDeformzx) + sq(SDeformzy) + sq(SDeformzz)) ;
    rateWater += mu1/rho1*f1[]*sqterm; //water
    rateIce += mu2/rho2*f2[]*sqterm; // ice
    rateAir   += mu3/rho3*f3[]*sqterm; //air
  }
  rates[0] = rateWater;
  rates[1] = rateIce;
  rates[2] = rateAir;
  return 0;
}

event graphs (i++) {
  static FILE * fpwater = fopen("budgetWater_threephase.dat", "w");
  static FILE * fpice = fopen("budgetIce_threephase.dat", "w");
  //static FILE * fpf1 = fopen("f1_volumeFrac.dat", "w");
  //static FILE * fpf2 = fopen("f2_volumeFrac.dat", "w");
  double ke = 0., gpe = 0.;
  double keIce = 0., gpeIce = 0.;
  foreach(reduction(+:ke) reduction(+:gpe) 
	  reduction(+:keIce) reduction(+:gpeIce)) {
    double norm2 = 0.;
    foreach_dimension()
      norm2 += sq(u.x[]);
    ke += rho1*norm2*f1[]*dv();
    keIce += rho2*norm2*(f2[])*dv();
    gpe += rho1*g_*y*f1[]*dv();
    gpeIce += rho2*g_*y*(f2[])*dv();
 }
  double rates[3];
  dissipation_rate(rates);
  double dissWater = rates[0];
  double dissIce   = rates[1];
  double dissAir = rates[2];
    if (i == 0) {
    fprintf (fpwater, "t ke gpe dissipation\n");
    fprintf (fpice, "t ke gpe dissipation\n");
    //fprintf(fpf1, "y f1\n");
    //fprintf(fpf2, "y f2\n");
    //fprintf (fpair, "t ke gpe dissipation\n");
    }
  fprintf (fpwater, "%g %g %g %g\n",
	   t/(k_/sqrt(g_*k_)), ke/2., gpe + 0.125, dissWater);
  fprintf (fpice, "%g %g %g %g\n",
	   t/(k_/sqrt(g_*k_)), keIce/2., gpeIce + 0.125, dissIce);//check that gpe is correct?
  fprintf (ferr, "%g %g %g %g\n",
	   t/(k_/sqrt(g_*k_)), ke/2., gpe + 0.125, dissWater);
  //fprintf (fpf1, "%g %g\n", y, f1);
  // fprintf(fpf2, "%g %g\n", y, f2);
}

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
  adapt_wavelet ({f1,f2,u}, (double[]){0.01,0.01,uemax,uemax,uemax}, LEVEL, 5);
}
#endif

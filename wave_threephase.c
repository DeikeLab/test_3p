#include "navier-stokes/centered.h"
#include "three-phase.h"
#include "reduced-3p.h" // modify this 
#include "view.h"
#include "tag.h"


//#include "navier-stokes/perfs.h"
//#include "profiling.h"


double ak = 0.20;
double RE = 100000;

int LEVEL = dimension == 2 ? 9 : 6;

double uemax = 0.005;

#define RATIO (.9/1) // ice/water density ratio
#define RATIO_2 (.001/1) // air/water density ratio

//#define MURATIO (1000/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
//#define MURATIO (100/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
#define MURATIO (500/8.9e-4) //ice/water viscosity ratio   //air/ice viscosity ratio    //FIX THIS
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
  DT = HUGE [0];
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


event init (i = 0)
{
  if (!restore ("restart")) {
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

# define POPEN(name, mode) fopen (name ".ppm", mode)
event movies (t += 0.05) {

#if TREE
  {
    scalar l[];
    foreach()
    l[] = level;
    static FILE * fp1 = popen ("ppm2mp4 level1.mp4", "w");
    output_ppm (l, fp1, min = 5, max = LEVEL, n = 512);
  }
#endif

  scalar omega[];
  vorticity (u, omega);
#if dimension == 2
  view (width = 800, height = 600, fov = 18.8);
  clear();

  for (double x = -L0; x <= L0; x += L0)
    translate (x) {
      draw_vof ("f1");
      //draw_vof("f2", filled =1,  fc = {0.9, 0.4, 0.2});
      draw_vof("f2");
      //draw_vof("f3", filled=1, fc = {0.2, 0.4, 0.9});
      draw_vof("f3");
      squares ("omega", linear = true);
      //squares ("f1", linear = true);
      //squares ("f2", linear = true);
      //squares ("f1", linear = true, cbar = true, levels = 10, min = statsf(f1).min, max = statsf(f1).max);
      //squares ("f2", linear = true, cbar = true, levels = 10, min = statsf(f2).min, max = statsf(f2).max);
      //cells();
    }

  #else // dimension == 3

      view (width = 1600, height = 1200, theta = pi/4, phi = -pi/6, fov = 20);
      clear();
  for (double x = -2*L0; x <= L0; x += L0)
    translate (x) {
      squares ("omega", linear = true, n = {0,0,1}, alpha = -L0/2);
      for (double z = -3*L0; z <= L0; z += L0)
	translate (z = z)
	  draw_vof ("f1");
          //draw_vof("f2", filled = 1,  fc = {0.9, 0.4, 0.2});
	  draw_vof("f2");
	  //draw_vof("f3", filled = 1,  fc = {0.2, 0.4, 0.9});
	  draw_vof("f3");
    }
  //save ("below_threephase.mp4");
  {
    static FILE * fp = POPEN ("below_threephase", "a");
    save (fp = fp);
    fflush (fp);
  }

    view (width = 1600, height = 1200, theta = pi/4, phi = pi/6, fov = 20);
    clear();

    for (double x = -2*L0; x <= L0; x += L0)
    translate (x) {
      //squares ("omega", linear = true, n = {0,0,1}, alpha = -L0/2);
      for (double z = -3*L0; z <= L0; z += L0)
	translate (z = z)
	  draw_vof ("f1");
          //draw_vof("f2", filled = 1,  fc = {0.9, 0.4, 0.2});
          draw_vof("f2");
          //draw_vof("f3", filled =1, fc = {0.2, 0.4, 0.9});
	  draw_vof("f3");
    }
#endif // dimension == 3
  //save ("movie_threephase.mp4");
  {
    static FILE * fp = POPEN ("movie_threephase", "a");
    save (fp = fp);
    fflush (fp);
  }
}




event snapshot (i += 200) {
  dump();
}

event end (t = 2.*k_/sqrt(g_*k_)) {
  fprintf (fout, "i = %d t = %g\n", i, t);
  dump ("end");
}


#if TREE
event adapt (i++) {
  adapt_wavelet ({f1,f2,u}, (double[]){0.01,0.01,uemax,uemax,uemax}, LEVEL, 5);
}
#endif

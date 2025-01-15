/**
# Breaking wave

We solve the two-phase Navier--Stokes equations with surface tension
and using a momentum-conserving transport of each phase. Gravity is
taken into account using the "reduced gravity approach" and the
results are visualised using Basilisk view. */

#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "view.h"

/**
   By fixing the thermophysical properties, 
   the primary parameters are i) the wave steepness $ak$, ii) the Bond number, $Bo$ and (iii) Reynolds $Re$ numbers. 
   
   Note that we define the values here and then later we pass as arguments in <int main> */

int MAXLEVEL = 9;   // MAXLEVEL
int MINLEVEL = 6;   // MINLEVEL
double ak = 0.55;   // initial steepness
double BO = 200;    // Bond number
double RE = 40000;  // wave Reynolds number
double end_sim = 100.0; // end of the simulation

/**
The error on the components of the velocity field used for adaptive
refinement. */

double femax = 1.0e-4;
double uemax = 5.0e-3;

/**
The density and viscosity ratios are those of air and water. */

#define RHO_RATIO (1./850.)
#define MU_RATIO (17.4e-6/8.9e-4)

/**
Define if we want to use a Dirac viscous layer initialization. */

int DIRAC = 0;

/**
   The wave number, fluid depth and acceleration of gravity are set to
   these values. */

double lamb_ = 1.0; // we change later
double k_    = 1.0; // we change later
double h_    = 1.0; // we change later
double g_    = 1.0; // we change later
double T0_   = 1.0; // we change later
double c_    = 1.0; // we change later

/**
The program takes optional arguments which are the level of
refinement, steepness, Bond and Reynolds numbers, and optional Dirac
initialisation. */

int main (int argc, char * argv[]) {

  /**
     Provide the inputs */

  if (argc > 1)
    MAXLEVEL = atoi (argv[1]);
  if (argc > 2)
    MINLEVEL = atoi (argv[2]);
  if (argc > 3)
    ak = atof(argv[3]);
  if (argc > 4)
    BO = atof(argv[4]);
  if (argc > 5)
    RE = atof(argv[5]);   
  if (argc > 6)
    end_sim = atof(argv[6]);

  if (argc < 7) {

    fprintf(ferr, "Lack of command line arguments. Check! Need %d more arguments\n", 7-argc);
    return 1;

  }

  fprintf(stderr, "************************\n"), fflush (stderr);
  fprintf(stderr, "Check of input parameters only\n"), fflush (stderr);
  fprintf(stderr, " MAXLEVEL = %d\n ", MAXLEVEL), fflush (stderr);
  fprintf(stderr, " MINLEVEL = %d\n ", MINLEVEL), fflush (stderr);
  fprintf(stderr, " a_0k  = %8E\n ", ak), fflush (stderr);
  fprintf(stderr, " Bo    = %8E\n ", BO), fflush (stderr);
  fprintf(stderr, " RE    = %8E\n ", RE), fflush (stderr);
  fprintf(stderr, " tend  = %8E\n ", end_sim), fflush (stderr);
  fprintf(stderr, "************************\n"), fflush (stderr);

  /**
  Here we set densities, viscosities and other parameters
  corresponding to the parameters above. */

  g_      = 1.0;
  rho1    = 1.0;
  rho2    = rho1*RHO_RATIO;
  k_      = 2.0*pi/lamb_;
  f.sigma = (rho1-rho2)*g_/(BO*sq(k_));
  c_      = sqrt(g_/k_ + f.sigma*k_/rho1);
  mu1     = rho1*c_*lamb_/RE; // using wavelength as length scale
  mu2     = mu1*MU_RATIO;
  G.y     = -g_;  
  T0_     = 2.*pi/sqrt(g_*k_ + f.sigma*k_*k_*k_/rho1);
  L0      = lamb_;
  h_      = L0/2.0;

  /**
  The domain is a cubic box centered on the origin,
  periodic in the x- and z-directions. */
  
  DT = HUGE [0];
  size(L0);
#if dimension > 2
  origin (-L0/2, -L0/2, -L0/2);
#else
  origin (-L0/2, -L0/2);
#endif
  
  periodic (right);
#if dimension > 2
  periodic (front);
#endif
  
  /**
     When we use adaptive refinement, we start with a coarse mesh which
     will be refined as required when initialising the wave. */
  
#if TREE  
  N = 32; // If coarsened or not
#else
  N = 1 << MAXLEVEL;
#endif

  /**
     Run! */

  run();

}

/**
## Initial conditions

These functions return the shape of a third-order Stokes wave with the
wavenumber and steepness given by the parameters above ($ak$ and
$_k_$). */

double wave (double x, double y) {

  double a_ = ak/k_;
  double eta1 = a_*cos(k_*x);
  double alpa = 1./tanh(k_*h_);
  double eta2 = 1./4.*alpa*(3.*sq(alpa) - 1.)*sq(a_)*k_*cos(2.*k_*x);
  double eta3 = -3./8.*(cube(alpa)*alpa - 
			3.*sq(alpa) + 3.)*cube(a_)*sq(k_)*cos(k_*x) + 
    3./64.*(8.*cube(alpa)*cube(alpa) + 
	    (sq(alpa) - 1.)*(sq(alpa) - 1.))*cube(a_)*sq(k_)*cos(3.*k_*x);
  return eta1 + ak*eta2 + sq(ak)*eta3 - y;

}

double eta (double x, double y) {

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

/**
We also calculate an approximation to a Dirac distribution on the wave
surface.  This allows us to calculate a vortex sheet on the surface to
provide a boundary layer in the air above the water surface. */

double gaus (double y, double yc, double T) {

  double deltaw = sqrt(2.0/RE)/k_;
  double deltaa = sqrt(2.0/RE*MU_RATIO/RHO_RATIO)/k_;
  double r = y - yc;
  return 2.0/(sqrt(2.0*pi*sq(deltaa)) + sqrt(2.0*pi*sq(deltaw))) *
    (T*exp(-sq(r)/(2.0*sq(deltaw))) + (1.0 - T)*exp(-sq(r)/(2.0*sq(deltaa))));

}

/**
We either restart (if a "restart" file exists), or initialise the wave
using the third-order Stokes wave solution. */

event init (i = 0) {

  /**
     Print relevant simulation parameters */

  fprintf(stderr, "************************\n"), fflush (stderr);
  fprintf(stderr, "A-posteriori check of simulation parameters\n"), fflush (stderr);
  fprintf(stderr, " Bo = %.10e\n ", g_*(rho1-rho2)/(f.sigma*sq(k_))), fflush (stderr);
  fprintf(stderr, " Re_wave = %.10e\n ", rho1*c_*(2*pi/k_)/mu1), fflush (stderr);
  fprintf(stderr, " a_0k = %.10e\n ", ak), fflush (stderr);
  fprintf(stderr, " r_L0lam = %.10e\n ", L0/lamb_), fflush (stderr);
  fprintf(stderr, " MAX LEVEL = %d\n ", MAXLEVEL), fflush (stderr);
  fprintf(stderr, " MIN LEVEL = %d\n ", MINLEVEL), fflush (stderr);
  fprintf(stderr, " end_sim  = %.10e\n ", end_sim), fflush (stderr);
  fprintf(stderr, " gravity = %.10e\n ", g_), fflush (stderr);
  fprintf(stderr, " RHO_RATIO = %.10e\n ", (rho1/rho2)), fflush (stderr);
  fprintf(stderr, " MU_RATIO  = %.10e\n ", (mu1/mu2)), fflush (stderr);
  fprintf(stderr, " Surface tension  = %.10e\n ", f.sigma), fflush (stderr);
  fprintf(stderr, " T0 = %.10e\n ", T0_), fflush (stderr);
  fprintf(stderr, "************************\n"), fflush (stderr);

  if (!restore ("restart")) {
    do {
      fraction (f, wave(x,y));

      /**
      To initialise the velocity field, we first define the potential. */
      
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
      //boundary ({Phi});
      
      if (DIRAC) {

	/**
	We calculate the vorticity in the Dirac layer. We need a separate
	foreach here because we need the derivative of the potential phi.*/

	scalar vort2[];
	scalar psi[];
	foreach() {
	  vort2[] = -2.0*gaus(y,wave(x,y)+y,f[])*(Phi[1,0]-Phi[-1,0])/(2.*Delta);
	  psi[] = 0.0;
	}
	boundary ({vort2,psi});
	psi[top] = dirichlet(0.);
	psi[bottom] = dirichlet(0.);
	
	/**
	Solve the Poisson problem for the streamfunction psi given the
	vorticity field.*/
	
	poisson (psi, vort2);
	
	/**
	And then define the velocity field using centered-differencing
	of the streamfunction. */
      
	foreach() {
	  u.x[] = (psi[0,1] - psi[0,-1])/(2.*Delta);
	  u.y[] = -(psi[1] - psi[-1])/(2.*Delta);
	}
      }
      else {

	/**
	If we choose not to use the Dirac layer, instead initialize
	in the water only according to the potential already calculated.*/
	
	foreach()
	  foreach_dimension()
	    u.x[] = (Phi[1] - Phi[-1])/(2.0*Delta) * f[];
      }
      //boundary ((scalar *){u});
    }

    /**
    On trees, we repeat this initialisation until mesh adaptation does
    not refine the mesh anymore. */

#if TREE  
    while (adapt_wavelet ({f,u},
			  (double[]){femax,uemax,uemax,uemax}, MAXLEVEL, MINLEVEL).nf);
#else
    while (0);
#endif
  }

}

/**
## Outputs

We are interested in the viscous dissipation rate in both water and air. */

int dissipation_rate (double* rates) {

  double rateWater = 0.0;
  double rateAir = 0.0;
  foreach (reduction (+:rateWater) reduction (+:rateAir)) {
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
			     sq(SDeformzx) + sq(SDeformzy) + sq(SDeformzz));
    rateWater += mu1*(0.+f[])*sqterm; //water
    rateAir   += mu2*(1.-f[])*sqterm; //air
  }
  rates[0] = rateWater;
  rates[1] = rateAir;
  return 0;

}

/**
We log the evolution of the kinetic and potential energies and
dissipation rate as functions of the non-dimensional time. */

event bulk_budgets (t = 0; t <= T0_*end_sim; t += T0_/128) {

  // --> Kinetic, Potential energy, dissipation of water and air (bulk)
  double keWat = 0., gpeWat = 0.;
  double keAir = 0., gpeAir = 0.;
  foreach(reduction(+:keWat),reduction(+:gpeWat) 
	  reduction(+:keAir),reduction(+:gpeAir)) {
    double norm2_vel = 0.;
    foreach_dimension() {
      norm2_vel += sq(u.x[]);
    }
    keAir  += rho2*norm2_vel*(1.0-f[])*dv();
    keWat  += rho1*norm2_vel*(0.0+f[])*dv();
    coord o = {x,y,z};
    double norm2_gpe = 0.;
    foreach_dimension() {
      norm2_gpe += fabs(o.x*G.x);
    }
    gpeAir += rho2*norm2_gpe*(1.0-f[])*dv();
    gpeWat += rho1*norm2_gpe*(0.0+f[])*dv();
  }
  double gpe_baseWat = 0.0;
  foreach_dimension() {
    gpe_baseWat += 0.5*sq(h_)*pow(L0,dimension-1)*fabs(G.x);
  }
  gpe_baseWat *= rho1;
  
  double rates[2];
  dissipation_rate(rates);
  double dissWater = rates[0];
  double dissAir   = rates[1];
  
  if (pid() == 0) { 

    char name[80];

    fflush(stderr);
    sprintf (name,"./ke_bud_air.out");
    FILE * fpair = fopen(name,"a");
    fprintf (fpair, "%8E %8E %8E %8E %8E\n", t, 1.0*i,
		    keAir/2., gpeAir, dissAir);
    fclose(fpair);

    fflush(stderr);
    sprintf (name,"./ke_bud_water.out");
    FILE * fpwater = fopen(name,"a");
    fprintf (fpwater, "%8E %8E %8E %8E %8E\n", t, 1.0*i,
		      keWat/2., gpeWat, dissWater); 
    fclose(fpwater);
    
  }

}

/**
We use Basilisk view (and output_ppm()) to display animations of the
results. */

#define POPEN(name, mode) fopen (name ".ppm", mode)

event movies (t = 0; t <= T0_*end_sim; t += T0_/32) {

  // We do simple movies of the volume fraction, level of refinement fields.

  scalar omega[];
  vorticity (u, omega);
  view (width = 800, height = 600, fov = 18.8);
  clear();

  // We repeat the drawing periodically in the x-direction. 
  
  for (double x = -L0; x <= L0; x += L0)
    translate (x) {
      draw_vof ("f");
      squares ("omega", linear = true, max=50, min=-50);
    }
  {
    static FILE * fp = POPEN ("omega", "a");
    save (fp = fp);
    fflush(fp);
  }
}

/**
## Dump/restore

To be able to restart, we dump the entire simulation at regular
intervals. */

event snapshot (t = 0; t <= T0_*end_sim; t += T0_) {
  dump ("dump.bin");
}

/**
## End 
*/

event end (t = T0_*end_sim) {
  dump ("end.bin");
}

/**
## Mesh adaptation

On trees, we adapt the mesh according to the error on volume fraction
and velocity. */

#if TREE
event adapt (i++) {
  adapt_wavelet ({f,u}, (double[]){femax,uemax,uemax,uemax}, MAXLEVEL, MINLEVEL);
}
#endif

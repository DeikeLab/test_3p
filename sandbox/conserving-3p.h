/**
# Momentum-conserving advection for the three-phase solver

Three-phase version of [navier-stokes/conserving.h](/src/navier-stokes/conserving.h),
to be included after [three-phase.h](three-phase.h). The momentum of each
phase, $q_i = f_i \rho_i \mathbf{u}$, is transported as a VOF tracer of
its own volume fraction $f_i$, with the same fluxes, and the velocity is
recovered from the total momentum. */

#define RHO3() rho(f1[], f2[], f3[])

#if TREE
static void momentum_refine (Point point, scalar u) {
  refine_bilinear (point, u);
  double rhou = 0.;
  foreach_child()
    rhou += cm[]*RHO3()*u[];
  double du = u[] - rhou/((1 << dimension)*(cm[] + SEPS)*RHO3());
  foreach_child()
    u[] += du;
}

static void momentum_restriction (Point point, scalar u)
{
  double rhou = 0.;
  foreach_child()
    rhou += cm[]*RHO3()*u[];
  u[] = rhou/((1 << dimension)*(cm[] + SEPS)*RHO3());
}
#endif // TREE

event defaults (i = 0)
{
  stokes = true;

#if TREE
  // f1, f2, f3 must be refined/restricted before the velocity components
  for (scalar f in {f3, f2, f1}) {
    int i = 0;
    while (all[i].i != f.i) i++;
    while (i > 0 && all[i].i)
      all[i] = all[i-1], i--;
    all[i] = f;
  }
  foreach_dimension() {
    u.x.refine = u.x.prolongation = momentum_refine;
    u.x.restriction = momentum_restriction;
    u.x.depends = list_add (u.x.depends, f1);
    u.x.depends = list_add (u.x.depends, f2);
    u.x.depends = list_add (u.x.depends, f3);
  }
#endif
}

event stability (i++)
  dtmax = timestep (uf, dtmax);

// boundary conditions and prolongation consistent with q_i = f_i rho_i u
#define Q_FUNCS(n)							\
  foreach_dimension()							\
  static double boundary_q##n##_x (Point neighbor, Point point,		\
				   scalar q, bool * data) {		\
    return clamp(f##n[],0.,1.)*rho##n*u.x[];				\
  }
Q_FUNCS(1)
Q_FUNCS(2)
Q_FUNCS(3)

#if TREE
#define Q_PROL(n)							\
  foreach_dimension()							\
  static void prolongation_q##n##_x (Point point, scalar q) {		\
    foreach_child()							\
      q[] = clamp(f##n[],0.,1.)*rho##n*u.x[];				\
  }
Q_PROL(1)
Q_PROL(2)
Q_PROL(3)
#endif

static scalar * interfaces1 = NULL;

event vof (i++) {
  vector q1[], q2[], q3[];
  for (scalar s in {q1, q2, q3})
    foreach_dimension()
      s.v.x.i = -1;   // not vectors
  for (scalar s in {q1}) s.depends = list_add (s.depends, f1);
  for (scalar s in {q2}) s.depends = list_add (s.depends, f2);
  for (scalar s in {q3}) s.depends = list_add (s.depends, f3);
  for (int b = 0; b < nboundary; b++)
    foreach_dimension() {
      q1.x.boundary[b] = boundary_q1_x;
      q2.x.boundary[b] = boundary_q2_x;
      q3.x.boundary[b] = boundary_q3_x;
    }
#if TREE
  foreach_dimension() {
    q1.x.prolongation = prolongation_q1_x;
    q2.x.prolongation = prolongation_q2_x;
    q3.x.prolongation = prolongation_q3_x;
  }
#endif

  foreach()
    foreach_dimension() {
      q1.x[] = clamp(f1[],0.,1.)*rho1*u.x[];
      q2.x[] = clamp(f2[],0.,1.)*rho2*u.x[];
      q3.x[] = clamp(f3[],0.,1.)*rho3*u.x[];
    }

  foreach_dimension()
    q1.x.gradient = q2.x.gradient = q3.x.gradient = u.x.gradient;

  // attach each phase momentum to its own volume fraction and advect
  scalar * t1 = f1.tracers, * t2 = f2.tracers, * t3 = f3.tracers;
  f1.tracers = list_concat (t1, (scalar *){q1});
  f2.tracers = list_concat (t2, (scalar *){q2});
  f3.tracers = list_concat (t3, (scalar *){q3});
  vof_advection ({f1, f2, f3}, i);
  free (f1.tracers), free (f2.tracers), free (f3.tracers);
  f1.tracers = t1, f2.tracers = t2, f3.tracers = t3;

  // velocity from total momentum (density floored as in three-phase.h)
  foreach()
    foreach_dimension()
      u.x[] = (q1.x[] + q2.x[] + q3.x[])/rhom(f1[], f2[], f3[]);

  // the default vof() event must not advect f1, f2, f3 a second time
  interfaces1 = interfaces, interfaces = NULL;
}

event tracer_advection (i++) {
  interfaces = interfaces1;
}

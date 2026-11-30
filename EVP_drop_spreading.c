#define FILTERED 1
// #define mu(f)  (1./(clamp(f,0.,1.)*(1./mu1 - 1./mu2) + 1./mu2))

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "curvature.h"
#include "distance.h"
#include "log-conform.h"
#include "reduced.h"
#include "fractions.h"

#define LEVEL 8

// Geometrical parameters
#define L (5.45)                   // Size of the domain
#define R0 (3.)                    // Initial non-dimensional radius (R0/H)
#define h_inf 0.1                  // Height of liquid layer

#define DT_MAX (1e-4)              // Maximum time step
#define T_MAX (30.)             // Simulation time
#define DT_LOG (3e-1)           // Saving time step in the log file
#define DT_ASCII (3e-1)         // Saving time step for ASCII files

// Physical properties
#define Y (0.91)                   // Yield number
#define pl (0.39)                  // Power-law index
#define Re (0.07)                  // Reynolds number
#define Bo (3.38)                   // Bond number
#define Wi (0.27)                  // Weissenberg number
#define beta (0.89)                // Ratio between solvent viscosity and total viscosity
#define A (0.)                     // Amplitude of acceleration  
#define dens_ratio (1e-3)          // Density ratio (gas/liquid)
#define visc_ratio (1e-3)          // Viscosity ratio (gas/liquid)

// Boundary conditions
// RIGHT
u.n[right] = neumann(0.);
p[right] = dirichlet(0.);
pf[right] = dirichlet(0.);
f[right] = dirichlet(0.);
// LEFT
u.t[left] = dirichlet(0.);
u.n[left] = dirichlet(0.);
tau_qq[left] = dirichlet(0.);
f[left] = neumann(0.);
// TOP
f[top] = dirichlet(x<=h_inf ? 1. : 0.);


scalar tau_norm[], yielded[], mupv[], lambdav[], k[];
double tau_y;           // Yield stress

int main() {

  size (L);
  init_grid (1 << LEVEL);

  // Create a folder named output where all the simulation VTKs are stored.
  char comm[80];
  sprintf (comm, "mkdir -p outputASCII");
  system(comm);

  rho1 = 1.;
  rho2 = dens_ratio;
  tau_y = Y;
  mu1 = beta/Re;
  mu2 = visc_ratio/Re;
  f.sigma = 1./Bo;

  mup = mupv;
  lambda = lambdav;
  
  DT = DT_MAX;        // Maximum time step for integration
  NITERMIN  = 3;      // Min number of linear solver iterations (default 1)
  // NITERMAX  = 200;    // Max number of linear solver iterations (default 100)
  TOLERANCE = 1e-6;   // Linear solver tolerance (default 1e-3)
  
  run();
}

// Initial shape of the drop
event init (t = 0.) {

  scalar s = tau_p.x.x;
  s[left] = dirichlet(0.);

  fraction (f, min(h_inf + ((y<=R0) ? R0*(1-pow(y/R0,2.)) : 0.) -x, L-y));

}

// Acceleration of the system
event acceleration (i++) {
  face vector av = a;
  foreach_face(x){
    av.x[] = -(1.+A);
  }
}

event properties (i++) {
  double ff = 0.99;
  foreach(){
      tau_norm[] = sqrt(0.5)*sqrt(sq(tau_p.x.y[]) + sq(tau_p.y.x[]) + sq((2.*tau_p.x.x[]-tau_p.y.y[]-tau_qq[])/3.) + sq((2.*tau_p.y.y[]-tau_p.x.x[]-tau_qq[])/3.)+ sq((2.*tau_qq[]-tau_p.y.y[]-tau_p.x.x[])/3.));

      if (tau_norm[] <= tau_y && f[] > ff){
          k[]=1e-20;
          mupv[]=(1.-beta)/(k[]*Re);
          lambdav[]=Wi/k[];
      }
      else if (f[] < 1. - ff){
          mupv[]=0.;
          lambdav[]=0.;
      }
      else if (tau_norm[] > tau_y && f[] > ff){
          k[]=pow((1.-beta)/Re,(pl-1.)/pl)*pow((tau_norm[]-tau_y)/pow(tau_norm[],pl),1./pl);
          mupv[]=(1.-beta)/(k[]*Re);
          lambdav[]=Wi/k[];
      }

      else if (f[] > 1. - ff && f[] < ff){
        
          int c1, c2, c3, c4;
          c1 = c2 = c3 = c4 = 1.;
          if (f[-1,0] > 1. - ff && f[-1,0] < ff)
              c1 = 0.;
          if (f[1,0] > 1. - ff && f[1,0] < ff)
              c2 = 0.;
          if (f[0,-1] > 1. - ff && f[0,-1] < ff)
              c3 = 0.;
          if (f[0,1] > 1. - ff && f[0,1] < ff)
              c4 = 0.;

          if (c1 == 0. && c2 == 0. && c3 == 0. && c4 ==0.){
              // printf("%d %d %d %d %g\n", c1, c2, c3, c4, f[]);
              mupv[]=0.;
              lambdav[]=0.;
          }
          else {
              mupv[] = max((mupv[-1,0]*c1 + mupv[1,0]*c2 + mupv[0,-1]*c3 + mupv[0,1]*c4) * f[] / (c1 + c2 + c3 + c4), 0.);
              lambdav[] = max((lambdav[-1,0]*c1 + lambdav[1,0]*c2 + lambdav[0,-1]*c3 + lambdav[0,1]*c4) * f[] / (c1 + c2 + c3 + c4), 0.);
          }
      }
  }
  boundary ({tau_norm, mupv, lambdav, k});

  foreach(){
      if(tau_norm[] > tau_y*f[] || f[] < ff){
        yielded[] = 1.;
      }
      else{
        yielded[] = 0.; 
      }
  }
  boundary ({yielded});
}

// Adaptation of the solution at every timestep 
#if TREE
event adapt (i++) {
  scalar kappa[];  // Curvature of the interface
  curvature(f, kappa);
  boundary ((scalar *){kappa});
  adapt_wavelet ((scalar *){f, kappa, tau_norm, u.x, u.y, tau_p.x.x, tau_p.x.y, tau_p.y.y, tau_qq, mup}, (double[]){1e-3, 1e-4, 1e-4, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-4},
		 maxlevel = LEVEL, minlevel = LEVEL - 4);
}
#endif

// Saving the height of the drop, kinetic energy and yielded volume fraction as a function of time
// Requires "2> log" to save to text file
event logfile (t += DT_LOG; t <= T_MAX) {
  scalar pos[];
  position (f, pos, {1,0});
  double ke = 0.;
  foreach (reduction(+:ke)){
    ke += (2.*pi*y)*(0.5*rho(f[])*(sq(u.x[]) + sq(u.y[])))*sq(Delta);
  }
  // Total volume of liquid
  double vl = 0.;
  foreach (reduction(+:vl)){
    vl += (2.*pi*y)*f[]*sq(Delta);
  }
  // Yielded volume
  double vy = 0.;
  foreach (reduction(+:vy)){
    vy += (2.*pi*y)*yielded[]*f[]*sq(Delta);
  }
  // mean height
  double hmean = 0.;
  foreach (reduction(+:hmean)){
    hmean += (2.*pi*y)*x*f[]*sq(Delta);
  }
  hmean=hmean/vl;

  fprintf (stderr, "%g %g %g %g %g %g %g\n", t, statsf(pos).max, hmean, ke, vl, vy, dt);
}

// Saving the solution into ASCII files
int counter4 = 0;
event output_fields (t += DT_ASCII; t <= T_MAX) {
  FILE * fp;
  char name[80];
  sprintf(name, "outputASCII/out-%d.dat", counter4);
  fp = fopen(name, "w");

  foreach() {
    if (y<=3) {
      fprintf(fp, "%g %g %g %g %g %g\n", x, y, u.x[], u.y[], tau_norm[], f[]);
    }
  }
  fclose(fp);
  counter4 +=1;
}

event snapshot (t = T_MAX) {
  char name[80];
  sprintf (name, "snapshot_A0");
  scalar pid[];
  foreach()
    pid[] = fmod(pid()*(npe() + 37), npe());
  dump (name);
}
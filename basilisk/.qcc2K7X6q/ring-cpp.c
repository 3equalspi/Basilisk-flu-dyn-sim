@if _XOPEN_SOURCE < 700
  @undef _XOPEN_SOURCE
  @define _XOPEN_SOURCE 700
@endif
@if _GNU_SOURCE
@include <stdint.h>
@include <string.h>
@include <fenv.h>
@endif
#define _CATCH
#define dimension 2
#define BGHOSTS 2
#include "common.h"
#include "grid/quadtree.h"
#ifndef BASILISK_HEADER_0
#define BASILISK_HEADER_0
#line 1 "ring.c"
/**
  Ring Fountain – Axisymmetric (compile‑clean, running)

  Coordinates (axi.h):
    x = axial/vertical.  x > 0 is above the undisturbed surface.
    y = radial (r).      y ≥ 0 (symmetry axis at y = 0).

  Non‑dimensionalisation: length = Ro, velocity = U = sqrt(2 g h0).
*/

#include "axi.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "tension.h"

#define Ri_ND   (0.005/0.015)   /* inner radius */
#define Ro_ND   1.0
#define T_ND    (0.002/0.015)   /* thickness */

#define XBELOW  2.5
#define XABOVE  5.5
#define LBOX    (XBELOW + XABOVE)

int maxlevel = 10;

double Fr, g_nd;
double ring_z, ring_vz;
int    ring_active, ring_submerged;

/* Signed distance to the ring: <0 inside, >0 outside */
static double ring_sdf (double x, double y)
{
  double dz = fabs(x - ring_z) - T_ND/2.;
  double dr = fmax(Ri_ND - y, y - Ro_ND);
  if (dz > 0. && dr > 0.)
    return sqrt(dz*dz + dr*dr);
  return fmax(dz, dr);
}

/* Outward normal to ring surface */
static void ring_normal (double x, double y, double *nx, double *ny)
{
  double eps = 1e-5;
  double gx = (ring_sdf(x+eps,y) - ring_sdf(x-eps,y)) / (2.*eps);
  double gy = (ring_sdf(x,y+eps) - ring_sdf(x,y-eps)) / (2.*eps);
  double mag = sqrt(gx*gx + gy*gy) + 1e-30;
  *nx = gx/mag;
  *ny = gy/mag;
}

int main ()
{
  double Ro    = 0.015;
  double h0    = 0.17;
  double gp    = 9.81;
  double rho_w = 1000.0, mu_w = 1e-3, sigma_w = 0.072;
  double rho_a = 1.2, mu_a = 1.8e-5;

  double U  = sqrt(2.*gp*h0);
  double Re = rho_w*U*Ro/mu_w;
  Fr = U / sqrt(gp*Ro);
  g_nd = 1./(Fr*Fr);
  double We = rho_w*U*U*Ro/sigma_w;

  fprintf (stderr,
    "U=%.3f m/s  Re=%.0f  Fr=%.4f  We=%.0f  g_nd=%.5f\n",
    U, Re, Fr, We, g_nd);

  rho1 = 1.0;           rho2 = rho_a/rho_w;
  mu1  = 1.0/Re;        mu2  = (mu_a/mu_w)/Re;
  f.sigma = 1.0/We;

  size (LBOX);
  origin (-XBELOW, 0.);
  init_grid (1 << 7);

  CFL = 0.4;
  DT  = 1e-3;

  run ();
}

event init (t = 0)
{
  double x_bot = 1.0;
  ring_z       = x_bot + T_ND/2.;
  double v0sq  = 1.0 - 2.*g_nd*x_bot;
  ring_vz      = (v0sq > 0.) ? -sqrt(v0sq) : -1.0;
  ring_active  = 1;
  ring_submerged = 0;

  fprintf (stderr, "Ring init: z=%.4f vz=%.5f\n", ring_z, ring_vz);

  /* Create embedded solid */
  solid (cs, fs, ring_sdf (x, y));

  /* Symmetry axis and far‑field boundary conditions (only for fluid fields) */
  u.n[left]  = 0.;
  u.t[left]  = neumann(0.);
  p[left]    = neumann(0.);
  f[left]    = neumann(0.);

  u.n[right] = neumann(0.);
  u.t[right] = neumann(0.);
  p[right]   = dirichlet(0.);
  f[right]   = neumann(0.);

  u.n[top]   = neumann(0.);
  u.t[top]   = neumann(0.);
  p[top]     = dirichlet(0.);
  f[top]     = neumann(0.);

  u.n[bottom] = neumann(0.);
  u.t[bottom] = neumann(0.);
  p[bottom]   = dirichlet(0.);
  f[bottom]   = neumann(0.);

  /* Water below x = 0 */
  fraction (f, -x);

  foreach() {
    u.x[] = 0.;
    u.y[] = 0.;
  }

  /* Hydrostatic pressure */
  foreach()
    p[] = (f[] > 0.5) ? g_nd * fmax(0., -x) : 0.;

  boundary ({f, u, p});
}

event update_solid (i++, first)
{
  solid (cs, fs, ring_sdf (x, y));
  /* Force fluid inside the solid to match ring velocity */
  foreach() {
    if (cs[] < 1.0 && ring_active) {
      u.x[] = ring_vz;
      u.y[] = 0.;
    }
  }
  boundary ({u});
}

event ring_dynamics (i++)
{
  if (!ring_active) return 0;

  ring_submerged = (ring_z - T_ND/2. < 0.);

  if (!ring_submerged) {
    ring_vz -= g_nd * dt;
  } else {
    double Ro   = 0.015;
    double U    = 1.826;
    double A    = M_PI*(0.015*0.015 - 0.005*0.005);
    double V    = A * 0.002;
    double ma   = (8./3.)*1000.*pow(0.015,3.)*(1.-pow(0.005/0.015,3.));
    double meff = 0.01215 + ma;

    double v_phys = ring_vz * U;
    double F_grav = (0.01215 - 1000.*V) * 9.81;
    double F_drag = 0.5 * 1000. * A * v_phys * fabs(v_phys);
    double a_phys = (F_grav - F_drag) / meff;
    double a_nd   = a_phys * Ro / (U*U);

    ring_vz += a_nd * dt;
  }

  ring_z += ring_vz * dt;

  if (ring_z + T_ND/2. < -(XBELOW - 0.1))
    ring_active = 0;

  fprintf (stderr, "t=%.3f  z=%.4f  vz=%.5f  sub=%d\n",
           t, ring_z, ring_vz, ring_submerged);
  return 0;
}

event acceleration (i++)
{
  face vector av = a;
  foreach_face(x)
    av.x[] -= g_nd;
}

event jet_height (t = 0; t += 0.05; t <= 20.)
{
  double r_axis = 5. * LBOX / (1 << maxlevel);
  double H_jet  = 0.;
  foreach() {
    if (cs[] > 0. && y < r_axis && x > 0. && f[] > 0.1 && x > H_jet)
      H_jet = x;
  }
  printf ("t=%.4f  H_nd=%.5f  H_m=%.5f  ring_z=%.4f  vz=%.5f\n",
          t, H_jet, H_jet*0.015, ring_z, ring_vz);
  fflush (stdout);
}

/* Adaptive refinement */
event adapt (i++)
{
  scalar rdist[];
  foreach()
    rdist[] = fabs (ring_sdf (x, y));
  boundary ({rdist});

  /* Coarsen far‑field air */
  unrefine (f[] < 0.01 && rdist[] > 1.0 && level > 5);

  adapt_wavelet ({f, cs, rdist, u.x, u.y},
                 (double[]){0.003, 0.003, 0.01, 0.02, 0.02},
                 maxlevel, 4);

  refine (y < 4.*LBOX/(1<<maxlevel) && level < maxlevel - 1);
  refine (rdist[] < 2.*LBOX/(1<<maxlevel) && level < maxlevel);
}

/* Optional PPM output (your custom functions unchanged) */
#include "view.h"
static void write_ppm_vof (const char *fname)
{
  const int W = 600, H = 600;
  const double vis_ymax = 2.5;
  FILE *fp = fopen (fname, "w");
  if (!fp) return;
  fprintf (fp, "P6\n%d %d\n255\n", W, H);
  for (int i = 0; i < H; i++) {
    double xv = XABOVE - (double)i/(H-1) * LBOX;
    for (int j = 0; j < W; j++) {
      double yv = (double)j/(W-1) * vis_ymax;
      if (yv < 1e-5) yv = 1e-5;
      unsigned char r, g, b;
      if (ring_active && ring_sdf(xv,yv) < 0.) {
        r=40; g=42; b=46;
      } else {
        double fv = interpolate (f, xv, yv);
        fv = fmax(0., fmin(1., fv));
        r = (unsigned char)(21.  + (1.-fv)*219.);
        g = (unsigned char)(101. + (1.-fv)*143.);
        b = (unsigned char)(192. + (1.-fv)*53.);
      }
      double px_x = LBOX/(H-1);
      if (fabs(xv) < 0.7*px_x) { r=200; g=30; b=30; }
      fputc(r,fp); fputc(g,fp); fputc(b,fp);
    }
  }
  fclose (fp);
}

static void write_ppm_vort (const char *fname)
{
  scalar omega[];
  foreach() {
    omega[] = (cs[] > 0.) ?
              (u.y[1,0] - u.y[-1,0] - u.x[0,1] + u.x[0,-1]) / (2.*Delta) : 0.;
  }
  boundary ({omega});

  const int W = 600, H = 600;
  const double vis_ymax = 2.5, omega_max = 20.;
  FILE *fp = fopen (fname, "w");
  if (!fp) return;
  fprintf (fp, "P6\n%d %d\n255\n", W, H);
  for (int i = 0; i < H; i++) {
    double xv = XABOVE - (double)i/(H-1) * LBOX;
    for (int j = 0; j < W; j++) {
      double yv = fmax((double)j/(W-1)*vis_ymax, 1e-5);
      unsigned char r, g, b;
      if (ring_active && ring_sdf(xv,yv) < 0.) {
        r=40; g=42; b=46;
      } else {
        double ov = interpolate (omega, xv, yv) / omega_max;
        ov = fmax(-1., fmin(1., ov));
        if (ov < 0.) {
          r = (unsigned char)(255.*(1.+ov));
          g = (unsigned char)(255.*(1.+ov));
          b = 255;
        } else {
          r = 255;
          g = (unsigned char)(255.*(1.-ov));
          b = (unsigned char)(255.*(1.-ov));
        }
      }
      double px_x = LBOX/(H-1);
      if (fabs(xv) < 0.7*px_x) { r=200; g=30; b=30; }
      fputc(r,fp); fputc(g,fp); fputc(b,fp);
    }
  }
  fclose (fp);
}

event visual (t = 0; t += 0.05; t <= 20.)
{
  static int frame = 0;
  char fname[64];
  snprintf (fname, sizeof(fname), "vof_%04d.ppm", frame);
  write_ppm_vof (fname);
  snprintf (fname, sizeof(fname), "vort_%04d.ppm", frame++);
  write_ppm_vort (fname);
}

#endif

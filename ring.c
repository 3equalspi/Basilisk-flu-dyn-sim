#define FILTERED 1

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "tag.h"
#define Ri_ND  (0.005/0.015)
#define Ro_ND  1.0
#define T_ND   (0.002/0.015)
#define XBELOW  10.0
#define XABOVE   7.0
#define LBOX    (XBELOW + XABOVE)
#define RING_FLOOR  (-XBELOW + T_ND/2. + 0.05)
#define ETA  0.05
#define VIS_YMAX   3.5
#define VIS_XMIN  (-XBELOW)
#define VIS_N      600

int maxlevel = 9;
double Fr, g_nd, U_phys;
double meff_phys, A_phys, V_phys;
double ring_z, ring_vz;
int    ring_active;
int    ring_submerged;
int    ring_settled;

static double ring_sdf (double xv, double yv)
{
  double dz = fabs (xv - ring_z) - T_ND/2.;
  double dr = fmax (Ri_ND - yv, yv - Ro_ND);
  if (dz > 0. && dr > 0.) return sqrt (sq(dz) + sq(dr));
  return fmax (dz, dr);
}

static double ring_mask (double xv, double yv)
{
  return (ring_sdf(xv, yv) < 0.) ? 1. : 0.;
}

int main ()
{
  double Ro = 0.015, Ri = 0.005, t_ring = 0.002;
  double h0 = 0.17,  gp = 9.81;
  double rho_w = 1000., mu_w = 1e-3, sigma_w = 0.072;
  double rho_a =   1.2, mu_a = 1.8e-5;
  double m_ring = 0.01215;

  U_phys = sqrt (2.*gp*h0);
  double Re  = rho_w*U_phys*Ro/mu_w;
  Fr         = U_phys / sqrt (gp*Ro);
  g_nd       = 1./(Fr*Fr);
  double We  = rho_w*U_phys*U_phys*Ro/sigma_w;

  A_phys    = M_PI*(Ro*Ro - Ri*Ri);
  V_phys    = A_phys * t_ring;
  double ma = (8./3.)*rho_w*pow(Ro,3.)*(1.-pow(Ri/Ro,3.));
  meff_phys = m_ring + ma;

  fprintf (stderr,
    "U=%.3f m/s  Re=%.0f  Fr=%.4f  We=%.0f\n"
    "Cell=%.4f ND = %.3f mm\n"
    "Tank: depth=%.0f mm  headroom=%.0f mm\n"
    "Ring floor at x_nd=%.4f  (%.1f mm below surface)\n",
    U_phys, Re, Fr, We,
    LBOX/(1<<maxlevel), LBOX/(1<<maxlevel)*Ro*1000.,
    XBELOW*Ro*1000., XABOVE*Ro*1000.,
    (double)RING_FLOOR, -(double)RING_FLOOR*Ro*1000.);

  rho1 = 1.;
  rho2 = rho1 / (rho_w/rho_a);
  mu1  = 1./Re;
  mu2  = (mu_a/mu_w)/Re;
  f.sigma = 1./We;

  G.x = -g_nd;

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
  ring_z        = x_bot + T_ND/2.;
  double v0sq   = 1.0 - 2.*g_nd*x_bot;
  ring_vz       = (v0sq > 0.) ? -sqrt(v0sq) : -1.0;
  ring_active   = 1;
  ring_submerged = 0;
  ring_settled   = 0;

  fprintf (stderr, "Ring init: z=%.4f  vz=%.5f\n", ring_z, ring_vz);

  fraction (f, -x);
  foreach () { u.x[] = 0.; u.y[] = 0.; }
  boundary ({f, u});
}

event ring_dynamics (i++)
{
  if (!ring_settled) {
    ring_submerged = (ring_z - T_ND/2. < 0.);

    if (!ring_submerged) {
      /* Free-fall in air */
      ring_vz -= g_nd * dt;
    } else {
      /* Submerged: gravity + buoyancy + pressure drag */
      double v_phys = ring_vz * U_phys;
      double F_grav = (0.01215 - 1000.*V_phys) * 9.81;
      double F_drag = 0.5 * 1000. * A_phys * v_phys * fabs(v_phys);
      double a_nd   = (F_grav - F_drag) / meff_phys * 0.015 / (U_phys*U_phys);
      ring_vz += a_nd * dt;
    }

    ring_z += ring_vz * dt;

    /* Floor contact: clamp and freeze */
    if (ring_z <= RING_FLOOR) {
      ring_z      = RING_FLOOR;
      ring_vz     = 0.;
      ring_settled = 1;
      fprintf (stderr, "*** Ring settled on floor at t=%.3f  z=%.4f ***\n",
               t, ring_z);
    }
  }
  /* ring_active always remains 1 */

  fprintf (stderr, "t=%.3f  z=%.4f  vz=%.5f  sub=%d  settled=%d\n",
           t, ring_z, ring_vz, ring_submerged, ring_settled);
}

event acceleration (i++)
{
  if (ring_submerged) {
    face vector av = a;
    double dx_cell = LBOX / (double)(1 << maxlevel);
    double prox    = 3. * dx_cell;

    foreach_face (x) {
      double fface = 0.5*(f[] + f[-1,0]);
      double dsdf  = ring_sdf (x, y);
      if (dsdf < 0. && fface > 0.1 && fabs(dsdf) < prox)
        av.x[] += (ring_vz - u.x[]) / ETA;
    }
    foreach_face (y) {
      double fface = 0.5*(f[] + f[0,-1]);
      double dsdf  = ring_sdf (x, y);
      if (dsdf < 0. && fface > 0.1 && fabs(dsdf) < prox)
        av.y[] += (0. - u.y[]) / ETA;
    }
  }
}
event velocity (i++)
{
  foreach () {
    double m = ring_mask (x, y);
    if (m > 0.) {
      u.x[] = ring_vz;   /* 0 when settled */
      u.y[] = 0.;
    }
  }
  boundary ({u});
}

event jet_height (t = 0; t += 0.05; t <= 20.)
{
  double dx_cell = LBOX / (double)(1 << maxlevel);
  double r_axis  = 5. * dx_cell;
  double H_jet   = 0.;

  foreach ()
    if (y < r_axis && x > 0. && f[] > 0.1 && x > H_jet)
      H_jet = x;

  printf ("t=%.4f  H_nd=%.5f  H_m=%.5f  ring_z=%.4f  vz=%.5f  settled=%d\n",
          t, H_jet, H_jet*0.015, ring_z, ring_vz, ring_settled);
  fflush (stdout);
}

static double safe_sample (scalar s, double xv, double yv, double bg)
{
  if (xv < -XBELOW+1e-5 || xv > XABOVE-1e-5) return bg;
  if (yv < 1e-4          || yv > LBOX-1e-5)   return bg;
  if (ring_sdf(xv,yv) < -1e-6) return bg;
  double v = interpolate (s, xv, yv);
  return isfinite(v) ? v : bg;
}

static void write_ppm_vof (const char *fname)
{
  FILE *fp = fopen (fname, "w");
  if (!fp) return;
  fprintf (fp, "P6\n%d %d\n255\n", VIS_N, VIS_N);

  double xrange = XABOVE - VIS_XMIN;
  double px_x   = xrange   / (VIS_N - 1);
  double px_y   = VIS_YMAX / (VIS_N - 1);

  for (int i = 0; i < VIS_N; i++) {
    double xv = XABOVE - i * px_x;
    for (int j = 0; j < VIS_N; j++) {
      double yv = fmax (j * px_y, 1e-4);
      unsigned char r, g, b;

      if (ring_sdf(xv,yv) < 0.) {
        r=40; g=42; b=46;
      } else {
        double fv = safe_sample (f, xv, yv, -1.);
        if (fv < 0.) { r=220; g=225; b=230; }
        else {
          fv = fmax(0., fmin(1., fv));
          r = (unsigned char)(21.  + (1.-fv)*219.);
          g = (unsigned char)(101. + (1.-fv)*143.);
          b = (unsigned char)(192. + (1.-fv)*53. );
        }
      }
      if (fabs(xv) < 0.7*px_x) { r=200; g=30; b=30; }
      fputc(r,fp); fputc(g,fp); fputc(b,fp);
    }
  }
  fclose (fp);
}

static void write_ppm_vort (const char *fname)
{
  scalar omega[];
  vorticity (u, omega);

  FILE *fp = fopen (fname, "w");
  if (!fp) return;
  fprintf (fp, "P6\n%d %d\n255\n", VIS_N, VIS_N);

  double xrange = XABOVE - VIS_XMIN;
  double px_x   = xrange   / (VIS_N - 1);
  double px_y   = VIS_YMAX / (VIS_N - 1);
  double wmax   = 30.;

  for (int i = 0; i < VIS_N; i++) {
    double xv = XABOVE - i * px_x;
    for (int j = 0; j < VIS_N; j++) {
      double yv = fmax (j * px_y, 1e-4);
      unsigned char r, g, b;

      if (ring_sdf(xv,yv) < 0.) {
        r=40; g=42; b=46;
      } else {
        double ov = safe_sample(omega, xv, yv, 0.) / wmax;
        ov = fmax(-1., fmin(1., ov));
        if (ov < 0.) {
          r=(unsigned char)(255.*(1.+ov)); g=r; b=255;
        } else {
          r=255; g=(unsigned char)(255.*(1.-ov)); b=g;
        }
      }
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
  snprintf (fname, sizeof(fname), "vof_%04d.ppm",  frame);   write_ppm_vof  (fname);
  snprintf (fname, sizeof(fname), "vort_%04d.ppm", frame++); write_ppm_vort (fname);
}

event adapt (i++)
{
  double dx_cell = LBOX / (double)(1 << maxlevel);
  double r_axis  = 5. * dx_cell;

  double x_tip = -XBELOW;
  foreach ()
    if (y < r_axis && x > 0. && f[] > 0.1 && x > x_tip)
      x_tip = x;

  adapt_wavelet ({f, u.x, u.y},
                 (double[]){0.003, 0.02, 0.02},
                 maxlevel, 4);

  refine (sqrt(sq(x - x_tip) + sq(y)) < 0.3 && level < maxlevel);
  refine (sqrt(sq(x - ring_z) + sq(y - Ri_ND)) < 4.*dx_cell
          && level < maxlevel);
  refine (sqrt(sq(x - ring_z) + sq(y - Ro_ND)) < 4.*dx_cell
          && level < maxlevel);

  refine (y < 4.*dx_cell && level < maxlevel - 1);

  scalar rdist[];
  foreach ()
    rdist[] = fabs (ring_sdf (x, y));
  unrefine (f[] < 0.01 && rdist[] > 0.8 && level > 5);

  foreach_boundary (left) {
    if (f[] < 1. && f[0,1] >= 1. && f[0,-1] >= 1.) f[] = 1.;
    if (f[] > 0. && f[0,1] <= 0. && f[0,-1] <= 0.) f[] = 0.;
  }
  foreach_boundary (top) {
    if (f[] < 1. && f[1,0] >= 1. && f[-1,0] >= 1.) f[] = 1.;
    if (f[] > 0. && f[1,0] <= 0. && f[-1,0] <= 0.) f[] = 0.;
  }
  boundary ({f});
}

event clean_droplets (i += 10)
{
  remove_droplets (f, 3);
}

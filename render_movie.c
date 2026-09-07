#include "two-phase.h"
#include "view.h"
#include "lambda2.h"

int main() {
  rho1 = 1.0; rho2 = 1.0/1000.;
  mu1 = 1./100.25; mu2 = 1./(100.*100.25);
  f.sigma = 1./10.;

  for (int i = 21; i <= 110; i++) {
    char dumpname[80];
    sprintf (dumpname, "dump-%03d", i);
    if (restore (file = dumpname)) {
      // Start camera
      view (fov = 5.0278, quat = {-0.0487657,0.654023,0.0506598,0.7532},
            tx = -0.00353642, ty = -0.302285, width = 300, height = 800);
      
      // Apply travelling for t > 50
      double t_here = (double)i;
      if (t_here > 50. && t_here <= 60.) {
        double alpha = (t_here - 50.)/10.;
        double fov = 5.0278 + alpha*(2.07254 - 5.0278);
        double tx = -0.00353642 + alpha*(-0.0022909 + 0.00353642);
        double ty = -0.302285 + alpha*(-0.402237 + 0.302285);
        view (fov = fov, quat = {-0.0487657,0.654023,0.0506598,0.7532},
              tx = tx, ty = ty, width = 300, height = 800);
      } else if (t_here > 60.) {
        view (fov = 2.07254,
              quat = {-0.0487657,0.654023,0.0506598,0.7532},
              tx = -0.00644264, ty = -0.741016, width = 300, height = 800);
      }
      
      clear();
      draw_vof ("f", fc = {0.13,0.47,0.77});
      scalar l2[];
      lambda2 (u, l2);
      isosurface ("l2", -0.0002);
      
      char imgname[80];
      sprintf (imgname, "frame-%04d.ppm", i);
      save (imgname);
      printf ("Rendered frame %d\n", i);
    }
  }
}

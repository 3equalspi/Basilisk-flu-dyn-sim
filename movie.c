#include "two-phase.h"
#include "view.h"
#if dimension == 3
# include "lambda2.h"
#endif

int main (int argc, char * argv[]) {
  // Set the same parameters as the original simulation
  rho1 = 1.0;
  rho2 = 1.0/1000.;
  mu1 = 1./100.25;
  mu2 = 1./(100.*100.25);
  f.sigma = 1./10.;
  
  // Load each dump file and render
  for (int i = 1; i <= 110; i++) {
    char name[80];
    sprintf (name, "dump-%03d", i);
    if (restore (file = name)) {
      // Clear and draw
      clear();
      view (fov = 5.0278, quat = {-0.0487657,0.654023,0.0506598,0.7532},
            tx = -0.00353642, ty = -0.302285, width = 800, height = 600);
      draw_vof ("f", fc = {0.13,0.47,0.77});
#if dimension == 3
      scalar l2[];
      lambda2 (u, l2);
      isosurface ("l2", -0.0002);
#endif
      char img[80];
      sprintf (img, "frame-%04d.ppm", i);
      save (img);
    } else {
      break;  // No more dumps
    }
  }
}

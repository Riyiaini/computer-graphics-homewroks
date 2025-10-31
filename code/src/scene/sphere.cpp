#include "sphere.h"

#include <cmath>

#include "pathtracer/bsdf.h"
#include "util/sphere_drawing.h"

namespace CGL {
namespace SceneObjects {

bool Sphere::test(const Ray &r, double &t1, double &t2) const {

  // TODO (Part 1.4):
  // Implement ray - sphere intersection test.
  // Return true if there are intersections and writing the
  // smaller of the two intersection times in t1 and the larger in t2.


  return true;

}

bool Sphere::has_intersection(const Ray &r) const {

  // TODO (Part 1.4):
  // Implement ray - sphere intersection.
  // Note that you might want to use the the Sphere::test helper here.

  Vector3D E = this->o - r.o;
  double w = dot(E, r.d);
  double e2 = E.norm2();
  double d2 = e2 - w * w;
  
  if (e2 <= r2) {
    // ray originate from interior of the sphere
    return false;
  }

  double h2 = e2 - w * w;

  return h2 <= r2 && w > 0;  
}

bool Sphere::intersect(const Ray &r, Intersection *i) const {

  // TODO (Part 1.4):
  // Implement ray - sphere intersection.
  // Note again that you might want to use the the Sphere::test helper here.
  // When an intersection takes place, the Intersection data should be updated
  // correspondingly.

  Vector3D E = this->o - r.o;
  double w = dot(E, r.d);
  double e2 = E.norm2();
  double d2 = e2 - w * w;
 
  if (e2 < r2) {
    // ray originate from interior of the sphere
    double t = sqrt(r2 - d2) + w;

    if (t > r.max_t || t < r.min_t) {
      return false;
    }
    Vector3D isect = r.o + t * r.d;
    Vector3D n = isect - r.o;
    n.normalize();
    r.max_t = t;

    i->t = t;
    i->primitive = this;
    i->bsdf = this->get_bsdf();
    i->n = n;

    return true;
  }

  if (d2 <= r2) {
    if (w <= 0) {
      return false;
    }
    double t = w - sqrt(r2 - d2);
    if (t > r.max_t || t < r.min_t) {
      return false;
    }
    Vector3D isect = r.o + t * r.d;
    Vector3D n = isect - this->o;
    n.normalize();
    r.max_t = t;

    i->t = t;
    i->primitive = this;
    i->bsdf = this->get_bsdf();
    i->n = n;

    return true;
  }

  return false;
}

void Sphere::draw(const Color &c, float alpha) const {
  Misc::draw_sphere_opengl(o, r, c);
}

void Sphere::drawOutline(const Color &c, float alpha) const {
  // Misc::draw_sphere_opengl(o, r, c);
}

} // namespace SceneObjects
} // namespace CGL

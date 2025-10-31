#include "triangle.h"

#include "CGL/CGL.h"
#include "GL/glew.h"

namespace CGL {
namespace SceneObjects {

Triangle::Triangle(const Mesh *mesh, size_t v1, size_t v2, size_t v3) {
  p1 = mesh->positions[v1];
  p2 = mesh->positions[v2];
  p3 = mesh->positions[v3];
  n1 = mesh->normals[v1];
  n2 = mesh->normals[v2];
  n3 = mesh->normals[v3];
  bbox = BBox(p1);
  bbox.expand(p2);
  bbox.expand(p3);

  bsdf = mesh->get_bsdf();
}

BBox Triangle::get_bbox() const { return bbox; }

bool Triangle::has_intersection(const Ray &r) const {
  // Part 1, Task 3: implement ray-triangle intersection
  // The difference between this function and the next function is that the next
  // function records the "intersection" while this function only tests whether
  // there is a intersection.

  Vector3D T = r.o - p1;
  Vector3D E1 = p2 - p1;
  Vector3D E2 = p3 - p1;
  // det[a b c]=a⋅(b×c)
  Vector3D h = cross(r.d, E2);
  double a = dot(E1, h);    // det[E1, D, E2]

  if (std::abs(a) < 1e-8) {
    // ray and triange plane are parallel 
    return false;
  }

  double f = 1.0 / a;
  double u = f * dot(T, h);   // u = det[T, D, E2] / det[E1, D, E2]
  if (u < 0 || u > 1) return false;

  Vector3D q = cross(T, E1);
  double v = f * dot(r.d, q); // v = det[D, T, E1] / det[E1, D, E2]
  if (v < 0 || u + v > 1) return false;

  double t = f * dot(E2, q);  // t = det[E2, T, E1] / det[E1, D, E2] 
  if (t < 0) return false;

  return true;
}

bool Triangle::intersect(const Ray &r, Intersection *isect) const {
  // Part 1, Task 3:
  // implement ray-triangle intersection. When an intersection takes
  // place, the Intersection data should be updated accordingly

  Vector3D T = r.o - p1;
  Vector3D E1 = p2 - p1;
  Vector3D E2 = p3 - p1;

  if (dot(cross(E1, E2), T) < 0) {
    std::swap(E1, E2);
  }

  // det[a b c]=a⋅(b×c)
  Vector3D h = cross(r.d, E2);
  double a = dot(E1, h);    // det[E1, D, E2]

  if (std::abs(a) < 1e-8) {
    // ray and triange plane are parallel 
    return false;
  }

  double f = 1.0 / a;
  double u = f * dot(T, h);   // u = det[T, D, E2] / det[E1, D, E2]
  if (u < 0 || u > 1) return false;

  Vector3D q = cross(T, E1);
  double v = f * dot(r.d, q); // v = det[D, T, E1] / det[E1, D, E2]
  if (v < 0 || u + v > 1) return false;

  double t = f * dot(E2, q);  // t = det[E2, T, E1] / det[E1, D, E2] 
  if (t < 0) return false;

  if (t >= r.max_t) {
    return false;
  }

  r.max_t = t;

  isect->t = t;
  isect->primitive = this;
  isect->bsdf = this->bsdf;
  isect->n = cross(E1, E2);
  isect->n.normalize();

  return true;
}


void Triangle::draw(const Color &c, float alpha) const {
  glColor4f(c.r, c.g, c.b, alpha);
  glBegin(GL_TRIANGLES);
  glVertex3d(p1.x, p1.y, p1.z);
  glVertex3d(p2.x, p2.y, p2.z);
  glVertex3d(p3.x, p3.y, p3.z);
  glEnd();
}

void Triangle::drawOutline(const Color &c, float alpha) const {
  glColor4f(c.r, c.g, c.b, alpha);
  glBegin(GL_LINE_LOOP);
  glVertex3d(p1.x, p1.y, p1.z);
  glVertex3d(p2.x, p2.y, p2.z);
  glVertex3d(p3.x, p3.y, p3.z);
  glEnd();
}

} // namespace SceneObjects
} // namespace CGL

#include "bsdf.h"

#include <algorithm>
#include <iostream>
#include <utility>

#include "application/visual_debugger.h"

using std::max;
using std::min;
using std::swap;

namespace CGL
{

  double fresnel(const Vector3D wo, double ior)
  {
    double cos_theta_i = abs_cos_theta(wo);
    bool entering = cos_theta_i > 0;
    double eta_i = entering ? 1.0 : ior;
    double eta_t = entering ? ior : 1.0;
    double eta = eta_i / eta_t;

    double sin2_theta_i = std::max(0.0, 1.0 - cos_theta_i * cos_theta_i);
    double sin2_theta_t = eta * eta * sin2_theta_i;

    if (sin2_theta_t >= 1.0)
    {
      return 1.0;
    }

    double cos_theta_t = std::sqrt(1.0 - sin2_theta_t);

    double R_parl = (eta_t * cos_theta_i - eta_i * cos_theta_t) /
                    (eta_t * cos_theta_i + eta_i * cos_theta_t);
    double R_perp = (eta_i * cos_theta_i - eta_t * cos_theta_t) /
                    (eta_i * cos_theta_i + eta_t * cos_theta_t);

    return (R_parl * R_parl + R_perp * R_perp) / 2.0;
  }

  // Mirror BSDF //

  Vector3D MirrorBSDF::f(const Vector3D wo, const Vector3D wi)
  {
    return Vector3D();
  }

  Vector3D MirrorBSDF::sample_f(const Vector3D wo, Vector3D *wi, double *pdf)
  {

    // TODO:
    // Implement MirrorBSDF
    reflect(wo, wi);
    *pdf = 1.0;
    return reflectance / abs_cos_theta(*wi);

  }

  void MirrorBSDF::render_debugger_node()
  {
    if (ImGui::TreeNode(this, "Mirror BSDF"))
    {
      DragDouble3("Reflectance", &reflectance[0], 0.005);
      ImGui::TreePop();
    }
  }

  // Microfacet BSDF //

  double MicrofacetBSDF::G(const Vector3D wo, const Vector3D wi)
  {
    return 1.0 / (1.0 + Lambda(wi) + Lambda(wo));
  }

  double MicrofacetBSDF::D(const Vector3D h)
  {
    // TODO: proj3-2, part 3
    // Compute Beckmann normal distribution function (NDF) here.
    // You will need the roughness alpha.

    return 1.0;
  }

  Vector3D MicrofacetBSDF::F(const Vector3D wi)
  {
    // TODO: proj3-2, part 3
    // Compute Fresnel term for reflection on dielectric-conductor interface.
    // You will need both eta and etaK, both of which are Vector3D.

    double cosTheta = cos_theta(wi);

    return Vector3D();
  }

  Vector3D MicrofacetBSDF::f(const Vector3D wo, const Vector3D wi)
  {
    // TODO: proj3-2, part 3
    // Implement microfacet model here.

    return Vector3D();
  }

  Vector3D MicrofacetBSDF::sample_f(const Vector3D wo, Vector3D *wi, double *pdf)
  {
    // TODO: proj3-2, part 3
    // *Importance* sample Beckmann normal distribution function (NDF) here.
    // Note: You should fill in the sampled direction *wi and the corresponding *pdf,
    //       and return the sampled BRDF value.

    *wi = cosineHemisphereSampler.get_sample(pdf);

    return MicrofacetBSDF::f(wo, *wi);
  }

  void MicrofacetBSDF::render_debugger_node()
  {
    if (ImGui::TreeNode(this, "Micofacet BSDF"))
    {
      DragDouble3("eta", &eta[0], 0.005);
      DragDouble3("K", &k[0], 0.005);
      DragDouble("alpha", &alpha, 0.005);
      ImGui::TreePop();
    }
  }

  // Refraction BSDF //

  Vector3D RefractionBSDF::f(const Vector3D wo, const Vector3D wi)
  {
    return Vector3D();
  }

  Vector3D RefractionBSDF::sample_f(const Vector3D wo, Vector3D *wi, double *pdf)
  {

    // TODO:
    // Implement RefractionBSDF

    return Vector3D();
  }

  void RefractionBSDF::render_debugger_node()
  {
    if (ImGui::TreeNode(this, "Refraction BSDF"))
    {
      DragDouble3("Transmittance", &transmittance[0], 0.005);
      DragDouble("ior", &ior, 0.005);
      ImGui::TreePop();
    }
  }

  // Glass BSDF //

  Vector3D GlassBSDF::f(const Vector3D wo, const Vector3D wi)
  {

    return Vector3D();
  }

  Vector3D GlassBSDF::sample_f(const Vector3D wo, Vector3D *wi, double *pdf)
  {

    // TODO:
    // Compute Fresnel coefficient and either reflect or refract based on it.

    // compute Fresnel coefficient and use it as the probability of reflection
    // - Fundamentals of Computer Graphics page 305
    if (!refract(wo, wi, ior))
    {
      reflect(wo, wi);
      *pdf = 1.0;
      return reflectance / abs_cos_theta(*wi);
    }

    double cos_theta_i = abs_cos_theta(wo);
    double R = fresnel(wo, ior);

    if (rand() / (double)RAND_MAX < R)
    {
      reflect(wo, wi);
      *pdf = R;
      return R * reflectance / abs_cos_theta(*wi);
    }
    else
    {
      refract(wo, wi, ior);
      *pdf = 1.0 - R;

      double eta = cos_theta_i > 0 ? 1.0 / ior : ior;
      // return (1.0 - R) * transmittance  / abs_cos_theta(*wi);
      return (1.0 - R) * transmittance * eta * eta / abs_cos_theta(*wi);
    }
  }

  void GlassBSDF::render_debugger_node()
  {
    if (ImGui::TreeNode(this, "Refraction BSDF"))
    {
      DragDouble3("Reflectance", &reflectance[0], 0.005);
      DragDouble3("Transmittance", &transmittance[0], 0.005);
      DragDouble("ior", &ior, 0.005);
      ImGui::TreePop();
    }
  }

  void BSDF::reflect(const Vector3D wo, Vector3D *wi)
  {

    // TODO:
    // Implement reflection of wo about normal (0,0,1) and store result in wi.

    wi->x = -wo.x;
    wi->y = -wo.y;
    wi->z = wo.z;
  }

  bool BSDF::refract(const Vector3D wo, Vector3D *wi, double ior)
  {

    // TODO:
    // Use Snell's Law to refract wo surface and store result ray in wi.
    // Return false if refraction does not occur due to total internal reflection
    // and true otherwise. When dot(wo,n) is positive, then wo corresponds to a
    // ray entering the surface through vacuum.

    double cos_theta_i = cos_theta(wo);
    double entering = cos_theta_i > 0;

    double eta = entering ? 1.0 / ior : ior;

    double sin_theta_i2 = 1 - cos_theta_i * cos_theta_i;
    double sin_theta_r2 = eta * eta * sin_theta_i2;

    if (sin_theta_r2 >= 1)
    {
      return false; // total internal reflection
    }

    double cos_theta_r = sqrt(1 - sin_theta_r2);

    if (entering)
    {
      cos_theta_r = -cos_theta_r;
    }

    *wi = Vector3D(-eta * wo.x, -eta * wo.y, cos_theta_r);
    return true;
  }

} // namespace CGL

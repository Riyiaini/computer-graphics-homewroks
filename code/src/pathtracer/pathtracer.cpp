#include "pathtracer.h"

#include "scene/light.h"
#include "scene/sphere.h"
#include "scene/triangle.h"

using namespace CGL::SceneObjects;

namespace CGL
{

  PathTracer::PathTracer()
  {
    gridSampler = new UniformGridSampler2D();
    hemisphereSampler = new UniformHemisphereSampler3D();

    tm_gamma = 2.2f;
    tm_level = 1.0f;
    tm_key = 0.18;
    tm_wht = 5.0f;
  }

  PathTracer::~PathTracer()
  {
    delete gridSampler;
    delete hemisphereSampler;
  }

  void PathTracer::set_frame_size(size_t width, size_t height)
  {
    sampleBuffer.resize(width, height);
    sampleCountBuffer.resize(width * height);
  }

  void PathTracer::clear()
  {
    bvh = NULL;
    scene = NULL;
    camera = NULL;
    sampleBuffer.clear();
    sampleCountBuffer.clear();
    sampleBuffer.resize(0, 0);
    sampleCountBuffer.resize(0, 0);
  }

  void PathTracer::write_to_framebuffer(ImageBuffer &framebuffer, size_t x0,
                                        size_t y0, size_t x1, size_t y1)
  {
    sampleBuffer.toColor(framebuffer, x0, y0, x1, y1);
  }

  Vector3D PathTracer::estimate_direct_lighting_hemisphere(const Ray &r,
                                                           const Intersection &isect)
  {
    Matrix3x3 o2w;
    make_coord_space(o2w, isect.n);
    Matrix3x3 w2o = o2w.T();

    const Vector3D hit_p = r.o + r.d * isect.t;
    const Vector3D w_out = w2o * (-r.d);
    Vector3D L_out;

    int num_samples = scene->lights.size() * ns_area_light;

    BSDF *bsdf = isect.bsdf;

    int valid_hits = 0;

    for (int i = 0; i < num_samples; i++)
    {
      double pdf;
      Vector3D wi;
      Vector3D f = bsdf->sample_f(w_out, &wi, &pdf);

      if (pdf < 1e-8)
      {
        continue;
      }

      Vector3D wi_world = o2w * wi;

      Ray new_ray(hit_p + EPS_F * wi_world, wi_world);
      new_ray.min_t = EPS_F;
      new_ray.max_t = std::numeric_limits<double>::infinity();

      Intersection new_isect;

      if (bvh->intersect(new_ray, &new_isect))
      {

        Vector3D L_i = new_isect.bsdf->get_emission();

        if (L_i.norm() > 1e-8)
        {
          double cos_theta = abs_cos_theta(wi);
          L_out += L_i * f * cos_theta / pdf;
          valid_hits++;
        }
      }
    }

    if (valid_hits > 0)
    {
      return L_out / num_samples;
    }
    return Vector3D(0.0);
  }

  Vector3D PathTracer::estimate_direct_lighting_importance(const Ray &r,
                                                           const Intersection &isect)
  {
    Matrix3x3 o2w;
    make_coord_space(o2w, isect.n);
    Matrix3x3 w2o = o2w.T();

    const Vector3D hit_p = r.o + r.d * isect.t;
    const Vector3D w_out = w2o * (-r.d);
    Vector3D L_out;

    auto lights = scene->lights;
    BSDF *bsdf = isect.bsdf;

    for (auto light : lights)
    {

      int samples_per_light = light->is_delta_light() ? 1 : ns_area_light;
      int weight = ns_area_light / samples_per_light;

      for (int i = 0; i < samples_per_light; ++i)
      {
        Vector3D wi_world;
        double dist_to_light;
        double pdf;

        Vector3D radiance = light->sample_L(hit_p, &wi_world, &dist_to_light, &pdf);

        if (pdf < 1e-8)
          continue;

        Vector3D wi_local = w2o * wi_world;

        Vector3D f = bsdf->f(w_out, wi_local);
        if (f.norm() < 1e-8)
          continue;

        Ray shadow_ray(hit_p + EPS_F * wi_world, wi_world);
        shadow_ray.min_t = EPS_F;
        shadow_ray.max_t = dist_to_light - EPS_F; // stop before reaching the light source

        Intersection shadow_isect;
        if (!bvh->intersect(shadow_ray, &shadow_isect))
        {
          double cos_theta = abs_cos_theta(wi_local);
          L_out += f * radiance * cos_theta / pdf * weight;
        }
      }
    }

    int total_samples = lights.size() * ns_area_light;

    return total_samples > 0 ? L_out / total_samples : Vector3D(0.0);
  }

  Vector3D PathTracer::zero_bounce_radiance(const Ray &r,
                                            const Intersection &isect)
  {
    // TODO: Part 3, Task 2
    // Returns the light that results from no bounces of light

    return isect.bsdf->get_emission();
  }

  Vector3D PathTracer::one_bounce_radiance(const Ray &r,
                                           const Intersection &isect)
  {
    // TODO: Part 3, Task 3
    // Returns either the direct illumination by hemisphere or importance sampling
    // depending on `direct_hemisphere_sample`

    // std::cout << direct_hemisphere_sample << std::endl;

    if (direct_hemisphere_sample)
    {
      return estimate_direct_lighting_hemisphere(r, isect);
    }
    else
    {
      return estimate_direct_lighting_importance(r, isect);
    }
  }

  Vector3D PathTracer::at_least_one_bounce_radiance(const Ray &r,
                                                    const Intersection &isect)
  {
    Vector3D L_out = zero_bounce_radiance(r, isect);
    // Vector3D L_out = Vector3D();

    if (r.depth == 0 || (r.is_reflect && L_out.norm2() > EPS_D && r.depth == max_ray_depth - 1)) {
      return L_out;
    }

    Vector3D L_dir(0, 0, 0);
    if (isAccumBounces || r.depth == 1) {
      L_dir = one_bounce_radiance(r, isect);
    }

    if (r.depth == max_ray_depth && isAccumBounces ) {
      L_dir += L_out;
    }

    if (r.depth == 1) {
      return L_dir;
    }

    Matrix3x3 o2w;
    make_coord_space(o2w, isect.n);
    Matrix3x3 w2o = o2w.T();

    Vector3D hit_p = r.o + r.d * isect.t;
    Vector3D w_out = w2o * (-r.d);

    Vector3D L_indir(0, 0, 0);

    // TODO: Part 4, Task 2
    // Returns the one bounce radiance + radiance from extra bounces at this point.
    // Should be called recursively to simulate extra bounces.

    int num_samples = scene->lights.size() * ns_area_light;

    BSDF *bsdf = isect.bsdf;

    double pdf;
    Vector3D wi;
    Vector3D f = bsdf->sample_f(w_out, &wi, &pdf);

    if (pdf < 1e-8)
    {
      return L_dir;
    }

    Vector3D wi_world = o2w * wi;

    Ray new_ray(hit_p + EPS_F * wi_world, wi_world, r.depth - 1, bsdf->is_delta());
    new_ray.min_t = EPS_F;
    new_ray.max_t = std::numeric_limits<double>::infinity();

    Intersection new_isect;

    double cpdf = 0.7;
    if (bvh->intersect(new_ray, &new_isect) && coin_flip(cpdf))
    {
      Vector3D L_ret = at_least_one_bounce_radiance(new_ray, new_isect);
      double cos_theta = abs_cos_theta(wi);
      L_indir = f * L_ret * cos_theta / (pdf * cpdf);
    }
    return L_dir + L_indir;
  }

  Vector3D PathTracer::est_radiance_global_illumination(const Ray &r)
  {
    Intersection isect;
    Vector3D L_out;

    // You will extend this in assignment 3-2.
    // If no intersection occurs, we simply return black.
    // This changes if you implement hemispherical lighting for extra credit.

    // The following line of code returns a debug color depending
    // on whether ray intersection with triangles or spheres has
    // been implemented.
    //
    // REMOVE THIS LINE when you are ready to begin Part 3.

    if (!bvh->intersect(r, &isect))
    {
      return envLight ? envLight->sample_dir(r) : L_out;
    }

    if (use_normal_shading) {
      return (isect.t == INF_D) ? debug_shading(r.d) : normal_shading(isect.n);
    }

    // TODO (Part 3): Return the direct illumination.

    // TODO (Part 4): Accumulate the "direct" and "indirect"
    // parts of global illumination into L_out rather than just direct
    return at_least_one_bounce_radiance(r, isect);
  }

  void PathTracer::raytrace_pixel(size_t x, size_t y)
  {
    // TODO (Part 1.2):
    // Make a loop that generates num_samples camera rays and traces them
    // through the scene. Return the average Vector3D.
    // You should call est_radiance_global_illumination in this function.

    // TODO (Part 5):
    // Modify your implementation to include adaptive sampling.
    // Use the command line parameters "samplesPerBatch" and "maxTolerance"
    int num_samples = ns_aa;          // total samples to evaluate
    Vector2D origin = Vector2D(x, y); // bottom left corner of the pixel

    Vector3D total_radiance(0, 0, 0);

    for (int i = 0; i < num_samples; ++i)
    {
      Vector2D sample_point = gridSampler->get_sample();
      double n_x = (sample_point.x + x) / sampleBuffer.w;
      double n_y = (sample_point.y + y) / sampleBuffer.h;
      Ray ray = camera->generate_ray(n_x, n_y);
      ray.depth = max_ray_depth;
      Vector3D global_illumination = est_radiance_global_illumination(ray);

      total_radiance += global_illumination;
    }

    Vector3D average_radiance = total_radiance / num_samples;

    sampleBuffer.update_pixel(average_radiance, x, y);

    sampleCountBuffer[x + y * sampleBuffer.w] = num_samples;
  }

  void PathTracer::autofocus(Vector2D loc)
  {
    Ray r = camera->generate_ray(loc.x / sampleBuffer.w, loc.y / sampleBuffer.h);
    Intersection isect;

    bvh->intersect(r, &isect);

    camera->focalDistance = isect.t;
  }

} // namespace CGL

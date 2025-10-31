#include "bvh.h"

#include "CGL/CGL.h"
#include "triangle.h"

#include <iostream>
#include <stack>

using namespace std;

namespace CGL {
namespace SceneObjects {

BVHAccel::BVHAccel(const std::vector<Primitive *> &_primitives,
                   size_t max_leaf_size, bool use_bvh) {

  primitives = std::vector<Primitive *>(_primitives);
  if (use_bvh) {
    root = construct_bvh(primitives.begin(), primitives.end(), max_leaf_size);
  }
  else {
    BBox bbox;
    for (auto p = primitives.begin(); p != primitives.end(); p++) {
        bbox.expand((*p)->get_bbox());
    }

    root = new BVHNode(bbox);
    root->start = primitives.begin();
    root->end = primitives.end();
  }
}

BVHAccel::~BVHAccel() {
  if (root)
    delete root;
  primitives.clear();
}

BBox BVHAccel::get_bbox() const { return root->bb; }

void BVHAccel::draw(BVHNode *node, const Color &c, float alpha) const {
  if (node->isLeaf()) {
    for (auto p = node->start; p != node->end; p++) {
      (*p)->draw(c, alpha);
    }
  } else {
    draw(node->l, c, alpha);
    draw(node->r, c, alpha);
  }
}

void BVHAccel::drawOutline(BVHNode *node, const Color &c, float alpha) const {
  if (node->isLeaf()) {
    for (auto p = node->start; p != node->end; p++) {
      (*p)->drawOutline(c, alpha);
    }
  } else {
    drawOutline(node->l, c, alpha);
    drawOutline(node->r, c, alpha);
  }
}

BVHNode *BVHAccel::construct_bvh(std::vector<Primitive *>::iterator start,
                                      std::vector<Primitive *>::iterator end,
                                      size_t max_leaf_size) {
    
    BBox bbox;
    for (auto p = start; p != end; p++) {
        bbox.expand((*p)->get_bbox());
    }

    BVHNode *node = new BVHNode(bbox);
    node->start = start;
    node->end = end;

    size_t num_primitives = end - start;
    if (num_primitives <= max_leaf_size) { 
        return node;
    }

    const int NUM_BUCKETS = 12;
    int best_axis = -1;
    int best_bucket = -1;
    double best_cost = std::numeric_limits<double>::infinity();

    for (int axis = 0; axis < 3; axis++) {
        struct Bucket {
            BBox bbox;
            int count = 0;
        };
        Bucket buckets[NUM_BUCKETS];

        double min_val = bbox.min[axis];
        double max_val = bbox.max[axis];
        double scale = NUM_BUCKETS / (max_val - min_val);

        for (auto p = start; p != end; p++) {
            double centroid = (*p)->get_centroid()[axis];
            int bucket_idx = std::min(NUM_BUCKETS - 1, 
                                     (int)((centroid - min_val) * scale));
            buckets[bucket_idx].bbox.expand((*p)->get_bbox());
            buckets[bucket_idx].count++;
        }

        int search_start = 0;
        int search_end = NUM_BUCKETS - 1;

        if (num_primitives > 1000) {
          // skip low quality tries
          search_start = NUM_BUCKETS / 4;
          search_end = NUM_BUCKETS * 3 / 4;
        }
        for (int i = search_start; i < search_end; i++) {
            BBox left_bbox, right_bbox;
            int left_count = 0, right_count = 0;

            for (int j = 0; j <= i; j++) {
                left_bbox.expand(buckets[j].bbox);
                left_count += buckets[j].count;
            }
            for (int j = i + 1; j < NUM_BUCKETS; j++) {
                right_bbox.expand(buckets[j].bbox);
                right_count += buckets[j].count;
            }

            double left_area = left_bbox.surface_area();
            double right_area = right_bbox.surface_area();
            double total_area = bbox.surface_area();
            
            double cost = 0.125 + (left_area * left_count + right_area * right_count) / total_area;
            
            if (cost < best_cost) {
                best_cost = cost;
                best_axis = axis;
                best_bucket = i;
            }
        }
    }

    if (best_axis != -1) {
        double min_val = bbox.min[best_axis];
        double max_val = bbox.max[best_axis];
        double split_pos = min_val + (best_bucket + 1) * (max_val - min_val) / NUM_BUCKETS;

        auto split_iter = std::partition(start, end, [best_axis, split_pos](Primitive* p) {
            return p->get_centroid()[best_axis] < split_pos;
        });

        if (split_iter != start && split_iter != end) {
            node->l = construct_bvh(start, split_iter, max_leaf_size);
            node->r = construct_bvh(split_iter, end, max_leaf_size);
            return node;
        }
    }

    // use mid-point split
    Vector3D diag = bbox.max - bbox.min;
    int axis = (diag.x > diag.y && diag.x > diag.z) ? 0 : 
              (diag.y > diag.z) ? 1 : 2;
    
    auto mid = midsplit(start, end, axis);

    node->l = construct_bvh(start, mid, max_leaf_size);
    node->r = construct_bvh(mid, end, max_leaf_size);
    
    return node;
}



std::vector<Primitive*>::iterator BVHAccel::midsplit(std::vector<Primitive*>::iterator &start,
                                           std::vector<Primitive*>::iterator &end, 
                                           int axis) {

  size_t total = std::distance(start, end);
    if (total <= 1) return end;
    
    auto mid_iter = start + total / 2;
    std::nth_element(start, mid_iter, end,
        [axis](Primitive* a, Primitive* b) {
            return a->get_centroid()[axis] < b->get_centroid()[axis];
        });
    
    return mid_iter;
}

bool BVHAccel::has_intersection(const Ray &ray, BVHNode *node) const {
  // TODO (Part 2.3):
  // Fill in the intersect function.
  // Take note that this function has a short-circuit that the
  // Intersection version cannot, since it returns as soon as it finds
  // a hit, it doesn't actually have to find the closest hit.

  BBox bbox = node->bb;

  if (bbox.intersect(ray, ray.min_t, ray.max_t)) {
    if (node->isLeaf()) {
      for (auto it = node->start; it != node->end; ++it) {
        if ((*it)->has_intersection(ray)) {
          return true;
        }
      }
      return false;
    }
    double min_t = ray.min_t, max_t = ray.max_t;
    if (has_intersection(ray, node->l)) {
      return true;
    }
    ray.min_t = min_t;
    ray.max_t = max_t;
    return has_intersection(ray, node->r);
  }

  return false;
}

bool BVHAccel::intersect(const Ray &ray, Intersection *i, BVHNode *node) const {
  // TODO (Part 2.3):
  // Fill in the intersect function.

  BBox bbox = node->bb;

  double min_t = ray.min_t, max_t = ray.max_t;

  if (bbox.intersect(ray, min_t, max_t)) {
    if (node->isLeaf()) {
      bool hit = false;
      for (auto it = node->start; it != node->end; ++it) {
        if ((*it)->intersect(ray, i)) {
          hit = true;
        }
      }
      return hit;
    }
    bool left_hit = intersect(ray, i, node->l);
    bool right_hit = intersect(ray, i, node->r);

    return left_hit || right_hit;
  }

  return false;

}


} // namespace SceneObjects
} // namespace CGL

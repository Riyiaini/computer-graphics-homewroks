#include "student_code.h"
#include "mutablePriorityQueue.h"
#include "timer.h"

using namespace std;

namespace CGL
{

  /**
   * Evaluates one step of the de Casteljau's algorithm using the given points and
   * the scalar parameter t (class member).
   *
   * @param points A vector of points in 2D
   * @return A vector containing intermediate points or the final interpolated vector
   */

  std::vector<Vector2D> BezierCurve::evaluateStep(std::vector<Vector2D> const &points)
  { 

    /* MyTimer<std::chrono::nanoseconds> timer;
    timer.start_average(); */

    // TODO Part 1.
    const size_t n = points.size();
    if (n < 2) return{};

    std::vector<Vector2D> vec;
    vec.reserve(n - 1);

    const double one_minus_t = 1.0 - t;
    auto ptr = points.data();

    for (int i = 0; i < n - 1; i++) {
      vec.emplace_back(t * ptr[i] + one_minus_t * ptr[i+1]);
    }

    /* timer.print_duration(); */

    return vec;
  }

  /**
   * Evaluates one step of the de Casteljau's algorithm using the given points and
   * the scalar parameter t (function parameter).
   *
   * @param points    A vector of points in 3D
   * @param t         Scalar interpolation parameter
   * @return A vector containing intermediate points or the final interpolated vector
   */
  std::vector<Vector3D> BezierPatch::evaluateStep(std::vector<Vector3D> const &points, double t) const
  {
    // TODO Part 2.
    const size_t n = points.size();

    std::vector<Vector3D> vec;
    vec.reserve(n - 1);

    const double one_minus_t = 1.0 - t;
    auto ptr = points.data();

    for (int i = 0; i < n - 1; i++) {
      vec.emplace_back(t * ptr[i] + one_minus_t * ptr[i + 1]);
    }

    return vec;
  }

  /**
   * Fully evaluates de Casteljau's algorithm for a vector of points at scalar parameter t
   *
   * @param points    A vector of points in 3D
   * @param t         Scalar interpolation parameter
   * @return Final interpolated vector
   */
  Vector3D BezierPatch::evaluate1D(std::vector<Vector3D> const &points, double t) const
  {
    // TODO Part 2.

    if (points.size() == 1) {
      return points[0];
    }

    return evaluate1D(evaluateStep(points, t), t);
  }

  /**
   * Evaluates the Bezier patch at parameter (u, v)
   *
   * @param u         Scalar interpolation parameter
   * 
   * @param v         Scalar interpolation parameter (along the other axis)
   * @return Final interpolated vector
   */
  Vector3D BezierPatch::evaluate(double u, double v) const 
  {  
    // TODO Part 2.

    /* MyTimer<std::chrono::nanoseconds> timer;
    timer.start(); */

    size_t n = controlPoints.size();
    if (n < 2) return{};

    std::vector<Vector3D> vec;
    vec.reserve(n);

    auto point2d = controlPoints.data();
    size_t m = point2d->size();
      if (m < 2) return{};

    for (int i = 0; i < n; i++) {
      vec.emplace_back(evaluate1D(*point2d, u));
      point2d++;
    }

    /* timer.print_duration(); */

    return evaluate1D(vec, v);
  }

  Vector3D Vertex::normal( void ) const
  {
    // TODO Part 3.
    // Returns an approximate unit normal at this vertex, computed by
    // taking the area-weighted average of the normals of neighboring
    // triangles, then normalizing.

    /* MyTimer<std::chrono::nanoseconds> timer;
    timer.start_average(); */

    auto start = this->halfedge();
    auto iter = start;

    Vector3D N;
    
    do {      
      auto p1 = iter->vertex()->position;
      auto p2 = iter->next()->vertex()->position;
      auto p3 = iter->next()->next()->vertex()->position;

      N += cross(p2 - p1, p3 - p2);

      iter = iter->twin()->next();

    } while (iter != start);

    /* timer.print_duration(); */

    return N.unit();
  }

  EdgeIter HalfedgeMesh::flipEdge(EdgeIter e0)
  {
    /* MyTimer<std::chrono::nanoseconds> timer;
    timer.start(); */

    // boundary check
    if (e0->isBoundary()) return e0;
    
    auto h0 = e0->halfedge();
    auto h1 = h0->twin();
    
    // get all halfegdes
    auto h0_next = h0->next();
    auto h0_prev = h0_next->next();
    auto h1_next = h1->next();
    auto h1_prev = h1_next->next();
    
    // get all faces and vertexs
    auto f0 = h0->face();
    auto f1 = h1->face();
    auto v0 = h0->vertex();
    auto v1 = h1->vertex();
    auto v2 = h0_prev->vertex();
    auto v3 = h1_prev->vertex();
    
    // update vertexs
    h0->vertex() = v2;
    h1->vertex() = v3;

    // update faces
    h0_prev->face() = f1;
    h1_prev->face() = f0;
    
    // update connection
    h0->next() = h1_prev;
    h1_prev->next() = h0_next;
    h0_next->next() = h0;
    
    h1->next() = h0_prev;
    h0_prev->next() = h1_next;
    h1_next->next() = h1;
    
    // update faces' halfedge
    f0->halfedge() = h0;
    f1->halfedge() = h1;
    
    // update vertexs' halfedge
    v0->halfedge() = h1_next;
    v1->halfedge() = h0_next;
    v2->halfedge() = h0;
    v3->halfedge() = h1;

    /* timer.print_duration("duration"); */

    return e0;
  }

  VertexIter HalfedgeMesh::splitEdge( EdgeIter e0 )
  {
    // TODO Part 5.
    // This method should split the given edge and return an iterator to the newly inserted vertex.
    // The halfedge of this vertex should point along the edge that was split, rather than the new edges.
    /* MyTimer<std::chrono::nanoseconds> timer;
    timer.start(); */

    if (e0->isBoundary()) {
      return e0->halfedge()->vertex();
    }
    
    // get all halfegdes
    auto h0 = e0->halfedge();
    auto h1 = h0->twin();
    auto h0_next = h0->next();
    auto h0_prev = h0_next->next();
    auto h1_next = h1->next();
    auto h1_prev = h1_next->next();

    // get all faces and vertexs
    auto f0 = h0->face();
    auto f1 = h1->face();
    auto v0 = h0->vertex();
    auto v1 = h1->vertex();
    auto v2 = h0_prev->vertex();
    auto v3 = h1_prev->vertex();

    /* timer.print_duration("Get"); */


    // get new vertex
    auto v4 = newVertex();
    v4->position = 0.5 * v0->position + 0.5 * v1->position;
    v4->isNew = true;
    // get new halfedges
    auto h00 = newHalfedge(), h01 = newHalfedge(), h02 = newHalfedge(),
         h10 = newHalfedge(), h11 = newHalfedge(), h12 = newHalfedge();
    // get new faces
    auto f2 = newFace(), f3 = newFace();
    // get new edges
    EdgeIter e1 = newEdge(), e2 = newEdge(), e3 = newEdge();

    /* timer.print_duration("New"); */

    // update edge;
    h1->edge()  = e1;
    h00->edge() = e1;
    h10->edge() = e0;
    h01->edge() = e2;
    h11->edge() = e3;
    h02->edge() = e2;
    h12->edge() = e3;

    // update vertex;
    h0->vertex()  = v4;
    h1->vertex()  = v4;
    h00->vertex() = v0;
    h10->vertex() = v1;
    h01->vertex() = v2;
    h11->vertex() = v3;
    h02->vertex() = v4;
    h12->vertex() = v4;

    // update connections
    h00->next()     = h02;      
    h10->next()     = h12;      
    h01->next()     = h0;       
    h11->next()     = h1;       
    h02->next()     = h0_prev;  
    h12->next()     = h1_prev;  
    h0_prev->next() = h00;
    h0_next->next() = h01;
    h1_prev->next() = h10;
    h1_next->next() = h11;

    // update twins
    h0->twin()  = h10;
    h1->twin()  = h00;
    h00->twin() = h1;
    h10->twin() = h0;
    h01->twin() = h02;
    h11->twin() = h12;
    h02->twin() = h01;
    h12->twin() = h11;
    
    // update faces
    h01->face()     = f0;
    h11->face()     = f1;
    h00->face()     = f2;
    h02->face()     = f2;
    h0_prev->face() = f2;
    h10->face()     = f3;
    h12->face()     = f3;
    h1_prev->face() = f3;

    // update faces' halfedge
    f0->halfedge() = h0;
    f1->halfedge() = h1;
    f2->halfedge() = h02;
    f3->halfedge() = h12;

    // upfate vertexs' halfedge
    v0->halfedge() = h1_next;
    v1->halfedge() = h0_next;
    v4->halfedge() = h0;

    // update edges' halfedge
    e0->halfedge() = h0;
    e1->halfedge() = h1;
    e2->halfedge() = h01; 
    e3->halfedge() = h11;

    // timer.print_duration();
    
    return v4;
  }

  VertexIter HalfedgeMesh::splitEdge( EdgeIter e0, vector<EdgeIter>& need_flipped_edges )
  {
    // TODO Part 5.
    // This method should split the given edge and return an iterator to the newly inserted vertex.
    // The halfedge of this vertex should point along the edge that was split, rather than the new edges.

    if (e0->isBoundary()) {
      return VertexIter();
    }
    
    // get all halfegdes
    auto h0 = e0->halfedge();
    auto h1 = h0->twin();
    auto h0_next = h0->next();
    auto h0_prev = h0_next->next();
    auto h1_next = h1->next();
    auto h1_prev = h1_next->next();

    // get all faces and vertexs
    auto f0 = h0->face();
    auto f1 = h1->face();
    auto v0 = h0->vertex();
    auto v1 = h1->vertex();
    auto v2 = h0_prev->vertex();
    auto v3 = h1_prev->vertex();

    // get new vertex
    auto v4 = newVertex();
    // v4->position = (3.0f / 8.0f) * (v0->position + v1->position) + (1.0f / 8.0f) * (v2->position + v3->position);
    v4->position = e0->newPosition;
    v4->isNew = true;

    // get new halfedges
    auto h00 = newHalfedge(), h01 = newHalfedge(), h02 = newHalfedge(),
         h10 = newHalfedge(), h11 = newHalfedge(), h12 = newHalfedge();
    // get new faces
    auto f2 = newFace(), f3 = newFace();
    // get new edges
    EdgeIter e1 = newEdge(), e2 = newEdge(), e3 = newEdge();

    // update edge;
    h1->edge()  = e1;
    h00->edge() = e1;
    h10->edge() = e0;
    h01->edge() = e2;
    h11->edge() = e3;
    h02->edge() = e2;
    h12->edge() = e3;

    // update vertex;
    h0->vertex()  = v4;
    h1->vertex()  = v4;
    h00->vertex() = v0;
    h10->vertex() = v1;
    h01->vertex() = v2;
    h11->vertex() = v3;
    h02->vertex() = v4;
    h12->vertex() = v4;

    // update connections
    h00->next()     = h02;      
    h10->next()     = h12;      
    h01->next()     = h0;       
    h11->next()     = h1;       
    h02->next()     = h0_prev;  
    h12->next()     = h1_prev;  
    h0_prev->next() = h00;
    h0_next->next() = h01;
    h1_prev->next() = h10;
    h1_next->next() = h11;

    // update twins
    h0->twin()  = h10;
    h1->twin()  = h00;
    h00->twin() = h1;
    h10->twin() = h0;
    h01->twin() = h02;
    h11->twin() = h12;
    h02->twin() = h01;
    h12->twin() = h11;
    
    // update faces
    h01->face()     = f0;
    h11->face()     = f1;
    h00->face()     = f2;
    h02->face()     = f2;
    h0_prev->face() = f2;
    h10->face()     = f3;
    h12->face()     = f3;
    h1_prev->face() = f3;

    // update faces' halfedge
    f0->halfedge() = h0;
    f1->halfedge() = h1;
    f2->halfedge() = h02;
    f3->halfedge() = h12;

    // upfate vertexs' halfedge
    v0->halfedge() = h1_next;
    v1->halfedge() = h0_next;
    v4->halfedge() = h0;

    // update edges' halfedge
    e0->halfedge() = h0;
    e1->halfedge() = h1;
    e2->halfedge() = h01; 
    e3->halfedge() = h11;
    
    if (!v2->isNew) {
      need_flipped_edges.emplace_back(e2);
    } 
    if (!v3->isNew) {
      need_flipped_edges.emplace_back(e3);
    }
    return v4;
  }


  void MeshResampler::upsample( HalfedgeMesh& mesh )
  {
    // TODO Part 6.
    // This routine should increase the number of triangles in the mesh using Loop subdivision.
    // One possible solution is to break up the method as listed below.

    // 1. Compute new positions for all the vertices in the input mesh, using the Loop subdivision rule,
    // and store them in Vertex::newPosition. At this point, we also want to mark each vertex as being
    // a vertex of the original mesh.
    
    // 2. Compute the updated vertex positions associated with edges, and store it in Edge::newPosition.
    
    // 3. Split every edge in the mesh, in any order. For future reference, we're also going to store some
    // information about which subdivide edges come from splitting an edge in the original mesh, and which edges
    // are new, by setting the flat Edge::isNew. Note that in this loop, we only want to iterate over edges of
    // the original mesh---otherwise, we'll end up splitting edges that we just split (and the loop will never end!)
    
    // 4. Flip any new edge that connects an old and new vertex.

    // 5. Copy the new vertex positions into final Vertex::position.

    /* MyTimer<std::chrono::microseconds> timer;
    timer.start(); */

    auto vBegin = mesh.verticesBegin(), vEnd = mesh.verticesEnd();

    for (auto v = vBegin; v != vEnd; v++) {
      int degree = 0;
      auto hIter = v->halfedge();
      Vector3D original_neighbor_position_sum;
      
      do {
        hIter = hIter->twin();
        original_neighbor_position_sum += hIter->vertex()->position;
        hIter = hIter->next();
        degree++;
      } while (hIter != v->halfedge());

      if (degree == 3) {
        v->newPosition = ((7.0f / 16.0f) * v->position + (3.0f / 16.0f) * original_neighbor_position_sum);  
      } else {
        v->newPosition = ((5.0f / 8.0f) * v->position + (3.0f / 8.0f / static_cast<float>(degree)) * original_neighbor_position_sum);
      }
      v->isNew = false;
    }

    auto eEnd = mesh.edgesEnd();

    for (auto e = mesh.edgesBegin(); e != eEnd; e++) {
      auto h0 = e->halfedge();
      auto h1 = h0->twin();
      auto p0 = h0->vertex()->position;
      auto p1 = h1->vertex()->position;
      auto p2 = h0->next()->next()->vertex()->position;
      auto p3 = h1->next()->next()->vertex()->position;  

      e->newPosition = (3.0f / 8.0f) * (p0 + p1) + (1.0f / 8.0f) * (p2 + p3);
    }

    vector<EdgeIter> need_flipped_edges;
    auto old_size = mesh.nEdges();
    auto e = mesh.edgesBegin();

    for (size_t i = 0; i < old_size; i++) {
      mesh.splitEdge(e, need_flipped_edges);
      e = std::next(e);
    }

    for (auto e : need_flipped_edges) {
      mesh.flipEdge(e);
    }

    vBegin = mesh.verticesBegin(); vEnd = mesh.verticesEnd(); 
    for (auto v = vBegin; v != vEnd; v++) {
      if (!v->isNew)
        v->position = v->newPosition;
    }

    /* timer.print_duration("Duration"); */

  }
}

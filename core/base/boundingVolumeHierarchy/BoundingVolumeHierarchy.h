/// \ingroup base
/// \class ttk::BoundingVolumeHierarchy
/// \author Rosty Hnatyshyn <rostyslav.hnatyshyn@gmail.com>
/// \date 10.11.2020
///
/// \brief Acceleration structure for native ray tracer.
/// Based on implementation described in Physically Based Rendering:
/// From Theory to Implementation by Matt Pharr, Wenzel Jakob and
/// Greg Humphreys.
///
/// The hierarchy also supports closest point queries, for arbitrary simplices
/// (see getClosestCell()).

#pragma once

#include "Ray.h"
#include <Geometry.h>

#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <stack>
#include <utility>
#include <vector>

namespace ttk {
  template <typename IT>
  class BoundingVolumeHierarchy {
  protected:
    struct Node {
      Node() = default;
      // leaf constructor
      Node(const std::vector<int> &triangleIndices,
           const size_t nTriangles,
           const float *pMin,
           const float *pMax) {
        m_minX = pMin[0];
        m_minY = pMin[1];
        m_minZ = pMin[2];
        m_maxX = pMax[0];
        m_maxY = pMax[1];
        m_maxZ = pMax[2];
        indices = triangleIndices;
        numTriangles = nTriangles;
      }
      // interior constructor
      Node(const int axis,
           const std::shared_ptr<Node> &left,
           const std::shared_ptr<Node> &right) {
        numTriangles = 0;
        m_left = left;
        m_right = right;
        m_splitAxis = axis;
        m_minX = std::min(left->m_minX, right->m_minX);
        m_minY = std::min(left->m_minY, right->m_minY);
        m_minZ = std::min(left->m_minZ, right->m_minZ);
        m_maxX = std::max(left->m_maxX, right->m_maxX);
        m_maxY = std::max(left->m_maxY, right->m_maxY);
        m_maxZ = std::max(left->m_maxZ, right->m_maxZ);
      }

      ~Node() = default;

      std::vector<int> indices;
      int numTriangles;
      float m_minX, m_minY, m_minZ;
      float m_maxX, m_maxY, m_maxZ;
      std::shared_ptr<Node> m_left;
      std::shared_ptr<Node> m_right;
      int m_splitAxis;
    };

    struct Triangle {
      int m_index;
      float m_centroid_x, m_centroid_y, m_centroid_z;
      float m_minX, m_minY, m_minZ;
      float m_maxX, m_maxY, m_maxZ;
      Triangle() = default;

      void init(const int &index,
                const float &centroid_x,
                const float &centroid_y,
                const float &centroid_z,
                const float *pMin,
                const float *pMax) {
        m_index = index;
        m_centroid_x = centroid_x;
        m_centroid_y = centroid_y;
        m_centroid_z = centroid_z;
        m_minX = pMin[0];
        m_minY = pMin[1];
        m_minZ = pMin[2];

        m_maxX = pMax[0];
        m_maxY = pMax[1];
        m_maxZ = pMax[2];
      }
    };

  public:
    BoundingVolumeHierarchy(const float *coords,
                            const IT *connectivityList,
                            const size_t &nTriangles) {
      std::vector<Triangle> triangles;
      buildTriangleList(triangles, coords, connectivityList, nTriangles);

      this->nodes = buildTree(triangles, 0, nTriangles);
    }

    /**
     * @brief Build the hierarchy for a list of simplices, possibly of different
     * dimensions (vertices, edges, triangles, tetrahedra).
     *
     * @param[in] coords Vertex coordinates
     * @param[in] connectivityList Vertices of the cells
     * @param[in] offsets Position of the first vertex of each cell in \p
     * connectivityList (size: \p nCells + 1)
     * @param[in] nCells Number of cells (at least 1)
     */
    BoundingVolumeHierarchy(const float *coords,
                            const IT *connectivityList,
                            const IT *offsets,
                            const size_t &nCells) {
      std::vector<Triangle> cells;
      buildTriangleList(cells, coords, connectivityList, nCells, offsets);

      this->nodes = buildTree(cells, 0, nCells);
    }

    ~BoundingVolumeHierarchy() = default;

    std::shared_ptr<Node>
      buildTree(std::vector<Triangle> &triangles, size_t start, size_t end) {

      float minX, minY, minZ;
      float maxX, maxY, maxZ;
      minX = minY = minZ = std::numeric_limits<float>::max();
      maxX = maxY = maxZ = std::numeric_limits<float>::lowest();
      for(size_t i = start; i < end; i++) {
        const Triangle &t = triangles[i];
        minX = std::min(t.m_minX, minX);
        minY = std::min(t.m_minY, minY);
        minZ = std::min(t.m_minZ, minZ);

        maxX = std::max(t.m_maxX, maxX);
        maxY = std::max(t.m_maxY, maxY);
        maxZ = std::max(t.m_maxZ, maxZ);
      }
      const int numberTriangles = end - start;
      if(numberTriangles == 1) {
        const Triangle &t = triangles[start];
        std::vector<int> const indices = {t.m_index};
        float pMin[3] = {t.m_minX, t.m_minY, t.m_minZ};
        float pMax[3] = {t.m_maxX, t.m_maxY, t.m_maxZ};
        return std::make_shared<Node>(indices, 1, pMin, pMax);
      } else {
        // find the bounds of the centroids, figure out what dimension to split
        // on
        float cminX, cminY, cminZ;
        float cmaxX, cmaxY, cmaxZ;
        cminX = cminY = cminZ = std::numeric_limits<float>::max();
        cmaxX = cmaxY = cmaxZ = std::numeric_limits<float>::lowest();
        for(size_t i = start; i < end; i++) {
          const Triangle &t = triangles[i];
          cminX = std::min(t.m_centroid_x, cminX);
          cminY = std::min(t.m_centroid_y, cminY);
          cminZ = std::min(t.m_centroid_z, cminZ);

          cmaxX = std::max(t.m_centroid_x, cmaxX);
          cmaxY = std::max(t.m_centroid_y, cmaxY);
          cmaxZ = std::max(t.m_centroid_z, cmaxZ);
        }
        // figure out the biggest extent, use that dimension
        const float diffX = std::abs(cmaxX - cminX);
        const float diffY = std::abs(cmaxY - cminY);
        const float diffZ = std::abs(cmaxZ - cminZ);
        const float maximumExtent = std::max({diffX, diffY, diffZ});
        int axis;
        float minToCheck, maxToCheck;
        if(maximumExtent == diffX) {
          axis = 0;
          minToCheck = cminX;
          maxToCheck = cmaxX;
        } else if(maximumExtent == diffY) {
          axis = 1;
          minToCheck = cminY;
          maxToCheck = cmaxY;
        } else {
          axis = 2;
          minToCheck = cminZ;
          maxToCheck = cmaxZ;
        }
        size_t const half = (start + end) / 2;
        // partition triangles into two sets and build children
        if(minToCheck == maxToCheck) {

          std::vector<int> triangleIndices;
          for(size_t i = start; i < end; i++) {
            triangleIndices.push_back(triangles[i].m_index);
          }
          float pMin[3] = {minX, minY, minZ};
          float pMax[3] = {maxX, maxY, maxZ};
          return std::make_shared<Node>(
            triangleIndices, triangleIndices.size(), pMin, pMax);
        } else {
          // partition triangles into equally sized subsets
          std::nth_element(&triangles[start], &triangles[half],
                           &triangles[end - 1] + 1,
                           [axis](const Triangle &t1, const Triangle &t2) {
                             switch(axis) {
                               case 0:
                               default:
                                 return t1.m_centroid_x < t2.m_centroid_x;
                                 break;
                               case 1:
                                 return t1.m_centroid_y < t2.m_centroid_y;
                                 break;
                               case 2:
                                 return t1.m_centroid_z < t2.m_centroid_z;
                                 break;
                             }
                           });

          return std::make_shared<Node>(axis, buildTree(triangles, start, half),
                                        buildTree(triangles, half, end));
        }
      }

      return nullptr;
    }
    int buildTriangleList(std::vector<Triangle> &triangles,
                          const float *coords,
                          const IT *connectivityList,
                          const size_t &nTriangles,
                          const IT *offsets = nullptr) {
      triangles.resize(nTriangles);
      for(size_t ti = 0; ti < nTriangles; ti++) {

        const size_t begin = getCellBegin(ti, offsets);
        const size_t end = getCellBegin(ti + 1, offsets);

        float pMin[3], pMax[3], centroid[3];
        for(int j = 0; j < 3; ++j) {
          pMin[j] = pMax[j] = centroid[j]
            = coords[connectivityList[begin] * 3 + j];
          for(size_t i = begin + 1; i < end; ++i) {
            const float x = coords[connectivityList[i] * 3 + j];
            pMin[j] = std::min(pMin[j], x);
            pMax[j] = std::max(pMax[j], x);
            centroid[j] += x;
          }
          centroid[j] /= (end - begin);
        }

        triangles[ti].init(
          ti, centroid[0], centroid[1], centroid[2], pMin, pMax);
      }

      return 1;
    }

    /**
     * @brief Closest cell to a query point (see @ref getClosestCell)
     */
    struct ClosestCell {
      /** Cell identifier (-1 if not found yet) */
      int id{-1};
      /** Closest point on the cell */
      std::array<double, 3> point{};
      /** Squared distance from the query point to the closest point */
      double squaredDistance{std::numeric_limits<double>::max()};
    };

    /**
     * @brief Find the closest cell to a point (exact Euclidean distance)
     *
     * In case of equality, the cell with the lowest identifier is selected.
     *
     * @param[in] p Query point
     * @param[in] coords Vertex coordinates (as given to the constructor)
     * @param[in] connectivityList Cell vertices (as given to the constructor)
     * @param[in] offsets Cell offsets (as given to the constructor, nullptr
     * for triangles)
     * @param[in,out] closest Closest cell. If its identifier is valid in input
     * (typically, the result for a nearby query point), it is used as an
     * initial guess to speed up the search.
     */
    void getClosestCell(const float *p,
                        const float *coords,
                        const IT *connectivityList,
                        const IT *offsets,
                        ClosestCell &closest) const {

      const double query[3] = {p[0], p[1], p[2]};

      const auto processCell = [&](const int cellId) {
        double vertices[4][3];
        const double *verticesPtr[4]
          = {vertices[0], vertices[1], vertices[2], vertices[3]};
        const size_t begin = getCellBegin(cellId, offsets);
        const int vertexNumber = getCellBegin(cellId + 1, offsets) - begin;
        for(int i = 0; i < vertexNumber; ++i) {
          for(int j = 0; j < 3; ++j) {
            vertices[i][j] = coords[connectivityList[begin + i] * 3 + j];
          }
        }
        std::array<double, 3> point{};
        const double dist = ttk::Geometry::projectOnSimplex(
          query, verticesPtr, vertexNumber, point.data());
        if(dist < closest.squaredDistance
           || (dist == closest.squaredDistance && cellId < closest.id)) {
          closest.id = cellId;
          closest.point = point;
          closest.squaredDistance = dist;
        }
      };

      const auto distanceToNode = [&query](const Node *const n) {
        const double dx
          = std::max({n->m_minX - query[0], query[0] - n->m_maxX, 0.0});
        const double dy
          = std::max({n->m_minY - query[1], query[1] - n->m_maxY, 0.0});
        const double dz
          = std::max({n->m_minZ - query[2], query[2] - n->m_maxZ, 0.0});
        return dx * dx + dy * dy + dz * dz;
      };

      closest.squaredDistance = std::numeric_limits<double>::max();
      if(closest.id != -1) {
        processCell(closest.id);
      }

      // the tree is balanced: its depth is at most the number of bits of size_t
      std::array<std::pair<const Node *, double>, 128> stack;
      size_t stackSize = 0;
      stack[stackSize++] = {nodes.get(), distanceToNode(nodes.get())};

      while(stackSize > 0) {
        const auto [node, nodeDistance] = stack[--stackSize];
        if(nodeDistance > closest.squaredDistance) {
          continue;
        }
        if(node->numTriangles > 0) {
          for(const auto cellId : node->indices) {
            processCell(cellId);
          }
          continue;
        }
        std::pair<const Node *, double> nearChild{
          node->m_left.get(), distanceToNode(node->m_left.get())};
        std::pair<const Node *, double> farChild{
          node->m_right.get(), distanceToNode(node->m_right.get())};
        if(farChild.second < nearChild.second) {
          std::swap(nearChild, farChild);
        }
        // process the nearest child first
        stack[stackSize++] = farChild;
        stack[stackSize++] = nearChild;
      }
    }

    bool MollerTrumbore(Ray &ray,
                        const IT v0,
                        const IT v1,
                        const IT v2,
                        const float *vertexCoords) const {
      constexpr float kEpsilon = 1e-8;

      float v0v1[3], v0v2[3], pvec[3], tvec[3], qvec[3];
      ttk::Geometry::subtractVectors(
        &vertexCoords[v0], &vertexCoords[v1], v0v1);
      ttk::Geometry::subtractVectors(
        &vertexCoords[v0], &vertexCoords[v2], v0v2);
      ttk::Geometry::crossProduct(ray.m_direction, v0v2, pvec);
      const float det = ttk::Geometry::dotProduct(v0v1, pvec);
      if(det > -kEpsilon && det < kEpsilon)
        return false;

      const float invDet = 1.0f / det;

      ttk::Geometry::subtractVectors(&vertexCoords[v0], ray.m_origin, tvec);
      const float u = ttk::Geometry::dotProduct(tvec, pvec) * invDet;
      if(u < 0.0 || u > 1.0)
        return false;

      ttk::Geometry::crossProduct(tvec, v0v1, qvec);
      const float v = ttk::Geometry::dotProduct(ray.m_direction, qvec) * invDet;
      if(v < 0.0 || u + v > 1.0)
        return false;

      const float t = ttk::Geometry::dotProduct(v0v2, qvec) * invDet;
      ray.distance = t;
      ray.u = u;
      ray.v = v;

      return true;
    }

    bool intersect(Ray &r,
                   const IT *connectivityList,
                   const float *vertexCoords,
                   int *triangleIndex,
                   float *distance,
                   std::vector<int> &triangles,
                   std::vector<float> &distances,
                   bool segmentIntersection = false) const {
      bool wasHit = false;
      float nearestTriangle = std::numeric_limits<float>::max();
      std::stack<Node *> stack;
      Node *node = &nodes.get()[0];
      if(!wasNodeHit(r, node)) {
        return false;
      }
      stack.push(node);
      while(stack.size() != 0) {
        node = stack.top();
        stack.pop();
        if(wasNodeHit(r, node)) {

          if(node->numTriangles > 0) {

            for(int i = 0; i < node->numTriangles; i++) {
              bool hasHit = false;
              int const triIdx = node->indices[i];

              IT v0 = connectivityList[triIdx * 3 + 0];
              IT v1 = connectivityList[triIdx * 3 + 1];
              IT v2 = connectivityList[triIdx * 3 + 2];
              v0 *= 3;
              v1 *= 3;
              v2 *= 3;
              hasHit = MollerTrumbore(r, v0, v1, v2, vertexCoords);
              if(hasHit
                 and (not segmentIntersection
                      or (r.distance >= 0 and r.distance <= 1))) {
                wasHit = true;
                triangles.emplace_back(triIdx);
                distances.emplace_back(r.distance);
                if(r.distance < nearestTriangle) {
                  *triangleIndex = triIdx;
                  nearestTriangle = r.distance;
                  *distance = r.distance;
                }
              }
            }
          } else {

            if(node->m_right != nullptr) {
              stack.push(node->m_right.get());
            }
            if(node->m_left != nullptr) {
              stack.push(node->m_left.get());
            }
          }
        }
      }
      return wasHit;
    }

    bool intersect(Ray &r,
                   const IT *connectivityList,
                   const float *vertexCoords,
                   int *triangleIndex,
                   float *distance,
                   bool segmentIntersection = false) const {
      std::vector<int> triangles;
      std::vector<float> distances;
      return intersect(r, connectivityList, vertexCoords, triangleIndex,
                       distance, triangles, distances, segmentIntersection);
    }

    bool intersect(Ray &r,
                   const IT *connectivityList,
                   const float *vertexCoords,
                   std::vector<int> &triangles,
                   std::vector<float> &distances,
                   bool segmentIntersection = false) const {
      int triangleIndex;
      float distance;
      return intersect(r, connectivityList, vertexCoords, &triangleIndex,
                       &distance, triangles, distances, segmentIntersection);
    }

    bool wasNodeHit(const Ray &r, Node *n) const {
      float tmin = (n->m_minX - r.m_origin[0]) / r.m_direction[0];
      float tmax = (n->m_maxX - r.m_origin[0]) / r.m_direction[0];

      if(tmin > tmax)
        std::swap(tmin, tmax);

      float tymin = (n->m_minY - r.m_origin[1]) / r.m_direction[1];
      float tymax = (n->m_maxY - r.m_origin[1]) / r.m_direction[1];

      if(tymin > tymax)
        std::swap(tymin, tymax);

      if((tmin > tymax) || (tymin > tmax))
        return false;

      if(tymin > tmin)
        tmin = tymin;

      if(tymax < tmax)
        tmax = tymax;

      float tzmin = (n->m_minZ - r.m_origin[2]) / r.m_direction[2];
      float tzmax = (n->m_maxZ - r.m_origin[2]) / r.m_direction[2];

      if(tzmin > tzmax)
        std::swap(tzmin, tzmax);

      if((tmin > tzmax) || (tzmin > tmax))
        return false;

      if(tzmin > tmin)
        tmin = tzmin;

      if(tzmax < tmax)
        tmax = tzmax;

      return true;
    }

  private:
    std::shared_ptr<Node> nodes;
    // position of the first vertex of a cell in the connectivity list
    // (triangles if no offset is provided)
    inline size_t getCellBegin(const size_t cellId, const IT *offsets) const {
      return offsets != nullptr ? offsets[cellId] : 3 * cellId;
    }
  };
} // namespace ttk

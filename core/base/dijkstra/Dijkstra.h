#pragma once

#include <Geometry.h>
#include <Triangulation.h>

#include <algorithm>
#include <array>
#include <functional>
#include <limits>
#include <queue>
#include <tuple>

namespace ttk {
  namespace Dijkstra {
    /**
     * @brief Compute the Dijkstra shortest path from source
     *
     * @param[in] source Source vertex for the Dijkstra algorithm
     * @param[in] triangulation Access to neighbor vertices
     * @param[out] outputDists Distances to source for every mesh vertex
     * @param[in] bounds Stop the algorithm if all vertices are reached
     * @param[in] mask Vector masking the triangulation
     *
     * @return 0 in case of success
     */
    template <typename T,
              typename triangulationType = ttk::AbstractTriangulation>
    int shortestPath(const SimplexId source,
                     const triangulationType &triangulation,
                     std::vector<T> &outputDists,
                     const std::vector<SimplexId> &bounds
                     = std::vector<SimplexId>(),
                     const std::vector<bool> &mask = std::vector<bool>()) {

      // should we process the whole mesh or stop at some point?
      bool const processAllVertices = bounds.empty();
      // total number of vertices in the mesh
      size_t const vertexNumber = triangulation.getNumberOfVertices();
      // is there a mask?
      bool const isMask = !mask.empty();

      // check mask size
      if(isMask && mask.size() != vertexNumber) {
        return 1;
      }

      // list all reached bounds
      std::vector<bool> reachedBounds;

      // alloc and fill reachedBounds
      if(!processAllVertices) {
        reachedBounds.resize(bounds.size(), false);
      }

      // preprocess output vector
      outputDists.clear();
      outputDists.resize(vertexNumber, std::numeric_limits<T>::infinity());

      // link vertex and current distance to source
      using pq_t = std::pair<T, SimplexId>;

      // priority queue storing pairs of (distance, vertices TTK id)
      std::priority_queue<pq_t, std::vector<pq_t>, std::greater<pq_t>> pq;

      // init pipeline
      pq.push(std::make_pair(T(0.0F), source));
      outputDists[source] = T(0.0F);

      while(!pq.empty()) {
        auto elem = pq.top();
        pq.pop();
        auto vert = elem.second;
        std::array<float, 3> vCoords{};
        triangulation.getVertexPoint(vert, vCoords[0], vCoords[1], vCoords[2]);

        auto nneigh = triangulation.getVertexNeighborNumber(vert);

        for(SimplexId i = 0; i < nneigh; i++) {
          // neighbor Id
          SimplexId neigh{};
          triangulation.getVertexNeighbor(vert, i, neigh);

          // limit to masked vertices
          if(isMask && !mask[neigh]) {
            continue;
          }

          // neighbor coordinates
          std::array<float, 3> nCoords{};
          triangulation.getVertexPoint(
            neigh, nCoords[0], nCoords[1], nCoords[2]);
          // (square) distance between vertex and neighbor
          T distVN = Geometry::distance(vCoords.data(), nCoords.data());
          if(outputDists[neigh] > outputDists[vert] + distVN) {
            outputDists[neigh] = outputDists[vert] + distVN;
            if(!processAllVertices) {
              // check if neigh in bounds
              auto it = std::find(bounds.begin(), bounds.end(), neigh);
              if(it != bounds.end()) {
                // mark it as found
                reachedBounds[it - bounds.begin()] = true;
              }
              // break if all are found
              if(std::all_of(reachedBounds.begin(), reachedBounds.end(),
                             [](const bool v) { return v; })) {
                break;
              }
            }
            pq.push(std::make_pair(outputDists[neigh], neigh));
          }
        }
      }

      return 0;
    }

    /**
     * @brief Seed for @ref multiSourceShortestPath
     */
    template <typename T>
    struct Seed {
      /** Seed vertex */
      SimplexId vertex;
      /** Initial distance at the seed vertex */
      T distance;
      /** Label propagated from the seed (non-negative) */
      SimplexId label;
    };

    /**
     * @brief Compute the shortest paths to the closest seed, with a single
     * traversal of the triangulation
     *
     * In case of equality between several seeds, the lowest label is selected.
     *
     * @param[in] seeds Seeds (several seeds can share the same vertex or the
     * same label)
     * @param[in] triangulation Access to neighbor vertices
     * @param[out] outputDists Distance to the closest seed for every mesh
     * vertex (pre-allocated, infinity for unreachable vertices)
     * @param[out] outputLabels Label of the closest seed for every mesh vertex
     * (pre-allocated, -1 for unreachable vertices)
     *
     * @return 0 in case of success
     */
    template <typename T,
              typename triangulationType = ttk::AbstractTriangulation>
    int multiSourceShortestPath(const std::vector<Seed<T>> &seeds,
                                const triangulationType &triangulation,
                                T *const outputDists,
                                SimplexId *const outputLabels) {

      const SimplexId vertexNumber = triangulation.getNumberOfVertices();
      std::fill(outputDists, outputDists + vertexNumber,
                std::numeric_limits<T>::infinity());
      std::fill(outputLabels, outputLabels + vertexNumber, -1);

      // (distance, label, vertex)
      using pq_t = std::tuple<T, SimplexId, SimplexId>;
      std::priority_queue<pq_t, std::vector<pq_t>, std::greater<pq_t>> pq;

      const auto update = [&](const SimplexId vertex, const T dist,
                              const SimplexId label) {
        if(dist < outputDists[vertex]
           || (dist == outputDists[vertex] && label < outputLabels[vertex])) {
          outputDists[vertex] = dist;
          outputLabels[vertex] = label;
          pq.emplace(dist, label, vertex);
        }
      };

      for(const auto &seed : seeds) {
        update(seed.vertex, seed.distance, seed.label);
      }

      while(!pq.empty()) {
        const auto [dist, label, vert] = pq.top();
        pq.pop();

        // skip outdated entries
        if(dist != outputDists[vert] || label != outputLabels[vert]) {
          continue;
        }

        std::array<float, 3> vCoords{};
        triangulation.getVertexPoint(vert, vCoords[0], vCoords[1], vCoords[2]);

        const auto nneigh = triangulation.getVertexNeighborNumber(vert);
        for(SimplexId i = 0; i < nneigh; i++) {
          SimplexId neigh{};
          triangulation.getVertexNeighbor(vert, i, neigh);
          std::array<float, 3> nCoords{};
          triangulation.getVertexPoint(
            neigh, nCoords[0], nCoords[1], nCoords[2]);
          const T distVN = Geometry::distance(vCoords.data(), nCoords.data());
          update(neigh, dist + distVN, label);
        }
      }

      return 0;
    }

  } // namespace Dijkstra
} // namespace ttk

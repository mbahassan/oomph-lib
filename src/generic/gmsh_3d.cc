//
// Created by iqraa on 11-12-2026.
//

#include "gmsh_3d.h"


  /*! Constructor */

  /*! Fill in internals based on the element type. */
  void GMSH::Gmsh3D::kernel()
  {
    const auto lastType = getElements().elementType.back();
    const bool isHex2nd = lastType == HEXA2ndORDER;

    if (lastType != Hexahedral_ && !isHex2nd)
      throw std::invalid_argument("Mesh does not contain 3D Hexahedral "
                                  "elements (linear or second-order).");

    nodesPerElement = isHex2nd ? 27 : 8;
    edgesPerElement = 12;
    facesPerElement = 6;

    allocateEdgesAndQuadsSize();
    collectEdges();
    collectQuads();
    collectHexas();

    // Optimization: Pre-build lookup maps for quads and edges
    std::unordered_map<std::vector<int>, int, VectorHash> quadLookup;
    quadLookup.reserve(quads.nodesTag.size() * 2);
    for (auto i = 0UL; i < quads.nodesTag.size(); ++i)
    {
      std::vector<int> canonicalFace = quads.nodesTag[i];
      std::sort(canonicalFace.begin(), canonicalFace.end());
      quadLookup[canonicalFace] = static_cast<int>(i);
    }

    std::unordered_map<std::vector<int>, int, VectorHash> edgeLookup;
    edgeLookup.reserve(edges.nodesTag.size() * 2);
    for (auto i = 0UL; i < edges.nodesTag.size(); ++i)
    {
      edgeLookup[getCanonicalEdge(edges.nodesTag[i])] = static_cast<int>(i);
    }

    // Single pass over hexas: fix orientation + collect missing quads/edges
    for (int i = 0; i < static_cast<int>(hexas.hexaTag.size()); ++i)
    {
      auto& hNodes = hexas.nodesTag[i];

      if (!correctOrientation(hNodes))
      {
        if (isVerbose())
          std::cout << "Inverting hex " << hexas.hexaTag[i] << '\n';
        std::swap_ranges(
          hNodes.begin(), hNodes.begin() + 4, hNodes.begin() + 4);
      }


      for (auto& face : getFaces(hNodes))
      {
        std::vector<int> canonicalFace = face;
        std::sort(canonicalFace.begin(), canonicalFace.end());
        auto [itQuad, insertedQuad] = quadLookup.try_emplace(canonicalFace, -1);
        if (insertedQuad)
        {
          int newQuadIdx = static_cast<int>(quads.quadTag.size());
          itQuad->second = newQuadIdx;
          quads.entityDim.emplace_back(defFlag);
          quads.entityTag.emplace_back(defFlag);
          quads.quadTag.emplace_back(newQuadIdx);
          quads.edgesTag.emplace_back();
          quads.nodesTag.emplace_back(face);
          quads.boundaries.emplace_back(std::set{defFlag});
        }

        std::vector<std::vector<int>> lines = getEdgesFromNodes(face);
        for (auto& line : lines)
        {
          auto canonicalLine = getCanonicalEdge(line);
          auto [itEdge, insertedEdge] =
            edgeLookup.try_emplace(canonicalLine, -1);
          if (insertedEdge)
          {
            int newEdgeIdx = static_cast<int>(edges.edgeTag.size());
            itEdge->second = newEdgeIdx;
            edges.entityDim.emplace_back(defFlag);
            edges.entityTag.emplace_back(defFlag);
            edges.edgeTag.emplace_back(newEdgeIdx);
            edges.nodesTag.emplace_back(line);
            edges.boundaries.emplace_back(std::set{defFlag});
          }
        }
      }
    }

    fillInTags();

    /// Renumber BC
    for (auto& bc : nodes.boundaries) remapBC(bc);
    for (auto& bc : edges.boundaries) remapBC(bc);
    for (auto& bc : quads.boundaries) remapBC(bc);
    for (auto& bc : hexas.boundaries) remapBC(bc);
  }

  /*! Fill in [hexes] vector */
  bool GMSH::Gmsh3D::collectHexas()
  {
    bool isHexas = false;

    // Allocate Quads
    hexas.entityDim.assign(nHexas, 0);
    hexas.entityTag.assign(nHexas, 0);
    hexas.hexaTag.assign(nHexas, 0);
    hexas.nodesTag.assign(nHexas, {});
    hexas.edgesTag.assign(nHexas, {});
    hexas.quadsTag.assign(nHexas, {});
    hexas.boundaries.assign(nHexas, {defFlag});

    // Optimization: Build a lookup map for tuples
    std::unordered_map<int, const std::vector<int>*> tupleMap;
    for (const auto& tuple : tuples)
    {
      if (tuple.EntityType == 3)
      { // Only 3D entities for hexas BC
        tupleMap[tuple.entityTag] = &tuple.boundary;
      }
    }

    int counter = 0;
    const auto& elm = getElements();
    for (int i = 0; i < elm.elementType.size(); i++)
    {
      if (elm.elementType[i] == Hexahedral_ ||
          elm.elementType[i] == HEXA2ndORDER)
      {
        hexas.entityDim[counter] = elm.entityDim[i];
        hexas.entityTag[counter] = elm.entityTag[i];

        // hexa.hexaTag = element.elementTag; // original gmsh file numbering
        hexas.hexaTag[counter] = counter;
        hexas.nodesTag[counter] = elm.genTag.at(i);

        // assign BC
        auto itTuple = tupleMap.find(hexas.entityTag[counter]);
        if (itTuple != tupleMap.end())
        {
          hexas.boundaries[counter].clear();
          hexas.boundaries[counter].insert(itTuple->second->begin(),
                                           itTuple->second->end());

          // and then, loop over the current quad nodes and give them the same
          // BC of the hexa
          for (auto& nodeTag : hexas.nodesTag[counter])
          {
            nodes.boundaries[nodeTag].insert(itTuple->second->begin(),
                                             itTuple->second->end());
            nodes.boundaries[nodeTag].erase(defFlag);
          }
        }
        counter++;
        // I found hexas element
        isHexas = true;
      }
    }

    return isHexas;
  }

  /*! @brief get faces form current hexa. */
  std::vector<std::vector<int>> GMSH::Gmsh3D::getFaces(
    const std::vector<int>& nodesTag)
  {
    std::vector<std::vector<int>> _faces(6);
    if (nodesTag.size() == 27)
    {
      _faces[0] = {nodesTag[3],
                   nodesTag[2],
                   nodesTag[1],
                   nodesTag[0],
                   nodesTag[13],
                   nodesTag[11],
                   nodesTag[8],
                   nodesTag[9],
                   nodesTag[20]};
      _faces[1] = {nodesTag[4],
                   nodesTag[5],
                   nodesTag[6],
                   nodesTag[7],
                   nodesTag[16],
                   nodesTag[18],
                   nodesTag[19],
                   nodesTag[17],
                   nodesTag[25]};
      _faces[2] = {nodesTag[0],
                   nodesTag[4],
                   nodesTag[7],
                   nodesTag[3],
                   nodesTag[10],
                   nodesTag[17],
                   nodesTag[15],
                   nodesTag[9],
                   nodesTag[22]};
      _faces[3] = {nodesTag[1],
                   nodesTag[2],
                   nodesTag[6],
                   nodesTag[5],
                   nodesTag[11],
                   nodesTag[14],
                   nodesTag[18],
                   nodesTag[12],
                   nodesTag[23]};
      _faces[4] = {nodesTag[0],
                   nodesTag[1],
                   nodesTag[5],
                   nodesTag[4],
                   nodesTag[8],
                   nodesTag[12],
                   nodesTag[16],
                   nodesTag[10],
                   nodesTag[21]};
      _faces[5] = {nodesTag[2],
                   nodesTag[3],
                   nodesTag[7],
                   nodesTag[6],
                   nodesTag[13],
                   nodesTag[15],
                   nodesTag[19],
                   nodesTag[14],
                   nodesTag[24]};
      return _faces;
    }

    _faces[0] = {nodesTag[3], nodesTag[2], nodesTag[1], nodesTag[0]};
    _faces[1] = {nodesTag[4], nodesTag[5], nodesTag[6], nodesTag[7]};
    _faces[2] = {nodesTag[0], nodesTag[1], nodesTag[5], nodesTag[4]};
    _faces[3] = {nodesTag[2], nodesTag[3], nodesTag[7], nodesTag[6]};
    _faces[4] = {nodesTag[0], nodesTag[4], nodesTag[7], nodesTag[3]};
    _faces[5] = {nodesTag[1], nodesTag[2], nodesTag[6], nodesTag[5]};
    return _faces;
  }

  bool GMSH::Gmsh3D::inList(const std::vector<int>& face, Quads& Quads_)
  {
    // loop over the quads and see if face is there
    return std::any_of(Quads_.nodesTag.begin(),
                       Quads_.nodesTag.end(),
                       [&](const std::vector<int>& nodesTag)
                       { return areSimilar(face, nodesTag); });
  }

  bool GMSH::Gmsh3D::inList(const std::vector<int>& edge, Edges& Edges_)
  {
    // loop over the quads and see if face is there
    return std::any_of(Edges_.nodesTag.begin(),
                       Edges_.nodesTag.end(),
                       [&](const std::vector<int>& nodesTag)
                       { return areSimilar(edge, nodesTag); });
  }

  /*! @brief Check the orientation. */
  bool GMSH::Gmsh3D::correctOrientation(const std::vector<int>& nodesTag)
  {
    const std::vector<double> pyrCenter = get3DCenter(nodesTag);

    // Get outwards pointing faces.
    const std::vector<std::vector<int>> faces = getFaces(nodesTag);

    // we just need the first and second face (I think: two faces check is
    // enough!)
    std::vector<std::vector<int>> quads_ = {faces[0], faces[1]};

    auto isCorrectOriented = [&](std::vector<int>& face)
    {
      std::vector<double> aa = getArea(face);
      std::vector<double> fCenter = get2DCenter(face);

      if (((fCenter - pyrCenter) & aa) < 0)
      {
        // Incorrectly oriented
        return false;
      }
      return true;
    };

    return std::all_of(quads_.begin(), quads_.end(), isCorrectOriented);
  }

  std::vector<double> GMSH::Gmsh3D::get3DCenter(const std::vector<int>& nodesTag)
  {
    // estimation of the center of the hexa element
    std::vector apex(3, 0.0);
    apex = get2DCenter(nodesTag);

    // Get Hexa faces
    std::vector<std::vector<int>> faces = getFaces(nodesTag);

    // Calculate the center by breaking the hexa into pyramids and
    // volume-weighted averaging their centers
    double sumV = 0.0;
    std::vector sumVc(3, 0.0);

    // loop over faces
    for (auto& face : faces)
    {
      std::vector<double> fCenter = get2DCenter(face);

      std::vector<double> pyrHeight = apex - fCenter;
      std::vector<double> fArea = getArea(face);

      double pyrVol = std::abs((1.0 / 3.0) * (fArea & pyrHeight));

      std::vector<double> pyrCenter(3, 0);
      pyrCenter = (3.0 / 4.0) * fCenter + (1.0 / 4.0) * apex;

      if (pyrVol < small)
      {
        std::cerr << "zero or negative pyramid volume: " << -pyrVol
                  << " for hexa " << hexas.hexaTag.size() << std::endl;
      }

      sumVc -= pyrVol * pyrCenter;
      sumV -= pyrVol;
    }
    return sumVc / (sumV + vSmall);
  }

  std::vector<double> GMSH::Gmsh3D::get2DCenter(const std::vector<int>& nodesTag)
  {
    std::vector center{0.0, 0.0, 0.0};
    for (auto& nodeTag : nodesTag)
    {
      center += {nodes.X[nodeTag], nodes.Y[nodeTag], nodes.Z[nodeTag]};
    }
    return center / static_cast<double>(nodesTag.size());
  }

  std::vector<double> GMSH::Gmsh3D::getArea(const std::vector<int>& points)
  {
    // If the face is a triangle, do a direct calculation
    if (points.size() == 3)
    {
      auto a = points[0];
      auto b = points[1];
      auto c = points[2];
      const std::vector ba{nodes.X[b] - nodes.X[a],
                           nodes.Y[b] - nodes.Y[a],
                           nodes.Z[b] - nodes.Z[a]};
      const std::vector ca{nodes.X[c] - nodes.X[a],
                           nodes.Y[c] - nodes.Y[a],
                           nodes.Z[c] - nodes.Z[a]};
      return 0.5 * ((ba) ^ (ca));
    }

    // For more complex faces, decompose into triangles ...

    // Compute an estimate of the centre as the average of the points
    std::vector pAvg = {0.0, 0.0, 0.0};
    for (auto point : points)
    {
      pAvg += {nodes.X[point], nodes.Y[point], nodes.Z[point]};
    }
    pAvg /= double(points.size());

    // Compute the face area normal and unit normal by summing up the
    // normals of the triangles formed by connecting each edge to the
    // point average.
    std::vector sumA = {0., 0., 0.};
    for (int pi = 0; pi < points.size(); ++pi)
    {
      const std::vector p = {
        nodes.X[points[pi]], nodes.Y[points[pi]], nodes.Z[points[pi]]};

      // Get the next point, considering cyclic indexing
      const auto pr = points[(pi + 1) % points.size()];
      const std::vector pNext = {nodes.X[pr], nodes.Y[pr], nodes.Z[pr]};

      const std::vector<double> a = (pNext - p) ^ (pAvg - p);

      sumA += a;
    }

    return 0.5 * sumA;
  }

  void GMSH::Gmsh3D::fillInTags()
  {
    // 1. Pre-build lookup map for edges to avoid O(E) search
    std::unordered_map<std::vector<int>, int, VectorHash> edgeLookup;
    edgeLookup.reserve(edges.edgeTag.size());
    for (int i = 0; i < static_cast<int>(edges.edgeTag.size()); ++i)
    {
      edgeLookup[getCanonicalEdge(edges.nodesTag[i])] = edges.edgeTag[i];
    }

    // 2. Pre-build node->hexa lookup map
    auto makeKey = [](std::vector<int> v)
    {
      std::sort(v.begin(), v.end());
      return v;
    };

    std::unordered_map<std::vector<int>, int, VectorHash>
      quadNodeKey_to_hexaIdx;
    quadNodeKey_to_hexaIdx.reserve(hexas.hexaTag.size() * 6);
    for (int hi = 0; hi < static_cast<int>(hexas.hexaTag.size()); ++hi)
    {
      hexas.quadsTag[hi].assign(6, defFlag);
      hexas.edgesTag[hi].assign(12, defFlag);

      for (auto& face : getFaces(hexas.nodesTag[hi]))
      {
        quadNodeKey_to_hexaIdx[makeKey(face)] = hi;
      }
    }

    std::vector<int> hexaQuadCount(hexas.hexaTag.size(), 0);
    std::vector<int> hexaEdgeCount(hexas.hexaTag.size(), 0);

    // 3. Process quads and establish quad-edge and hexa-quad/edge connectivity
    for (int qIdx = 0; qIdx < static_cast<int>(quads.quadTag.size()); ++qIdx)
    {
      const int qTag = quads.quadTag[qIdx];
      const auto& qNodes = quads.nodesTag[qIdx];
      auto& qEdges = quads.edgesTag[qIdx];
      const auto& qBc = quads.boundaries[qIdx];

      qEdges.clear();

      // Hexa-Quad mapping
      auto itHexa = quadNodeKey_to_hexaIdx.find(makeKey(qNodes));
      int hi = (itHexa != quadNodeKey_to_hexaIdx.end()) ? itHexa->second : -1;

      if (hi != -1 && hexaQuadCount[hi] < 6)
      {
        hexas.quadsTag[hi][hexaQuadCount[hi]++] = qTag;
        if (qBc.find(defFlag) == qBc.end())
        {
          hexas.boundaries[hi].insert(qBc.begin(), qBc.end());
          hexas.boundaries[hi].erase(defFlag);
        }
      }

      // Quad-Edge mapping
      std::vector<std::vector<int>> lines = getEdgesFromNodes(qNodes);
      for (auto& line : lines)
      {
        auto itEdge = edgeLookup.find(getCanonicalEdge(line));
        if (itEdge != edgeLookup.end())
        {
          int eTag = itEdge->second;
          qEdges.push_back(eTag);

          if (qBc.find(defFlag) == qBc.end())
          {
            edges.boundaries[eTag].insert(qBc.begin(), qBc.end());
            edges.boundaries[eTag].erase(defFlag);
          }

          // Hexa-Edge mapping (avoiding duplicates)
          if (hi != -1 && hexaEdgeCount[hi] < 12)
          {
            bool duplicate = false;
            for (int k = 0; k < hexaEdgeCount[hi]; ++k)
            {
              if (hexas.edgesTag[hi][k] == eTag)
              {
                duplicate = true;
                break;
              }
            }
            if (!duplicate)
            {
              hexas.edgesTag[hi][hexaEdgeCount[hi]++] = eTag;
            }
          }
        }
      }
    }

    // 4. Propagate BCs from edges to nodes
    for (int eIdx = 0; eIdx < static_cast<int>(edges.edgeTag.size()); ++eIdx)
    {
      const auto& bc = edges.boundaries[eIdx];
      if (bc.size() > 1 || bc.find(defFlag) == bc.end())
      {
        for (int node : edges.nodesTag[eIdx])
        {
          nodes.boundaries[node].insert(bc.begin(), bc.end());
          if (nodes.boundaries[node].size() > 1)
          {
            nodes.boundaries[node].erase(defFlag);
          }
        }
      }
    }
  }

  void GMSH::Gmsh3D::hexasInfo() const
  {
    int i = 0;
    std::cout << "- Hexas: \n";
    for (const int hexa : hexas.hexaTag)
    {
      std::cout << "-- Tag: " << hexa << '\n';

      std::cout << " BC: ";
      for (const int boundary : hexas.boundaries[hexa])
      {
        std::cout << boundary << ' ';
      }

      std::cout << " Quads: (";
      for (const int quad : hexas.quadsTag[hexa])
      {
        std::cout << quad << ' ';
      }
      std::cout << ')';

      std::cout << " Edges: (";
      for (const int edge : hexas.edgesTag[hexa])
      {
        std::cout << edge << ' ';
      }
      std::cout << ')';

      std::cout << " Nodes: (";
      for (const int node : hexas.nodesTag[hexa])
      {
        std::cout << node << ' ';
      }
      std::cout << ')';
      i += 1;
    }
    std::cout << '\n';
  }

  void GMSH::Gmsh3D::printInfo(bool verbose)
  {
    if (isVerbose())
    {
      std::cout << "Start Mesh Info ...\n";
      std::cout << " - Statistics\n";
      std::cout << " -- # of Nodes: " << nodes.nodeTag.size() << '\n';
      std::cout << " -- # of Edges: " << edges.edgeTag.size() << '\n';
      std::cout << " -- # of Quads: " << quads.quadTag.size() << '\n';
      std::cout << " -- # of Hexas: " << hexas.hexaTag.size() << '\n';
      std::cout << " -- # of bc   : " << getBoundaries().size() << '\n';
    }

    if (isVerbose())
    {
      std::cout << "- Renumbering: \n";
      for (int i : oldNumber)
      {
        constexpr int precision = 6;
        constexpr int width = 2;
        std::cout << "-- bc: " << i << " ---> " << orderedBC[i] << '\n';
      }
    }

    // print all the info
    if (verbose)
    {
      nodesInfo();
      edgesInfo();
      quadsInfo();
      hexasInfo();

      std::cout << "End Mesh Info ...\n";
    }
  }

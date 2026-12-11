//
// Created by iqraa on 11-12-2026.
//

#ifndef OOMPHLIB_GMSH_DATA_H
#define OOMPHLIB_GMSH_DATA_H

#include "gmsh_read.h"
namespace GMSH {

  struct VectorHash
  {
    size_t operator()(const std::vector<int>& v) const
    {
      size_t seed = v.size();
      for (auto x : v)
      {
        seed ^= std::hash<int>{}(x) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
      }
      return seed;
    }
  };

  class MeshData : public ReadGmsh
  {
  public:
    // constructor that takes the filename and passes it to ReadGmsh
    explicit MeshData(const std::string_view fileName, const bool verbose = false)
      : ReadGmsh(fileName), verbose_(verbose)
    {
      mesh_name = getMeshFileName(fileName);
    }

    ~MeshData() override = default;

    //// Functions members

    /*!@brief Get boundaries from entities. */
    auto entityTagToBoundaries() -> void;


    /*! @brief renumberBCondition the boundaries. Gmsh gives the user the
     * flexibility to choose the numbering, however oomph-lib require the
     * numbering starting from 0.
     * */
    auto renumberBCondition() -> void
    {
      for (auto& b : getBoundaries())
      {
        oldNumber.push_back(b.tag);
      }
      std::sort(oldNumber.begin(), oldNumber.end());

      for (int i = 0; i < oldNumber.size(); ++i)
      {
        orderedBC[oldNumber[i]] =
          i + 1; // delete the one if you want 0 based b.c.
      }
    }

    /*!@brief
     * Allocate size of Edges and Quads
     */
    auto allocateEdgesAndQuadsSize() -> void
    {
      // Get # of quads to allocate memory
      nEdges = 0, nQuads = 0, nHexas = 0;

      const auto& elm = getElements();
      for (int i = 0; i < elm.elementTag.size(); i++)
      {
        if (elm.elementType[i] == Line_ || elm.elementType[i] == Line2ndOrder_)
        {
          nEdges++;
        }

        if (elm.elementType[i] == QUAD || elm.elementType[i] == QUAD2ndORDER_)
        {
          nQuads++;
        }

        if (elm.elementType[i] == Hexahedral_ ||
            elm.elementType[i] == HEXA2ndORDER)
        {
          nHexas++;
        }
      }
    }


    /*!@brief Fill in [nodes] vector */
    auto collectNodes() -> void
    {
      // Allocate memory
      nodes.entityDim.assign(getNumberOfNodes(), 0);
      nodes.nodeTag.resize(getNumberOfNodes(), 0);
      nodes.entityTag.resize(getNumberOfNodes(), 0);
      nodes.X.resize(getNumberOfNodes(), {});
      nodes.Y.resize(getNumberOfNodes(), {});
      nodes.Z.resize(getNumberOfNodes(), {});
      nodes.boundaries.assign(getNumberOfNodes(), {defFlag});

      // Build a lookup map for tuples (EntityType::Point_)
      std::unordered_map<int, const std::vector<int>*> tupleMap;
      for (auto& [boundary, EntityType, entityTag] : tuples)
      {
        if (EntityType == Point_)
        {
          tupleMap[entityTag] = &boundary;
        }
      }

      int count = 0;
      const auto& vrt = getVertices();
      for (int i = 0; i < vrt.entityTag.size(); i++)
      {
        if (vrt.nodeTag[i] == defFlag) continue;

        nodes.nodeTag[count] = vrt.nodeTag[i] - getMinNodeTag();
        nodes.X[count] = vrt.x[i];
        nodes.Y[count] = vrt.y[i];
        nodes.Z[count] = vrt.z[i];

        if (vrt.numNodesInBlock[i] != 0)
        {
          nodes.entityDim[count] = vrt.entityDim[i];
          nodes.entityTag[count] = vrt.entityTag[i];
        }

        // assign BC
        if (auto it = tupleMap.find(nodes.entityTag[count]);
            it != tupleMap.end())
        {
          nodes.boundaries[count].insert(it->second->begin(),
                                         it->second->end());
        }
        ++count;
      }
    }

    /*!@brief Fill in [edges] vector */
    auto collectEdges() -> bool
    {
      bool isEdges = false;
      int eCounter = 0;

      // Allocate memory
      edges.entityDim.resize(nEdges);
      edges.entityTag.resize(nEdges);
      edges.edgeTag.resize(nEdges);
      edges.nodesTag.resize(nEdges);
      edges.boundaries.assign(nEdges, {});

      // Build a lookup map for tuples (EntityType::Curve_)
      std::unordered_map<int, const std::vector<int>*> tupleMap;
      for (const auto& tuple : tuples)
      {
        if (tuple.EntityType == Curve_)
        {
          tupleMap[tuple.entityTag] = &tuple.boundary;
        }
      }

      const auto& elm = getElements();
      for (int i = 0; i < elm.elementType.size(); ++i)
      {
        if (elm.elementType[i] == Line_ || elm.elementType[i] == Line2ndOrder_)
        {
          edges.entityDim[eCounter] = elm.entityDim[i];
          edges.entityTag[eCounter] = elm.entityTag[i];
          edges.edgeTag[eCounter] = eCounter;
          edges.nodesTag[eCounter] = elm.genTag.at(i);

          // assign BC
          auto it = tupleMap.find(edges.entityTag[eCounter]);
          if (it != tupleMap.end())
          {
            edges.boundaries[eCounter].insert(it->second->begin(),
                                              it->second->end());
          }

          eCounter++;
          isEdges = true;
        }
      }

      return isEdges;
    }


    /*!@brief Fill in [quads] vector */
    virtual auto collectQuads() -> bool
    {
      bool isQuad = false;

      // Allocate Quads
      quads.entityDim.resize(nQuads);
      quads.entityTag.resize(nQuads);
      quads.quadTag.resize(nQuads);
      quads.nodesTag.resize(nQuads);
      quads.edgesTag.resize(nQuads);
      quads.boundaries.assign(nQuads, {});

      // Build a lookup map for tuples key=entityTag; value=boundary
      std::unordered_map<int, const std::vector<int>*> tupleMap;
      for (const auto& tuple : tuples)
      {
        tupleMap[tuple.entityTag] = &tuple.boundary;
      }

      // Optimization: build a map of existing edges for fast lookup in inList
      // replacement Using a canonical representation for edges (sorted node
      // tags) key=nodesTag; value= int
      std::map<std::vector<int>, int> edgeLookup;
      for (const int i : edges.edgeTag)
      {
        edgeLookup[getCanonicalEdge(edges.nodesTag[i])] = i;
      }

      int qCounter = 0;
      const auto& elm = getElements();
      for (int i = 0; i < elm.elementType.size(); ++i)
      {
        if (elm.elementType[i] != QUAD && elm.elementType[i] != QUAD2ndORDER_)
          continue;

        quads.entityTag[qCounter] = elm.entityTag[i];
        quads.entityDim[qCounter] = elm.entityDim[i];
        quads.quadTag[qCounter] = qCounter;
        quads.nodesTag[qCounter] = elm.genTag.at(i);

        // assign BC
        auto it = tupleMap.find(quads.entityTag[qCounter]);
        if (it != tupleMap.end())
        {
          quads.boundaries[qCounter].insert(it->second->begin(),
                                            it->second->end());
        }

        // get edges of the current face/quad
        auto lines = getEdgesFromNodes(quads.nodesTag[qCounter]);
        for (auto& line : lines)
        {
          auto canonicalLine = getCanonicalEdge(line);
          auto eIt = edgeLookup.find(canonicalLine);

          if (eIt == edgeLookup.end())
          {
            int newEdgeTag = static_cast<int>(edges.edgeTag.size());
            edges.entityDim.push_back(quads.entityDim[qCounter]);
            edges.entityTag.push_back(quads.entityTag[qCounter]);
            edges.edgeTag.push_back(newEdgeTag);
            edges.nodesTag.push_back(line);
            edges.boundaries.push_back(quads.boundaries[qCounter]);

            edgeLookup[canonicalLine] = newEdgeTag;
            quads.edgesTag[qCounter].push_back(newEdgeTag);
          }
          else
          {
            quads.edgesTag[qCounter].push_back(eIt->second);
          }
        }

        qCounter++;
        isQuad = true;
      }

      return isQuad;
    }

    /*!@brief get Edges from given quad */
    static std::vector<std::vector<int>> getEdgesFromNodes(
      const std::vector<int>& nodesTag)
    {
      std::vector<std::vector<int>> lines(4);

      // for line with 3 nodes
      if (nodesTag.size() == 9)
      {
        lines[0].resize(3);
        lines[0] = {nodesTag[0], nodesTag[1], nodesTag[4]};
        lines[1].resize(3);
        lines[1] = {nodesTag[1], nodesTag[2], nodesTag[5]};
        lines[2].resize(3);
        lines[2] = {nodesTag[2], nodesTag[3], nodesTag[6]};
        lines[3].resize(3);
        lines[3] = {nodesTag[3], nodesTag[0], nodesTag[7]};
        return lines;
      }

      // for 2 nodes line
      lines[0] = {nodesTag[0], nodesTag[1]};
      lines[1] = {nodesTag[1], nodesTag[2]};
      lines[2] = {nodesTag[2], nodesTag[3]};
      lines[3] = {nodesTag[3], nodesTag[0]};
      return lines;
    }

    static auto inList(const std::vector<int>& edge, const Edges& Edges_)
      -> bool
    {
      // loop over the quads and see if face is there
      return std::any_of(Edges_.nodesTag.begin(),
                         Edges_.nodesTag.end(),
                         [&](const std::vector<int>& nodesTag)
                         { return areSimilar(edge, nodesTag); });
    }

    static std::vector<int> getCanonicalEdge(std::vector<int> nodes)
    {
      if (nodes.size() > 2)
      {
        std::vector<int> ends = {nodes[0], nodes[1]};
        std::sort(ends.begin(), ends.end());
        return ends;
      }
      std::sort(nodes.begin(), nodes.end());
      return nodes;
    }

    /*!@brief Function to check vectors of the same length if they are similar.
     * @param[in] a
     * @param[in] b
     * @param[out]
     * */
    static bool areSimilar(const std::vector<int>& a, const std::vector<int>& b)
    {
      if (a.size() != b.size()) return false;
      // Optimization: for common small cases (2 or 3 nodes)

      if (a.size() == 3)
      {
        // Gmsh 2nd order edge: nodes are [end1, end2, mid]
        // Standard check: ends must match, mid must match
        return (a[0] == b[0] && a[1] == b[1] && a[2] == b[2]) ||
               (a[0] == b[1] && a[1] == b[0] && a[2] == b[2]);
      }

      if (a.size() == 2)
      {
        return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0]);
      }

      // if reach here then its face/quad nodes not edges
      std::vector<int> sa(a.begin(), a.begin() + a.size());
      std::vector<int> sb(b.begin(), b.begin() + b.size());
      std::sort(sa.begin(), sa.end());
      std::sort(sb.begin(), sb.end());
      return sa == sb;
    }

    //// Getters
    auto isVerbose() const -> bool
    {
      return verbose_;
    }

    [[nodiscard]]
    auto getNodesPerElement() const -> int
    {
      return nodesPerElement;
    }

    [[nodiscard]]
    auto getMeshName() const -> std::string
    {
      return mesh_name;
    }

    [[nodiscard]]
    auto getNumHexas() const -> int
    {
      return nHexas;
    }

    auto nodesInfo() const -> void
    {
      int width = 2, precision = 6;
      int i = 0;
      std::cout << "- Nodes:\n";
      for (int ii = 0; ii < nodes.nodeTag.size(); ii++)
      {
        std::cout << "-- Tag: " << nodes.nodeTag[ii];

        std::cout << " BC: ";
        for (int boundary : nodes.boundaries.at(ii))
        {
          std::cout << boundary;
        }

        std::cout << " Coord: (" << nodes.X[ii] << ' ' << nodes.Y[ii] << ' '
                  << nodes.Z[ii] << ')';

        std::cout << "\n\n";
        i += 1;
      }
      std::cout << "\n\n";
    }

    auto edgesInfo() const -> void
    {
      int i = 0;
      std::cout << "- Edges: \n";
      for (int ii = 0; ii < edges.edgeTag.size(); ii++)
      {
        std::cout << "-- Tag: " << edges.edgeTag[ii];

        std::cout << " BC: ";
        for (int boundary : edges.boundaries.at(ii))
        {
          std::cout << boundary << ' ';
        }

        std::cout << " Nodes: ( ";
        for (int node : edges.nodesTag[ii])
        {
          std::cout << node << ' ';
        }
        std::cout << ')';

        std::cout << '\n';
        i += 1;
      }
      std::cout << '\n';
    }


    auto quadsInfo() const -> void
    {
      int i = 0;
      std::cout << "- Quads: \n";
      for (int ii = 0; ii < quads.quadTag.size(); ii++)
      {
        std::cout << "-- Tag: " << quads.quadTag[ii];

        std::cout << " BC: ";
        for (int boundary : quads.boundaries[ii])
        {
          std::cout << boundary << ' ';
        }

        std::cout << " Edges: (";
        for (int edge : quads.edgesTag[ii])
        {
          std::cout << edge << ' ';
        }
        std::cout << ')';

        std::cout << " Nodes: (";
        for (int node : quads.nodesTag[ii])
        {
          std::cout << node << ' ';
        }
        std::cout << ")\n";
        i += 1;
      }
      std::cout << '\n';
    }

    // Apply remapping to a single set in-place
    void remapBC(std::set<int>& bc) const
    {
      std::set<int> remapped;
      for (const int val : bc)
      {
        if (const auto it = orderedBC.find(val); it != orderedBC.end())
          remapped.insert(it->second);
        else
          remapped.insert(val); // keep if not in map (e.g. defFlag)
      }
      bc = std::move(remapped);
    }



    /// The main elements in every structured mesh
    Hexas hexas;
    Nodes nodes;
    Edges edges;
    Quads quads;
    std::unordered_map<int, int> orderedBC;
  protected:
    virtual void kernel() = 0;
    virtual void printInfo(bool info) = 0;

    /// B.C. related variables
    std::vector<int> oldNumber;


    int nodesPerElement = 0;
    int edgesPerElement = 0;

    std::vector<Tuple> tuples;

    int nEdges = 0, nQuads = 0, nHexas = 0;

  private:
    bool verbose_ = false;
    std::string mesh_name;
  };

}

#endif // OOMPHLIB_GMSH_DATA_H

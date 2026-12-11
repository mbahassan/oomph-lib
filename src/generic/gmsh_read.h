//
// Created by iqraa on 20-1-24.
//

#ifndef READ_GMSH_H
#define READ_GMSH_H


#include "Vector.h"
#include "oomph_utilities.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace GMSH
{


  inline constexpr double small = std::numeric_limits<double>::epsilon();
  inline constexpr double vSmall = std::numeric_limits<double>::min();

  // default flag to initialize all the components of the structs
  inline constexpr int defFlag = 0;


  struct Tuple
  {
    std::vector<int> boundary;
    int EntityType = defFlag;
    int entityTag = defFlag;
  };

  struct RobbinBC
  {
    int dim = defFlag;
    int tag = defFlag;
    std::map<std::string, int> physicalNames;
  };

  /*! \brief: This for point entities. */
  struct Points
  {
    std::vector<int> pointTag{defFlag}, numPhysicalTags{defFlag};
    std::vector<double> x{defFlag}, y{defFlag}, z{defFlag};
    std::map<int, std::vector<int>> physicalTags;
  };

  /*! \brief: This for curve entities. */
  struct Curves
  {
    std::vector<int> curveTag{}, numPhysicalTags{};
    std::map<int, std::vector<int>> physicalTags{};
    std::vector<int> numBoundingPoints{defFlag};
    std::map<int, std::vector<int>> pointTags{};
  };

  /*! \brief: This for surface entities. */
  struct Surfaces
  {
    std::map<int, std::vector<int>> physicalTags;
    std::map<int, std::vector<int>> curveTags;
    std::vector<int> surfaceTag{}, numPhysicalTags{};
    std::vector<int> numBoundingCurves{};
  };

  /*! \brief: This for volume entities. */
  struct Volumes
  {
    std::map<int, std::vector<int>> physicalTags{};
    std::map<int, std::vector<int>> surfaceTags{};
    std::vector<int> volumeTag{}, numPhysicalTags{};
    std::vector<int> numBoundingSurfaces{}; // always six surface tags
  };

  /*! \brief: This for the point entity of the entity mesh. */
  struct Vertices
  {
    std::map<int, std::vector<int>> boundaries{};
    std::vector<double> x{}, y{}, z{};
    std::vector<int> entityDim{}, entityTag{}, parametric_{}, numNodesInBlock{};
    std::vector<int> nodeTag{};
  };

  /*! \brief: This for elements including points, edges, quads and hex elements.
   */
  struct Elements
  {
    std::vector<std::vector<int>>
      genTag{}; // generic tag for node, edge, quad and hex
    std::vector<int> entityDim{}, entityTag{}, elementType{},
      numElementsInBlock{};
    std::vector<int> elementTag{};
    std::vector<int> nodeTag{};

    std::map<int, std::set<int>> boundaries{};
  };

  /*! \brief: This for actual node of the mesh. */
  struct Nodes
  {
    std::vector<std::set<int>> boundaries;
    std::vector<double> X{}, Y{}, Z{};
    std::vector<int> entityDim{}, nodeTag{defFlag}, entityTag{defFlag};
  };

  struct Edges
  {
    std::vector<std::set<int>> boundaries{};
    std::vector<std::vector<int>> nodesTag;
    std::vector<int> entityDim, entityTag, edgeTag;
  };

  struct Quads
  {
    std::vector<std::set<int>> boundaries{};
    std::vector<std::vector<int>> nodesTag{};
    std::vector<std::vector<int>> edgesTag{};
    std::vector<int> entityDim{}, entityTag{}, quadTag{};
  };

  struct Hexas
  {
    std::vector<std::set<int>> boundaries{};
    std::vector<std::vector<int>> nodesTag{};
    std::vector<std::vector<int>> edgesTag{};
    std::vector<std::vector<int>> quadsTag{};
    std::vector<int> entityDim{defFlag}, entityTag{defFlag}, hexaTag{defFlag};
  };

  /// Element types
  enum ElementType
  {
    Vertex_ = 15, // point
    Line_ = 1, // edge
    Quadrilateral_ = 3, // face
    Hexahedral_ = 5, // brick
    Line2ndOrder_ = 8,
    Quadrilateral2ndOrder_ = 10,
    Hexahedral2ndOrder_ = 12
  };

  enum EntityType
  {
    Point_ = 0,
    Curve_ = 1,
    Surface_ = 2,
    Volume_ = 3
  };

  template<typename T>
  std::vector<T> operator+(const std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      std::cerr << "Error: Vector sizes do not match for addition."
                << std::endl;
      return std::vector<T>(); // Return an empty vector
    }
    std::vector<T> result(lhs.size());
    for (size_t i = 0; i < lhs.size(); ++i)
    {
      result[i] = lhs[i] + rhs[i];
    }
    return result;
  }

  template<typename T>
  std::vector<T> operator-(const std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      std::cerr << "Error: Vector sizes do not match for subtraction."
                << std::endl;
      return std::vector<T>(); // Return an empty vector
    }
    std::vector<T> result(lhs.size());
    for (size_t i = 0; i < lhs.size(); ++i)
    {
      result[i] = lhs[i] - rhs[i];
    }
    return result;
  }

  template<typename T>
  std::vector<T> operator*(const std::vector<T>& vec, const T& scalar)
  {
    std::vector<T> result(vec.size());
    for (size_t i = 0; i < vec.size(); ++i)
    {
      result[i] = vec[i] * scalar;
    }
    return result;
  }

  template<typename T>
  std::vector<T> operator*(const T& scalar, const std::vector<T>& vec)
  {
    std::vector<T> result(vec.size());
    for (size_t i = 0; i < vec.size(); ++i)
    {
      result[i] = vec[i] * scalar;
    }
    return result;
  }

  template<typename T>
  std::vector<T> operator/(const std::vector<T>& vec, const T& scalar)
  {
    if (scalar == 0)
    {
      throw std::invalid_argument("Error: Division by zero.");
    }
    std::vector<T> result(vec.size());
    for (size_t i = 0; i < vec.size(); ++i)
    {
      result[i] = vec[i] / scalar;
    }
    return result;
  }

  template<typename T>
  std::vector<T> operator/(const T& scalar, const std::vector<T>& vec)
  {
    if (scalar == 0)
    {
      throw std::invalid_argument("Error: Division by zero.");
    }
    std::vector<T> result(vec.size());
    for (size_t i = 0; i < vec.size(); ++i)
    {
      result[i] = vec[i] / scalar;
    }
    return result;
  }

  // Overloading compound assignment operators
  template<typename T>
  std::vector<T>& operator+=(std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      throw std::invalid_argument(
        "Error: Vector sizes do not match for addition.");
    }
    for (size_t i = 0; i < lhs.size(); ++i)
    {
      lhs[i] += rhs[i];
    }
    return lhs;
  }

  template<typename T>
  std::vector<T>& operator-=(std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      throw std::invalid_argument(
        "Error: Vector sizes do not match for subtraction.");
    }
    for (size_t i = 0; i < lhs.size(); ++i)
    {
      lhs[i] -= rhs[i];
    }
    return lhs;
  }

  template<typename T>
  std::vector<T>& operator/=(std::vector<T>& vec, const T& scalar)
  {
    if (scalar == 0)
    {
      throw std::invalid_argument("Error: Division by zero.");
    }
    for (size_t i = 0; i < vec.size(); ++i)
    {
      vec[i] /= scalar;
    }
    return vec;
  }


  template<typename T>
  std::vector<T> operator^(const std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      throw std::invalid_argument(
        "Vectors must have the same dimensionality for cross product.");
    }

    std::vector<T> result(lhs.size());

    result[0] = lhs[1] * rhs[2] - lhs[2] * rhs[1];
    result[1] = lhs[2] * rhs[0] - lhs[0] * rhs[2];
    result[2] = lhs[0] * rhs[1] - lhs[1] * rhs[0];

    return result;
  }


  template<typename T>
  T operator&(const std::vector<T>& lhs, const std::vector<T>& rhs)
  {
    if (lhs.size() != rhs.size())
    {
      throw std::invalid_argument(
        "Vectors must have the same length for dot product.");
    }

    T result = 0;

    size_t n = lhs.size();

    for (size_t i = 0; i < n; ++i)
    {
      result += lhs[i] * rhs[i];
    }

    return result;
  }

  template<typename T>
  T mag(const std::vector<T>& vec)
  {
    return std::sqrt(vec & vec);
  }

  template<typename T>
  T mag(const std::vector<T>& veca, const std::vector<T>& vecb)
  {
    return std::sqrt(veca & vecb);
  }

  class ReadGmsh
  {
  public:
    explicit ReadGmsh(const std::string_view filename);

    // Function to get file name without path and extension
    static std::string getMeshFileName(const std::string_view meshFileName)
    {
      // Find the position of the last '/' or '\\' in the full path
      const size_t lastSlash = meshFileName.find_last_of("/\\");

      // Extract the file name with extension
      const std::string_view fileNameWithExt = (lastSlash == std::string::npos) ?
                                            meshFileName :
                                            meshFileName.substr(lastSlash + 1);

      // Find the position of the last '.' in the file name
      std::size_t lastDot = fileNameWithExt.find_last_of('.');

      // Extract the file name without extension
      std::string_view fileName = (lastDot == std::string::npos) ?
                               fileNameWithExt :
                               fileNameWithExt.substr(0, lastDot);

      return std::string(fileName);
    }

    virtual ~ReadGmsh() = default;

    /// Entities
    [[nodiscard]]
    auto getPointEntities() const -> Points
    {
      return pEntities;
    }

    [[nodiscard]]
    auto getCurveEntities() const -> Curves
    {
      return cEntities;
    }

    [[nodiscard]]
    auto getSurfaceEntities() const -> Surfaces
    {
      return sEntities;
    }

    [[nodiscard]]
    auto getVolumeEntities() const -> Volumes
    {
      return vEntities;
    }

    [[nodiscard]]
    auto getBoundaries() const -> std::vector<RobbinBC>
    {
      return boundaries;
    }

    /// Vertex, and Elements
    [[nodiscard]]
    auto getVertices() const -> Vertices
    {
      return vertices;
    }

    [[nodiscard]]
    auto getElements() const -> Elements
    {
      return elements;
    }

    [[nodiscard]]
    auto getNumberOfNodes() const -> int
    {
      return numNodes;
    }

    [[nodiscard]]
    auto getMinNodeTag() const -> int
    {
      return minNodeTag;
    }

    [[nodiscard]]
    auto is3D() const -> bool
    {
      return is3D_;
    }

    [[nodiscard]]
    auto isStaggered() const -> bool
    {
      return isStaggered_;
    }

    /// Element types defined in GMSH Documentations
    enum ElementType
    {
      Vertex_ = 15, // point
      Line_ = 1, // edge
      QUAD = 3, // face
      Hexahedral_ = 5, // brick
      Line2ndOrder_ = 8,
      QUAD2ndORDER_ = 10,
      HEXA2ndORDER = 12
    };

    enum EntityType
    {
      Point_ = 0,
      Curve_ = 1,
      Surface_ = 2,
      Volume_ = 3
    };

    /// Entities
    Points pEntities;
    Curves cEntities;
    Surfaces sEntities;
    Volumes vEntities;
    std::vector<RobbinBC> boundaries;

  private:
    int numNodes = 0;
    int minNodeTag = 1;

    /// Vertex, and Elements
    Vertices vertices;
    Elements elements;

    // is 3D (default: 2D, and collocated) so the flags below are false
    bool is3D_ = false;
    bool isStaggered_ = false;
    //oomph::Timer timer;
  };



  /*class Gmsh
  {
  public:
    Gmsh() = default;

    explicit Gmsh(const std::string_view filename, bool verbose = false);

    /// No copy
    Gmsh(const Gmsh&) = delete;

    /// No move
    Gmsh(Gmsh&&) = delete;

    /// No move assignment
    Gmsh& operator=(Gmsh&&) = delete;

    /// Destructor
    ~Gmsh() = default;

    const std::vector<Node>& getNodes() const;

    virtual Node& getNode(size_t n)
    {
      return nodes[n];
    }

    const std::vector<Edge>& getEdges() const;
    Edge& getEdge(size_t e)
    {
      return edges[e];
    }

    const std::vector<Quad>& getQuads() const;
    Quad& getQuad(size_t q)
    {
      return quads[q];
    }

    const std::vector<Hexa>& getHexas() const;
    Hexa& getHexa(size_t h)
    {
      return hexas[h];
    }

    static std::vector<Quad> getFaces(const Hexa& hexa);

    /// Getters
    unsigned getBoundSize() const;

    unsigned getNodesSize() const;

    unsigned getEdgesSize() const;

    unsigned getQuadsSize() const;

    unsigned getHexasSize() const;

    unsigned getMeshDim() const;

    int getNodesPerElement() const;

    int getEdgesPerElement() const;

    int getFacesPerElement() const;

    /// \brief: INFO
    void printInfo(bool);

    void nodesInfo();

    void edgesInfo();

    void quadsInfo();

    void hexasInfo();

    int getBoundaryId(const std::string& bName);

    std::vector<Boundary> boundaries;

    std::unordered_map<int, int> orderedBC;

  private:
    static bool inList(std::vector<int>& q, std::vector<Edge>& E);

    static bool inList(std::vector<int>& q, std::vector<Quad>& Q);

    /*! \brief: collect nodes #1#
    void collectNodes();

    /*! \brief: collect the edges into a vector of nodes tags#1#
    bool collectEdges();

    /*! \brief: collect quadrilateral elements into vector of tags and ids#1#
    bool collectQuads();

    /*! \brief: collect hexahedrals elements into vector of tags and ids#1#
    bool collectHexas();

    void addMissingEdge(Quad& quad);

    void addMissingQuad(Hexa& hex);

    void kernel();

    void fillInTags(Hexa& hexa);

    void fillInTags(Quad& quad);

    void addInternalEdge(std::vector<int>& line);

    void addInternalQuad(std::vector<int>& face);

    void renumber();

    static bool areSimilar(std::vector<int> a, std::vector<int> b);

    /*!@brief:
     * get the dimension and the tag of the boundary
     * @param [in] boundary
     * @param [out] DimsAndTags
     * #1#
    void entityTagToBoundaries();

    void renumberBCondition();

    bool correctOrientation(Quad& quad);

    bool correctOrientation(const Hexa& hex);

    static std::vector<Edge> getEdges(const Quad& quad);

    std::vector<double> getCenter(const Hexa& hex);

    std::vector<double> getCenter(const std::vector<int>& nodesTag);

    std::vector<double> getArea(const std::vector<int>& points);


  private:
    // flag to show all info
    bool verbose_ = false;

    std::ifstream mshFile;
    int minNodeTag = 0;
    std::vector<bool> found4;
    std::vector<bool> found2;
    std::vector<bool> found20;

    /// Entities
    std::vector<Point> pEntities;
    std::vector<Curve> cEntities;
    std::vector<Surface> sEntities;
    std::vector<Volume> vEntities;


    /// Vertex, and Elements
    std::vector<Vertex> vertices;
    std::vector<Element> elements;

    ///
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    std::vector<Quad> quads;
    std::vector<Hexa> hexas;
    std::vector<Quad> quadList;
    std::vector<Edge> edgeList;

    // internal added new quads and edges
    std::vector<std::vector<int>> fourNodesList;
    std::vector<std::vector<int>> commonInternalEdges;
    std::vector<std::vector<int>> twoNodesList;
    std::vector<std::vector<int>> internalQuads;

    /// Element types
    enum ElementType
    {
      Vertex_ = 15, // point
      Line_ = 1, // edge
      Quadrilateral_ = 3, // face
      Hexahedral_ = 5, // brick
      Line2ndOrder_ = 8,
      Quadrilateral2ndOrder_ = 10,
      Hexahedral2ndOrder_ = 12
    };

    enum EntityType
    {
      Point_ = 0,
      Curve_ = 1,
      Surface_ = 2,
      Volume_ = 3
    };

    int nodesPerElement = defFlag;

    int edgesPerElement = defFlag;

    int facesPerElement = defFlag;

    //
    std::vector<Tuple> tuples;

    std::vector<int> oldNumber;

    // timing
    std::chrono::duration<double> duration{};
  };*/
} // namespace GMSH
#endif // GMSH_H

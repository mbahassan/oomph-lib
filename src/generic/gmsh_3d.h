//
// Created by iqraa on 11-12-2026.
//

#ifndef OOMPHLIB_GMSH_3D_H
#define OOMPHLIB_GMSH_3D_H

#include "gmsh_data.h"

namespace GMSH
{
  class Gmsh3D : public MeshData
  {
  public:
    explicit Gmsh3D(const std::string_view mshFile, const bool verbose = false)
      : MeshData(mshFile, verbose)
    {
      // start timing reading the file
      entityTagToBoundaries();

      renumberBCondition();

      collectNodes();

      Gmsh3D::kernel();

      Gmsh3D::printInfo(isVerbose());
    }

  protected:
    void kernel() override;
    void printInfo(bool verbose) override;

  private:

    void hexasInfo() const;

    bool collectHexas();

    static std::vector<std::vector<int>> getFaces(
      const std::vector<int>& nodesTag);

    static bool inList(const std::vector<int>& face, Quads& Quads_);
    static bool inList(const std::vector<int>& face, Edges& Edges_);

    bool correctOrientation(const std::vector<int>& nodesTag);

    std::vector<double> get3DCenter(const std::vector<int>& nodesTag);

    std::vector<double> get2DCenter(const std::vector<int>& nodesTag);

    std::vector<double> getArea(const std::vector<int>& points);

    // void renumber3D();

    void fillInTags();

    int facesPerElement = 0;

  };

}


#endif // OOMPHLIB_GMSH_3D_H

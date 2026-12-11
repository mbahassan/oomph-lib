//
// Created by iqraa on 11-12-2026.
//

#include "gmsh_data.h"


auto GMSH::MeshData::entityTagToBoundaries() -> void
{
  tuples.clear();

  // Helper to collect tuples from entities
  auto collect = [&](int dim,
                     const auto&,
                     const auto& tags,
                     const auto& physTags,
                     const auto& numPhys)
  {
    for (auto i = 0UL; i < tags.size(); ++i)
    {
      if (numPhys[i] > 0)
      {
        Tuple t;
        t.entityTag = tags[i];
        t.boundary = physTags.at(i);
        t.EntityType = dim;
        tuples.push_back(std::move(t));
      }
    }
  };

  collect(Point_,
          pEntities,
          pEntities.pointTag,
          pEntities.physicalTags,
          pEntities.numPhysicalTags);
  collect(Curve_,
          cEntities,
          cEntities.curveTag,
          cEntities.physicalTags,
          cEntities.numPhysicalTags);
  collect(Surface_,
          sEntities,
          sEntities.surfaceTag,
          sEntities.physicalTags,
          sEntities.numPhysicalTags);
  collect(Volume_,
          vEntities,
          vEntities.volumeTag,
          vEntities.physicalTags,
          vEntities.numPhysicalTags);
}

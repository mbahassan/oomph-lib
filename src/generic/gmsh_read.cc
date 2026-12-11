//
// Created by iqraa on 20-1-24.
//
#include "gmsh_read.h"


#include <iostream>
#include <cmath>
#include <algorithm>
#include <iomanip>



GMSH::ReadGmsh::ReadGmsh(const std::string_view filename) //: //timer(0)
  {
    //timer.start(0);
    std::cout << ("- GMSH READER");
    std::cout << "-- file name: " << getMeshFileName(filename);
    std::cout << ("-- Reading file: ");

    // Start timing reading the file
    //timer.start(0);

    // Open the file in text mode
    std::ifstream fileStream(filename.data());
    if (!fileStream.is_open())
    {
      std::cerr << "Unable to open " << filename << std::endl;
      std::abort();
    }

    std::string line;
    std::istringstream iss; // Reusable stream

    while (std::getline(fileStream, line))
    {
      if (line == "$MeshFormat")
      {
        double MeshVersion;
        int suffix1, suffix2;
        std::getline(fileStream, line);
        iss.str(line);
        iss >> MeshVersion >> suffix1 >> suffix2;
        iss.clear();

        // Check msh file format
        if (MeshVersion != 4.1 || suffix1 != 0 || suffix2 != 8)
        {
          std::cerr << "Error: Msh file format must be 4.1 0 8" << std::endl;
          std::abort();
        }
      }
      else if (line == "$PhysicalNames")
      {
        int nPhysical = defFlag;
        std::getline(fileStream, line); // Read the number of physical groups
        iss.str(line);
        iss >> nPhysical;
        iss.clear();

        boundaries.resize(nPhysical);
        for (int i = 0; i < nPhysical; ++i)
        {
          RobbinBC boundary;

          std::getline(fileStream, line);
          iss.clear();
          iss.str(line);
          int dim, tag;
          std::string name;

          iss >> dim >> tag; // Read dimension and tag
          iss.ignore(); // Ignore the space before the name
          std::getline(iss, name, '\"'); // Read the name within quotes
          std::getline(iss, name, '\"');
          iss.clear();

          boundary.dim = dim;
          boundary.tag = tag;
          boundary.physicalNames[name] = tag;

          // Save it
          boundaries[i] = boundary;
        }
      }
      else if (line == "$Entities")
      {
        int numPEntity, numCEntity, numSEntity, numVEntity;

        std::getline(fileStream, line);
        iss.str(line);
        iss >> numPEntity >> numCEntity >> numSEntity >> numVEntity;
        iss.clear();

        /// reseve memry for Points Entities members
        pEntities.pointTag.resize(numPEntity);
        pEntities.numPhysicalTags.resize(numPEntity);
        pEntities.x.resize(numPEntity);
        pEntities.y.resize(numPEntity);
        pEntities.z.resize(numPEntity);

        for (int i = 0; i < numPEntity; ++i)
        {
          std::getline(fileStream, line);
          iss.str(line);
          iss >> pEntities.pointTag[i] >> pEntities.x[i] >> pEntities.y[i] >>
            pEntities.z[i] >> pEntities.numPhysicalTags[i];
          iss.clear();

          // Fill the physical tags
          if (pEntities.numPhysicalTags[i] > 0)
          {
            pEntities.physicalTags[i].resize(pEntities.numPhysicalTags[i]);
            for (int j = 0; j < pEntities.numPhysicalTags[i]; ++j)
            {
              int dummy;
              iss >> dummy;
              pEntities.physicalTags[i][j] = dummy;
            }
          }
        }

        /// curve entities
        cEntities.curveTag.resize(numCEntity);
        cEntities.numPhysicalTags.resize(numCEntity);
        cEntities.numBoundingPoints.resize(numCEntity);
        for (int i = 0; i < numCEntity; ++i)
        {
          double tmp = 0.0;
          std::getline(fileStream, line);

          iss.str(line);
          iss >> cEntities.curveTag[i];

          // Skip Min and Max
          for (int j = 0; j < 6; ++j)
          {
            iss >> tmp;
          }
          iss >> cEntities.numPhysicalTags[i];

          // If numPhysicalTags > 0 assign the Tags
          if (cEntities.numPhysicalTags[i] > 0)
          {
            cEntities.physicalTags[i].resize(cEntities.numPhysicalTags[i]);
            int dummy;
            for (int j = 0; j < cEntities.numPhysicalTags[i]; ++j)
            {
              iss >> dummy;
              cEntities.physicalTags[i][j] = dummy;
            }
          }

          // If numBoundingPoints > 0 assign point tags
          iss >> cEntities.numBoundingPoints[i];
          iss.clear();

          if (cEntities.numBoundingPoints[i] > 0)
          {
            cEntities.pointTags[i].resize(cEntities.numBoundingPoints[i]);
            int dummy;
            for (int j = 0; j < cEntities.numBoundingPoints[i]; ++j)
            {
              iss >> dummy;
              cEntities.pointTags[i][j] = dummy;
            }
          }
        }

        /// surface entities
        sEntities.surfaceTag.resize(numSEntity);
        sEntities.numPhysicalTags.resize(numSEntity);
        sEntities.numBoundingCurves.resize(numSEntity);
        for (int i = 0; i < numSEntity; ++i)
        {
          double tmp;
          std::getline(fileStream, line);
          iss.str(line);
          iss >> sEntities.surfaceTag[i];

          // Skip
          for (int j = 0; j < 6; ++j)
          {
            iss >> tmp;
          }
          iss >> sEntities.numPhysicalTags[i];

          sEntities.physicalTags[i].resize(sEntities.numPhysicalTags[i]);
          if (sEntities.numPhysicalTags[i] > 0)
          {
            for (int j = 0; j < sEntities.numPhysicalTags[i]; ++j)
            {
              int dummy;
              iss >> dummy;
              sEntities.physicalTags[i][j] = dummy;
            }
          }

          iss >> sEntities.numBoundingCurves[i];

          sEntities.curveTags[i].resize(sEntities.numBoundingCurves[i]);
          if (sEntities.numBoundingCurves[i] > 0)
          {
            for (int j = 0; j < sEntities.numBoundingCurves[i]; ++j)
            {
              int dummy;
              iss >> dummy;
              sEntities.curveTags[i][j] = dummy;
            }
          }
          iss.clear();
        }

        /// Volume Entities
        vEntities.volumeTag.resize(numVEntity);
        vEntities.numPhysicalTags.resize(numVEntity);
        vEntities.numBoundingSurfaces.resize(numVEntity);
        for (int i = 0; i < numVEntity; ++i)
        {
          double tmp;

          std::getline(fileStream, line);
          iss.str(line);
          iss >> vEntities.volumeTag[i];
          // Skip
          for (int j = 0; j < 6; ++j)
          {
            iss >> tmp;
          }

          iss >> vEntities.numPhysicalTags[i];
          vEntities.physicalTags[i].resize(vEntities.numPhysicalTags[i]);
          if (vEntities.numPhysicalTags[i] > 0)
          {
            for (int j = 0; j < vEntities.numPhysicalTags[i]; ++j)
            {
              int dummy;
              iss >> dummy;
              vEntities.physicalTags[i][j] = dummy;
            }
          }

          iss >> vEntities.numBoundingSurfaces[i];
          vEntities.surfaceTags[i].resize(vEntities.numBoundingSurfaces[i]);

          int dummy;
          for (int j = 0; j < vEntities.numBoundingSurfaces[i]; ++j)
          {
            iss >> dummy;
            vEntities.surfaceTags[i][j] = dummy;
          }

          iss.clear();
        }
      }
      else if (line == "$Nodes")
      {
        int numEntityBlocks, maxNodeTag;
        std::getline(fileStream, line);
        iss.clear();
        iss.str(line);
        iss >> numEntityBlocks >> numNodes >> minNodeTag >> maxNodeTag;

        // Pre-allocate space for all vertices once
        vertices.entityDim.assign(numNodes, 0);
        vertices.entityTag.assign(numNodes, 0);
        vertices.parametric_.assign(numNodes, 0);
        vertices.numNodesInBlock.assign(numNodes, 0);
        vertices.nodeTag.resize(numNodes);
        vertices.x.resize(numNodes);
        vertices.y.resize(numNodes);
        vertices.z.resize(numNodes);

        int count = 0;
        for (int i = 0; i < numEntityBlocks; ++i)
        {
          int blockDim, blockTag, parametric, numNodesInBlock;
          fileStream >> blockDim >> blockTag >> parametric >> numNodesInBlock;

          // Read node tags for this block
          for (int j = 0; j < numNodesInBlock; ++j)
          {
            int nodeTag;
            fileStream >> nodeTag;
            int idx = count + j;
            vertices.nodeTag[idx] = nodeTag;
            vertices.entityDim[idx] = blockDim;
            vertices.entityTag[idx] = blockTag;
            vertices.parametric_[idx] = parametric;
            vertices.numNodesInBlock[idx] = numNodesInBlock;
          }

          // Read the coordinates for this block
          for (int j = 0; j < numNodesInBlock; ++j)
          {
            int idx = count + j;
            fileStream >> vertices.x[idx] >> vertices.y[idx] >> vertices.z[idx];
          }

          count += numNodesInBlock;
        }
        // Consume remaining newline after reading all nodes
        std::getline(fileStream, line);
      }
      else if (line == "$Elements")
      {
        int numEntityBlocks, numElem, minElementTag, maxElementTag;
        std::getline(fileStream, line);
        iss.clear();
        iss.str(line);
        iss >> numEntityBlocks >> numElem >> minElementTag >> maxElementTag;

        // Pre-allocate space for Elements
        elements.entityDim.assign(numElem, 0);
        elements.entityTag.assign(numElem, 0);
        elements.elementType.assign(numElem, 0);
        elements.numElementsInBlock.assign(numElem, 0);
        elements.elementTag.resize(numElem);
        elements.genTag.resize(numElem);

        int count = 0;
        for (int i = 0; i < numEntityBlocks; ++i)
        {
          int blockDim, blockTag, elementType, numElementsInBlock;
          fileStream >> blockDim >> blockTag >> elementType >>
            numElementsInBlock;

          for (int j = 0; j < numElementsInBlock; ++j)
          {
            int idx = count + j;
            elements.entityDim[idx] = blockDim;
            elements.entityTag[idx] = blockTag;
            elements.elementType[idx] = elementType;
            elements.numElementsInBlock[idx] = numElementsInBlock;

            int elementTag;
            fileStream >> elementTag;
            elements.elementTag[idx] = elementTag - minElementTag;

            int nodesPerElement = 0;
            if (elementType == Vertex_) nodesPerElement = 1;
            else if (elementType == Line_)
              nodesPerElement = 2;
            else if (elementType == Line2ndOrder_)
            {
              nodesPerElement = 3;
              isStaggered_ = true;
            }
            else if (elementType == QUAD)
              nodesPerElement = 4;
            else if (elementType == QUAD2ndORDER_)
              nodesPerElement = 9;
            else if (elementType == Hexahedral_)
            {
              nodesPerElement = 8;
              is3D_ = true;
            }
            else if (elementType == HEXA2ndORDER)
            {
              nodesPerElement = 27;
              is3D_ = true;
            }

            elements.genTag[idx].resize(nodesPerElement);
            for (int k = 0; k < nodesPerElement; ++k)
            {
              int nodeTag;
              fileStream >> nodeTag;
              if (elementType == Vertex_)
              {
                elements.genTag[idx][k] = nodeTag - minElementTag;
              }
              else
              {
                elements.genTag[idx][k] = nodeTag - minNodeTag;
              }
            }
          }
          count += numElementsInBlock;
        }
        // Consume remaining newline after reading all elements
        std::getline(fileStream, line);
      }
    }
    fileStream.close();

    // End timing reading the file
    //std::cout << "Reading msh file in " << timer.cumulative_time(0)
    //          << std::endl;
  }


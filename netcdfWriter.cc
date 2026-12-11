#include <netcdfWriter.h>
#include <netcdf.h>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <cstring> //strlen
#include <cassert> //assert

#include "MeshSim.h"
#include "SimParasolidKrnl.h"
#include "SimMessages.h"
#include "SimInfo.h"
#include "SimInfoCodes.h"
#include "SimMeshingInfoCodes.h"

// Error handling macro for NetCDF C API
#define NC_CHECK(e) { \
  int nc_stat = (e); \
  if (nc_stat != NC_NOERR) { \
    std::cerr << "NetCDF Error: " << nc_strerror(nc_stat) << std::endl; \
    return 1; \
  } \
}

int writeMeshSimToNetCDF(pMesh mesh, pGModel model, std::string outputFileName,
                          bool convertKmToMeters,
                          const BoundaryPolygons& boundaryPolygons,
                          bool debug) {
  const double coordScaling = (convertKmToMeters) ? 1000.0 : 1.0;
  // Get mesh dimensions
  const int numExtraDualVertices = boundaryPolygons.cellPositions.size();
  const int numDualVertices = M_numFaces(mesh) + numExtraDualVertices;
  const int numDualCells = M_numVertices(mesh);
  const int dualVertexDegree = 3;

  // Create the NetCDF file
  int ncid;
  NC_CHECK(nc_create(outputFileName.c_str(), NC_CLOBBER, &ncid));

  // Define dimensions
  int nDualVerticesDimID, nDualCellsDimID, dualVertexDegreeDimID;
  NC_CHECK(nc_def_dim(ncid, "nVertices", numDualVertices, &nDualVerticesDimID));
  NC_CHECK(nc_def_dim(ncid, "nCells", numDualCells, &nDualCellsDimID));
  NC_CHECK(nc_def_dim(ncid, "vertexDegree", dualVertexDegree, &dualVertexDegreeDimID));

  // Define variables
  int xDualVertexVarID, yDualVertexVarID, zDualVertexVarID;
  int xDualCellVarID, yDualCellVarID, zDualCellVarID;
  int dualCellsOnDualVertexVarID; //primal elements to primal vertices
  int meshDensityVarID;
  int geomModelIdDualCellVarID, geomModelDimDualCellVarID;
  int geomModelIdDualVertexVarID, geomModelDimDualVertexVarID;

  NC_CHECK(nc_def_var(ncid, "xVertex", NC_DOUBLE, 1, &nDualVerticesDimID, &xDualVertexVarID));
  NC_CHECK(nc_def_var(ncid, "yVertex", NC_DOUBLE, 1, &nDualVerticesDimID, &yDualVertexVarID));
  NC_CHECK(nc_def_var(ncid, "zVertex", NC_DOUBLE, 1, &nDualVerticesDimID, &zDualVertexVarID));

  NC_CHECK(nc_def_var(ncid, "xCell", NC_DOUBLE, 1, &nDualCellsDimID, &xDualCellVarID));
  NC_CHECK(nc_def_var(ncid, "yCell", NC_DOUBLE, 1, &nDualCellsDimID, &yDualCellVarID));
  NC_CHECK(nc_def_var(ncid, "zCell", NC_DOUBLE, 1, &nDualCellsDimID, &zDualCellVarID));

  int dualCellsOnDualVertexDimIDs[2] = {nDualVerticesDimID, dualVertexDegreeDimID};
  NC_CHECK(nc_def_var(ncid, "cellsOnVertex", NC_INT, 2, dualCellsOnDualVertexDimIDs, &dualCellsOnDualVertexVarID));

  NC_CHECK(nc_def_var(ncid, "meshDensity", NC_DOUBLE, 1, &nDualCellsDimID, &meshDensityVarID));

  NC_CHECK(nc_def_var(ncid, "geomModelIdCell", NC_INT, 1, &nDualCellsDimID, &geomModelIdDualCellVarID));
  NC_CHECK(nc_def_var(ncid, "geomModelDimCell", NC_INT, 1, &nDualCellsDimID, &geomModelDimDualCellVarID));
  NC_CHECK(nc_def_var(ncid, "geomModelIdVertex", NC_INT, 1, &nDualVerticesDimID, &geomModelIdDualVertexVarID));
  NC_CHECK(nc_def_var(ncid, "geomModelDimVertex", NC_INT, 1, &nDualVerticesDimID, &geomModelDimDualVertexVarID));

  // Add global attributes
  const char* on_a_sphere_val = "NO"; //only considering planar meshes for landice at the moment
  NC_CHECK(nc_put_att_text(ncid, NC_GLOBAL, "on_a_sphere", strlen(on_a_sphere_val), on_a_sphere_val));
  double sphere_radius_val = 0.0;
  NC_CHECK(nc_put_att_double(ncid, NC_GLOBAL, "sphere_radius", NC_DOUBLE, 1, &sphere_radius_val));

  // End define mode
  NC_CHECK(nc_enddef(ncid));

  // Allocate arrays for vertex data
  std::vector<double> xDualCell(numDualCells);
  std::vector<double> yDualCell(numDualCells);
  std::vector<double> zDualCell(numDualCells, 0.0);  // Set to 0 for planar mesh
  std::vector<int> geomModelIdDualCell(numDualCells);
  std::vector<int> geomModelDimDualCell(numDualCells);

  // Write each vertex's data at the index given by its EN_id rather than at
  // its iteration position, so the coordinates share an index space with
  // cellsOnVertex below, which is built from EN_id.
  //
  // numberUnspecifiedVertices (simModelGen2d.cc) makes EN_id a contiguous
  // 0..numDualCells-1 numbering in which a specified vertex keeps its
  // all_vertices index, so the netcdf comes out in the caller's own cell
  // numbering. The bounds check enforces that rather than trusting it.
  // Note this only holds because M_write, which renumbers every entity by
  // iteration position, runs after this function.
  std::map<int, int> cellIdxByEnId;
  VIter vertices = M_vertexIter(mesh);
  pVertex vertex;
  while ((vertex = VIter_next(vertices))) {
    double xyz[3];
    V_coord(vertex, xyz);

    const int enId = EN_id((pEntity)vertex);
    if (enId < 0 || enId >= numDualCells) {
      std::cerr << "ERROR: mesh vertex has EN_id " << enId
                << " outside [0," << numDualCells << "); cellsOnVertex and "
                   "the cell coordinates cannot share an index space\n";
      VIter_delete(vertices);
      return 1;
    }

    xDualCell[enId] = xyz[0] * coordScaling;
    yDualCell[enId] = xyz[1] * coordScaling;
    zDualCell[enId] = 0.0;  // 2D mesh, z = 0

    // Get geometric classification
    pGEntity gent = EN_whatIn((pEntity)vertex);
    geomModelIdDualCell[enId] = GEN_tag(gent);
    geomModelDimDualCell[enId] = GEN_type(gent);

    cellIdxByEnId[enId] = enId;
  }
  VIter_delete(vertices);

  // write dual cell data
  NC_CHECK(nc_put_var_double(ncid, xDualCellVarID, xDualCell.data()));
  NC_CHECK(nc_put_var_double(ncid, yDualCellVarID, yDualCell.data()));
  NC_CHECK(nc_put_var_double(ncid, zDualCellVarID, zDualCell.data()));
  NC_CHECK(nc_put_var_int(ncid, geomModelIdDualCellVarID, geomModelIdDualCell.data()));
  NC_CHECK(nc_put_var_int(ncid, geomModelDimDualCellVarID, geomModelDimDualCell.data()));

  // jigsaw_to_netcdf sets density to all ones, so will we
  std::vector<double> meshDensity(numDualCells, 1);
  NC_CHECK(nc_put_var_double(ncid, meshDensityVarID, meshDensity.data()));

  // Allocate arrays for cell data
  std::vector<double> xDualVertex(numDualVertices);
  std::vector<double> yDualVertex(numDualVertices);
  std::vector<double> zDualVertex(numDualVertices, 0.0);  // Set to 0 for planar mesh
  std::vector<int> geomModelIdDualVertex(numDualVertices);
  std::vector<int> geomModelDimDualVertex(numDualVertices);
  std::vector<int> dualCellsOnDualVertex(numDualVertices * dualVertexDegree, 0); // 1-based indexing required by mpas

  FIter faces = M_faceIter(mesh);
  pFace face;
  int cellIdx = 0;
  while ((face = FIter_next(faces))) {
    // Calculate cell center
    double center[3] = {0.0, 0.0, 0.0};
    pPList faceVerts = F_vertices(face, 1);
    int numFaceVerts = PList_size(faceVerts);
    assert(numFaceVerts == dualVertexDegree);

    void* iter = 0;
    pVertex fv;
    int downVtxIndex = 0;
    while ((fv = (pVertex)PList_next(faceVerts, &iter))) {
      double xyz[3];
      V_coord(fv, xyz);
      center[0] += xyz[0] * coordScaling;
      center[1] += xyz[1] * coordScaling;
      const int vtxId = EN_id((pEntity)fv);
      dualCellsOnDualVertex[cellIdx * dualVertexDegree + downVtxIndex++] = vtxId + 1; // 1-based indexing
    }
    center[0] /= numFaceVerts;
    center[1] /= numFaceVerts;

    xDualVertex[cellIdx] = center[0];
    yDualVertex[cellIdx] = center[1];
    zDualVertex[cellIdx] = 0.0;  // 2D mesh, z = 0

    // Get geometric classification
    pGEntity gent = EN_whatIn((pEntity)face);
    geomModelIdDualVertex[cellIdx] = GEN_tag(gent);
    geomModelDimDualVertex[cellIdx] = GEN_type(gent);

    // Store mapping
    PList_delete(faceVerts);
    cellIdx++;
  }
  FIter_delete(faces);

  // Append synthetic polygonal-vertex entries for boundary cells whose
  // polygons are not closed by the Simmetrix triangle mesh alone.
  if (debug) {
    std::cerr << "DEBUG writeMeshSimToNetCDF: numExtraDualVertices="
              << numExtraDualVertices << " cellIdxByEnId.size()="
              << cellIdxByEnId.size() << "\n";
  }
  int debugAllNegCount = 0;
  int debugMissingEnIdCount = 0;
  for (int i = 0; i < numExtraDualVertices; i++) {
    xDualVertex[cellIdx] = boundaryPolygons.vtx_x[i] * coordScaling;
    yDualVertex[cellIdx] = boundaryPolygons.vtx_y[i] * coordScaling;
    zDualVertex[cellIdx] = 0.0;
    // Not classified against any model entity; use the containing face's
    // classification convention (dim=2) with id 0, consistent with an
    // interior polygonal vertex that has no more specific classification.
    geomModelIdDualVertex[cellIdx] = 0;
    geomModelDimDualVertex[cellIdx] = 2;

    const auto& allIdxTriple = boundaryPolygons.cellPositions[i];
    bool anyResolved = false;
    for (int k = 0; k < dualVertexDegree; k++) {
      const auto allIdx = allIdxTriple[k];
      int outCellIdx1Based = 0; // 0 = no cell, matches MPAS convention
      if (allIdx >= 0) {
        auto it = cellIdxByEnId.find(allIdx);
        if (it == cellIdxByEnId.end()) {
          debugMissingEnIdCount++;
          if (debug && debugMissingEnIdCount <= 10) {
            std::cerr << "DEBUG entry " << i << " allIdx " << allIdx
                      << " not found in cellIdxByEnId\n";
          }
        } else {
          outCellIdx1Based = it->second + 1;
          anyResolved = true;
        }
      }
      dualCellsOnDualVertex[cellIdx * dualVertexDegree + k] = outCellIdx1Based;
    }
    if (!anyResolved) {
      debugAllNegCount++;
    }
    cellIdx++;
  }
  if (debug) {
    std::cerr << "DEBUG writeMeshSimToNetCDF: entries with zero resolved "
                 "cells=" << debugAllNegCount << " missingEnIdCount="
              << debugMissingEnIdCount << "\n";
  }

  // Write dual vertex data
  NC_CHECK(nc_put_var_double(ncid, xDualVertexVarID, xDualVertex.data()));
  NC_CHECK(nc_put_var_double(ncid, yDualVertexVarID, yDualVertex.data()));
  NC_CHECK(nc_put_var_double(ncid, zDualVertexVarID, zDualVertex.data()));
  NC_CHECK(nc_put_var_int(ncid, geomModelIdDualVertexVarID, geomModelIdDualVertex.data()));
  NC_CHECK(nc_put_var_int(ncid, geomModelDimDualVertexVarID, geomModelDimDualVertex.data()));
  NC_CHECK(nc_put_var_int(ncid, dualCellsOnDualVertexVarID, dualCellsOnDualVertex.data()));

  // Close the NetCDF file
  NC_CHECK(nc_close(ncid));

  std::cout << "Successfully wrote NetCDF file: " << outputFileName << std::endl;
  std::cout << "  Number of vertices: " << numDualVertices << std::endl;
  std::cout << "  Number of cells: " << numDualCells << std::endl;

  return 0;
}

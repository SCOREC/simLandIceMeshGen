// The isPointInContour function is adapted from W. Randolph Franklin's PNPOLY.
// https://wrfranklin.org/Research/Short_Notes/pnpoly.html
//
// Copyright (c) 1970-2003, Wm. Randolph Franklin
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// 1. Redistributions of source code must retain the above copyright notice,
//    this list of conditions and the following disclaimers.
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimers in the documentation
//    and/or other materials provided with the distribution.
// 3. The name of W. Randolph Franklin may not be used to endorse or promote
//    products derived from this Software without specific prior written
//    permission.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

#include "modelGen2d.h"
#include "Quadtree.h"
#include <map>
#include <set>
#include <Omega_h_file.hpp>

void PointClassification::writeToOsh(std::string filename) {
    std::ofstream file(filename);
    assert(file.is_open());

    assert(id.size()==dim.size());
    const auto n = id.size();
    Omega_h::HostWrite<Omega_h::LO> classId(n);
    Omega_h::HostWrite<Omega_h::LO> classDim(n);

    for(int i=0; i<n; i++) {
      classId[i] = id.at(i);
      classDim[i] = dim.at(i);
    }

    auto classId_d = Omega_h::read(classId.write());
    auto classDim_d = Omega_h::read(classDim.write());

    const int compressed = 0;
    //the following is from src/Omega_h_file.cpp write(...)
    unsigned char const magic[2] = {0xa1, 0x1a};
    file.write(reinterpret_cast<const char*>(magic), sizeof(magic));
    bool needs_swapping = !Omega_h::is_little_endian_cpu();
    Omega_h::binary::write_value(file, compressed, needs_swapping);
    Omega_h::binary::write_array(file, classId_d, compressed, needs_swapping);
    Omega_h::binary::write_array(file, classDim_d, compressed, needs_swapping);

    file.close();
}

namespace TC {
void normalize(double x, double y, double& nx, double& ny) {
    double magnitude = std::fabs(x) + std::fabs(y); // taxicab "magnitude"
    if (magnitude == 0) {
        nx = ny = 0;
    } else {
        nx = x / magnitude;
        ny = y / magnitude;
    }
}

// Taxicab angle from positive x-axis (counterclockwise)
// Mapping taxicab unit directions to "angles" in 0 to 4 range
double angle(double x, double y) {
    if (x >= 0 && y >= 0)
        return y / (x + y); // First quadrant
    else if (x < 0 && y >= 0)
        return 1 + (-x) / ((-x) + y); // Second
    else if (x < 0 && y < 0)
        return 2 + (-y) / ((-x) + (-y)); // Third
    else
        return 3 + x / (x + (-y)); // Fourth
}

// Compute taxicab angle between two vectors
double angleBetween(double x1, double y1, double x2, double y2) {
    double nx1, ny1, nx2, ny2;
    TC::normalize(x1, y1, nx1, ny1);
    TC::normalize(x2, y2, nx2, ny2);
    double angle1 = TC::angle(nx1, ny1);
    double angle2 = TC::angle(nx2, ny2);
    double diff = std::abs(angle1 - angle2);
    if (diff > 4.0)
        diff = 8.0 - diff; // Ensure smallest angular distance
    return diff;
}

double radiansTo(double rad) {
    const double x = std::cos(rad);
    const double y = std::sin(rad);
    return TC::angle(x, y);
}

double degreesTo(double deg) {
    const double rad = deg * (M_PI / 180);
    return TC::radiansTo(rad);
}

} //end namespace TC

typedef std::array<double, 2> Vec2d;

double crossProduct2d(const Vec2d& ab, const Vec2d& cd) {
  //a*d - c*b
  return ab[0]*cd[1]-cd[0]*ab[1];
}

//return the vector from a to b
Vec2d getVector(GeomInfo& geom, int a, int b) {
  return {geom.vtx_x[b]-geom.vtx_x[a],
          geom.vtx_y[b]-geom.vtx_y[a]};
}

//Magnitude of the change in direction at point 'i', in degrees.  Zero is
//straight ahead and 180 is a complete reversal.  Unlike the taxicab angle used
//for topology discovery this is a true euclidean angle, so it is comparable
//across contours with differing point spacing.  The ends of an open arc have
//no turn, so zero is returned for them.
double turnAngleDegrees(GeomInfo& geom, int i) {
  const int prev = geom.getPrevPtIdx(i);
  const int next = geom.getNextPtIdx(i);
  if(prev == -1 || next == -1) {
    return 0;
  }
  const auto in = getVector(geom, prev, i);
  const auto out = getVector(geom, i, next);
  const double cross = crossProduct2d(in, out);
  const double dot = in[0]*out[0] + in[1]*out[1];
  return std::abs(std::atan2(cross, dot)) * (180/M_PI);
}

int getMinYPoint(GeomInfo& geom) {
  double minY = std::numeric_limits<double>::max();
  double minX = std::numeric_limits<double>::max();
  int minIdx = -1;
  for(int i=geom.firstContourPt; i<geom.vtx_y.size(); i++) {
    const auto x = geom.vtx_x[i];
    const auto y = geom.vtx_y[i];
    if( y < minY ) {
      minY = y;
      minX = x;
      minIdx = i;
    } else if ( y == minY ) {
      if ( x < minX ) {
        minX = x;
        minIdx = i;
      }
    }
  };
  assert(minIdx != -1);
  return minIdx;
}

bool isPositiveOrientation(GeomInfo& geom) {
  //determine if the curve has positive orientation if a region R is on the left
  //when traveling around the outside of R
  //from http://www.faqs.org/faqs/graphics/algorithms-faq/ and related stack
  //overflow discussion (https://stackoverflow.com/a/1180256)
  //Find the point with smallest y (and largest x if there are ties). Let the
  //point be A and the previous point in the list be B and the next point in
  //the list be C. Now compute the sign of the cross product of AB and AC.
  const int minYpt = getMinYPoint(geom);
  int prevPt = geom.getPrevPtIdx(minYpt);
  int nextPt = geom.getNextPtIdx(minYpt);
  const auto ab = getVector(geom, minYpt, prevPt);
  const auto ac = getVector(geom, minYpt, nextPt);
  double cp = crossProduct2d(ab,ac);
  return (cp < 0);
}

std::tuple<std::string, int> readKeyValue(std::ifstream &in,
                                          bool debug = true) {
  std::string key, value;
  std::getline(in, key, '=');
  std::getline(in, value);
  if (debug)
    std::cout << "line: " << key << " " << value << std::endl;
  const int val = std::stoi(value);
  return {key, val};
}

void skipLine(std::ifstream &in, bool debug = true) {
  std::string line;
  std::getline(in, line);
  if (debug)
    std::cout << "skip line: " << line << std::endl;
}

PlaneBounds getBoundingPlane(GeomInfo &geom) {
  auto minX = std::min_element(geom.vtx_x.begin(), geom.vtx_x.end());
  auto maxX = std::max_element(geom.vtx_x.begin(), geom.vtx_x.end());
  auto minY = std::min_element(geom.vtx_y.begin(), geom.vtx_y.end());
  auto maxY = std::max_element(geom.vtx_y.begin(), geom.vtx_y.end());
  assert(minX != geom.vtx_x.end());
  assert(maxX != geom.vtx_x.end());
  assert(minY != geom.vtx_y.end());
  assert(maxY != geom.vtx_y.end());
  return {*minX, *maxX, *minY, *maxY};
}

bool isPointInContour(const GeomInfo& contour, double testx, double testy) {
  int c = 0;
  const int nvert = contour.numVtx;
  for (int i = 0, j = nvert-1; i < nvert; j = i++) {
    if (((contour.vtx_y[i] > testy) != (contour.vtx_y[j] > testy)) &&
        (testx < (contour.vtx_x[j] - contour.vtx_x[i]) *
                 (testy - contour.vtx_y[i]) /
                 (contour.vtx_y[j] - contour.vtx_y[i]) + contour.vtx_x[i]))
      c = !c;
  }
  return c;
}

ModelFeatures splitIntoInnerAndOuter(GeomInfo& geom) {
  //if the fourth edge's second point is the same
  //as the first edge's first point then we have
  //a bbox defined by four points
  if( geom.edges[0][0] == geom.edges[3][1] ) {
    GeomInfo outer;
    //move the points and edges that define the bbox
    //to its own GeomInfo
    outer.numVtx = 4;
    outer.numEdges = 4;
    for(int i=0; i<4; i++)  {
      outer.verts.push_back(i);
      outer.vtx_x.push_back(geom.vtx_x[i]);
      outer.vtx_y.push_back(geom.vtx_y[i]);
      outer.edges.push_back({geom.edges[i][0], geom.edges[i][1]});
    }
    //shift back the remaining points
    for(int i=0, j=4; j<geom.numVtx; i++, j++) {
      geom.verts[i] = i;
      geom.vtx_x[i] = geom.vtx_x[j];
      geom.vtx_y[i] = geom.vtx_y[j];
      geom.edges[i][0] = geom.edges[j][0] - 4;
      geom.edges[i][1] = geom.edges[j][1] - 4;
    }
    geom.numVtx-=4;
    geom.numEdges-=4;
    geom.vtx_x.resize(geom.numVtx);
    geom.vtx_y.resize(geom.numVtx);
    geom.verts.resize(geom.numVtx);
    geom.edges.resize(geom.numEdges);
    return {geom, outer};
  }
  //else we have a single contour; the inner contour
  //will be empty and the outer contour will define
  //the domain boundary
  GeomInfo inner;
  inner.numVtx = 0;
  inner.numEdges = 0;
  return {inner,geom};
}

std::array<double, 3> readPoint(std::ifstream &in, bool debug = true) {
  std::array<double, 3> pt;
  std::string value;
  std::getline(in, value, ';');
  pt[0] = std::stoi(value);
  std::getline(in, value, ';');
  pt[1] = std::stoi(value);
  std::getline(in, value);
  pt[2] = std::stoi(value);
  return pt;
}

std::array<int, 2> readEdge(std::ifstream &in, bool debug = true) {
  std::array<int, 2> edge;
  std::string value;
  std::getline(in, value, ';');
  edge[0] = std::stoi(value);
  std::getline(in, value, ';');
  edge[1] = std::stoi(value);
  // not using the id of the edge
  std::getline(in, value);
  return edge;
}

/*
Removed getline in the following functions to use for VTK files because of
better whitespace handling
*/
std::array<double, 3> readPointVtk(std::ifstream &in, bool debug = true) {
  std::array<double, 3> pt;
  in >> pt[0] >> pt[1] >> pt[2];
  return pt;
}

std::array<int, 2> readEdgeVtk(std::ifstream &in, bool debug = true) {
  int numPoints;
  in >> numPoints;
  assert(numPoints == 2);

  std::array<int, 2> edge;
  in >> edge[0] >> edge[1];

  return edge;
}

std::array<int, 3> readTriangleVtk(std::ifstream &in, bool debug = true) {
  int numPoints;
  in >> numPoints;
  assert(numPoints == 3);

  std::array<int, 3> tri;
  in >> tri[0] >> tri[1] >> tri[2];

  return tri;
}

// Reads the explicit polygonal-vertex entries written by compass'
// writePolygonVerticesToVtk: a VTK POLYDATA file with POINTS (one per
// entry) and a POINT_DATA/SCALARS "boundaryCellLocalIndices" (3
// components per point) giving each entry's (up to 3) owning cells as
// all_vertices indices, -1 where missing/not applicable.
BoundaryPolygons readBoundaryPolygonsVtk(std::string fname, bool debug) {
  std::ifstream vtkFile(fname);
  if (!vtkFile.is_open()) {
    fprintf(stderr, "failed to open VTK boundary polygons file %s\n",
            fname.c_str());
    exit(EXIT_FAILURE);
  }

  BoundaryPolygons bndPolys;

  // Version
  skipLine(vtkFile, debug);
  // Title
  skipLine(vtkFile, debug);
  // Format of VTK
  std::string format;
  vtkFile >> format;
  assert(format == "ASCII");
  skipLine(vtkFile, debug);

  // Dataset Type
  std::string keyword, datasetType;
  vtkFile >> keyword >> datasetType;
  assert(keyword == "DATASET");
  assert(datasetType == "POLYDATA");

  // Read points
  int numPoints;
  std::string dataType;
  vtkFile >> keyword >> numPoints >> dataType;
  assert(keyword == "POINTS");

  bndPolys.vtx_x.reserve(numPoints);
  bndPolys.vtx_y.reserve(numPoints);
  for (int i = 0; i < numPoints; i++) {
    auto pt = readPointVtk(vtkFile, debug);
    bndPolys.vtx_x.push_back(pt[0]);
    bndPolys.vtx_y.push_back(pt[1]);
  }

  // Read POINT_DATA / SCALARS boundaryCellLocalIndices (3 components/point)
  vtkFile >> keyword;
  assert(keyword == "POINT_DATA");
  int numPointData;
  vtkFile >> numPointData;
  assert(numPointData == numPoints);
  std::string scalarsKeyword, fieldName, pdDataType, numComponents;
  vtkFile >> scalarsKeyword >> fieldName >> pdDataType >> numComponents;
  assert(scalarsKeyword == "SCALARS");
  assert(fieldName == "boundaryCellLocalIndices");
  assert(std::stoi(numComponents) == 3);
  std::string lookupKeyword, lookupName;
  vtkFile >> lookupKeyword >> lookupName;
  assert(lookupKeyword == "LOOKUP_TABLE");

  bndPolys.cellPositions.reserve(numPoints);
  for (int i = 0; i < numPoints; i++) {
    std::array<int, 3> triple;
    vtkFile >> triple[0] >> triple[1] >> triple[2];
    bndPolys.cellPositions.push_back(triple);
  }

  return bndPolys;
}

ModelFeatures readVtkGeom(std::string fname, bool expectBoundaryTriangles, bool debug, bool expectOpen) {
  std::ifstream vtkFile(fname);
  if (!vtkFile.is_open()) {
    fprintf(stderr, "failed to open VTK geom file %s\n", fname.c_str());
    exit(EXIT_FAILURE);
  }

  GeomInfo geom;

  // Version
  skipLine(vtkFile, debug);
  // Title
  skipLine(vtkFile, debug);
  // Format of VTK
  std::string format;
  vtkFile >> format;
  // Check for ASCII for now
  assert(format == "ASCII");
  // Skip to next line
  skipLine(vtkFile, debug);

  // Dataset Type
  std::string keyword, datasetType;
  vtkFile >> keyword >> datasetType;
  assert(keyword == "DATASET");
  // Check for Polydata for now
  assert(datasetType == "POLYDATA");

  // Read points
  int numPoints;
  std::string dataType;
  vtkFile >> keyword >> numPoints >> dataType;
  assert(keyword == "POINTS");

  std::vector<double> all_vertices_x, all_vertices_y;
  all_vertices_x.reserve(numPoints);
  all_vertices_y.reserve(numPoints);

  // point coordinates
  for (int i = 0; i < numPoints; i++) {
    auto pt = readPointVtk(vtkFile, debug);
    all_vertices_x.push_back(pt[0]);
    all_vertices_y.push_back(pt[1]);
    if (debug)
      std::cout << "pt " << all_vertices_x[i] << ", " << all_vertices_y[i] << std::endl;
  }

  // Read lines or polygons
  vtkFile >> keyword;
  assert(keyword == "LINES" || keyword == "POLYGONS");
  const bool hasPolygons = (keyword == "POLYGONS");
  if (hasPolygons != expectBoundaryTriangles) {
    fprintf(stderr, "ERROR: VTK geom file %s %s a POLYGONS section but the "
                     "'boundary-triangles' contour flag was %sset\n",
            fname.c_str(), hasPolygons ? "has" : "does not have",
            expectBoundaryTriangles ? "" : "not ");
    exit(EXIT_FAILURE);
  }
  if (hasPolygons && expectOpen) {
    fprintf(stderr, "ERROR: VTK geom file %s: the 'open' contour flag is not "
                     "supported with 'boundary-triangles'\n", fname.c_str());
    exit(EXIT_FAILURE);
  }

  int numCells;
  vtkFile >> numCells;
  int totalIndexCount;
  vtkFile >> totalIndexCount;

  if (!hasPolygons) {
    geom.numVtx = numPoints;
    geom.vtx_x = all_vertices_x;
    geom.vtx_y = all_vertices_y;
    geom.verts.reserve(geom.numVtx);
    for (int i = 0; i < geom.numVtx; i++) {
      geom.verts.push_back(i);
    }

    geom.numEdges = numCells;
    geom.edges.reserve(geom.numEdges);

    // edge indices
    for (int i = 0; i < geom.numEdges; i++) {
      geom.edges.push_back(readEdgeVtk(vtkFile, debug));
      if (debug)
        std::cout << "edge " << geom.edges[i][0] << ", " << geom.edges[i][1]
                  << std::endl;
    }
  } else {
    geom.all_vertices_x = all_vertices_x;
    geom.all_vertices_y = all_vertices_y;
    geom.triangles.reserve(numCells);
    for (int i = 0; i < numCells; i++) {
      geom.triangles.push_back(readTriangleVtk(vtkFile, debug));
    }
  }

  // Read vertex IDs from POINT_DATA / SCALARS section
  // For LINES input this is optional application-vertex-id data.
  // For POLYGONS input this is required: it gives the 0-based position of
  // each boundary vertex in the CW/CCW traversal around the boundary, with
  // -1 marking interior (non-boundary) points.
  std::string nextKeyword;
  const auto havePointData = (vtkFile >> nextKeyword) && nextKeyword == "POINT_DATA";
  assert(!hasPolygons || havePointData);
  if (havePointData) {
    int numPointData;
    vtkFile >> numPointData;
    assert(numPointData == numPoints);
    std::string scalarsKeyword, fieldName, dataType, dataSize;
    vtkFile >> scalarsKeyword >> fieldName >> dataType >> dataSize;
    assert(scalarsKeyword == "SCALARS");
    std::string lookupKeyword, lookupName;
    vtkFile >> lookupKeyword >> lookupName;
    assert(lookupKeyword == "LOOKUP_TABLE");
    std::vector<int> pointData(numPoints);
    for (int i = 0; i < numPoints; i++) {
      vtkFile >> pointData[i];
      if (debug)
        std::cout << "vtx " << i << " id " << pointData[i] << std::endl;
    }
    if (hasPolygons) {
      geom.boundaryOrder = pointData;
    } else {
      geom.vtxIds = pointData;
    }
  }

  if (hasPolygons) {
    // build the boundary contour from vertex order values (>=0), connecting
    // consecutive order positions and wrapping around to close the loop
    const auto& boundaryOrder = geom.boundaryOrder;
    int numBoundaryPts = 0;
    for (int i = 0; i < numPoints; i++) {
      if (boundaryOrder[i] >= 0) {
        numBoundaryPts++;
      }
    }
    assert(numBoundaryPts > 0);

    geom.numVtx = numBoundaryPts;
    geom.vtx_x.resize(numBoundaryPts);
    geom.vtx_y.resize(numBoundaryPts);
    geom.verts.reserve(numBoundaryPts);
    for (int i = 0; i < numBoundaryPts; i++) {
      geom.verts.push_back(i);
    }
    for (int i = 0; i < numPoints; i++) {
      const auto order = boundaryOrder[i];
      if (order >= 0) {
        assert(order < numBoundaryPts);
        geom.vtx_x[order] = all_vertices_x[i];
        geom.vtx_y[order] = all_vertices_y[i];
      }
    }

    geom.numEdges = numBoundaryPts;
    geom.edges.reserve(geom.numEdges);
    for (int i = 0; i < numBoundaryPts; i++) {
      const auto vtxA = i;
      const auto vtxB = (i + 1) % numBoundaryPts;
      geom.edges.push_back({vtxA, vtxB});
      if (debug)
        std::cout << "edge " << vtxA << ", " << vtxB << std::endl;
    }
  }

  if (!hasPolygons) {
    //a loop has one line per point, an open arc has one fewer
    const bool isOpenConnectivity = (geom.numEdges == geom.numVtx - 1);
    if (isOpenConnectivity != expectOpen) {
      fprintf(stderr, "ERROR: VTK geom file %s has %d points and %d lines, "
                       "which is %s contour, but the 'open' contour flag was "
                       "%sset\n",
              fname.c_str(), geom.numVtx, geom.numEdges,
              isOpenConnectivity ? "an open" : "not an open",
              expectOpen ? "" : "not ");
      exit(EXIT_FAILURE);
    }
  }
  if (expectOpen) {
    //an arc is never a bounding box plus inner contour, so it is not split
    geom.isOpen = true;
    return {GeomInfo(), geom};
  }

  auto features = splitIntoInnerAndOuter(geom);
  if (features.inner.numVtx > 0) {
    //assert that the inner contour is strictly inside the outer contour
    //note, this check requires that
    // - each contour doesn't self-intersect and
    // - that the two contours don't intersect each other.
    //THESE PROPERTIES ARE NOT CHECKED
    assert(isPointInContour(features.outer, features.inner.vtx_x[0], features.inner.vtx_y[0]));
  }
  return features;
}

ModelFeatures readJigGeom(std::string fname, bool debug) {
  std::ifstream mshFile(fname);
  if (!mshFile.is_open()) {
    fprintf(stderr, "failed to open jigsaw geom file %s\n", fname.c_str());
    exit(EXIT_FAILURE);
  }

  GeomInfo geom;

  // header - skip
  skipLine(mshFile, debug);
  // MSHID - skip
  skipLine(mshFile, debug);
  // NDIMS
  {
    auto [key, value] = readKeyValue(mshFile, debug);
    if (debug)
      std::cout << "key: " << key << " val: " << value << std::endl;
    assert(value == 2);
  }
  // POINT
  {
    auto [key, value] = readKeyValue(mshFile, debug);
    if (debug)
      std::cout << "key: " << key << " val: " << value << std::endl;
    geom.numVtx = value;
  }
  geom.verts.reserve(geom.numVtx);
  geom.vtx_x.reserve(geom.numVtx);
  geom.vtx_y.reserve(geom.numVtx);
  // point coordinates
  for (int i = 0; i < geom.numVtx; i++) {
    auto pt = readPoint(mshFile, debug);
    geom.verts.push_back(i);
    geom.vtx_x.push_back(pt[0]);
    geom.vtx_y.push_back(pt[1]);
    if (debug)
      std::cout << "pt " << geom.vtx_x[i] << ", " << geom.vtx_y[i] << std::endl;
  }
  // EDGE
  {
    auto [key, value] = readKeyValue(mshFile, debug);
    if (debug)
      std::cout << "key: " << key << " val: " << value << std::endl;
    geom.numEdges = value;
  }
  geom.edges.reserve(geom.numEdges);
  // edge indices
  for (int i = 0; i < geom.numEdges; i++) {
    geom.edges.push_back(readEdge(mshFile, debug));
    if (debug)
      std::cout << "edge " << geom.edges[i][0] << ", " << geom.edges[i][1]
                << std::endl;
  }
  mshFile.close();

  return splitIntoInnerAndOuter(geom);
}

double getLengthSquared(double ax, double ay, double bx, double by) {
  double xDelta = std::abs(ax - bx);
  double yDelta = std::abs(ay - by);
  double length = xDelta * xDelta + yDelta * yDelta;
  return length;
}

bool isPtCoincident(double ax, double ay, double bx, double by,
                    double tolSquared) {
  const double lengthSquared = getLengthSquared(ax, ay, bx, by);
  return (lengthSquared < tolSquared);
}

bool checkVertexUse(GeomInfo &geom, bool debug = false) {
  std::map<int, int> vtxCounter;
  //FIXME the following requires vertices with a continuous numbering
  for (int i = 0; i < geom.numVtx; i++)
    vtxCounter[geom.verts[i]] = 0;
  for (auto e : geom.edges) {
    vtxCounter[e[0]]++;
    vtxCounter[e[1]]++;
  }
  bool isOk = true;
  for (auto p : vtxCounter) {
    //the two ends of an open arc bound one edge each
    const bool isArcEnd = geom.isOpen &&
      (p.first == geom.verts.front() || p.first == geom.verts.back());
    const int expectedUses = isArcEnd ? 1 : 2;
    if (p.second != expectedUses) {
      std::cout << "vtx " << p.first << " uses " << p.second << "\n";
      isOk = false;
    }
  }
  return isOk;
}

void convertMetersToKm(GeomInfo &geom) {
  std::transform(geom.vtx_x.cbegin(), geom.vtx_x.cend(), geom.vtx_x.begin(), [](double v) { return v * 0.001; });
  std::transform(geom.vtx_y.cbegin(), geom.vtx_y.cend(), geom.vtx_y.begin(), [](double v) { return v * 0.001; });
  std::transform(geom.all_vertices_x.cbegin(), geom.all_vertices_x.cend(), geom.all_vertices_x.begin(), [](double v) { return v * 0.001; });
  std::transform(geom.all_vertices_y.cbegin(), geom.all_vertices_y.cend(), geom.all_vertices_y.begin(), [](double v) { return v * 0.001; });
  auto &bndPolys = geom.boundaryPolygons;
  std::transform(bndPolys.vtx_x.cbegin(), bndPolys.vtx_x.cend(), bndPolys.vtx_x.begin(), [](double v) { return v * 0.001; });
  std::transform(bndPolys.vtx_y.cbegin(), bndPolys.vtx_y.cend(), bndPolys.vtx_y.begin(), [](double v) { return v * 0.001; });
}

quadtree::Box<double> makeBoxAroundPt(double x, double y, double pad) {
  const double left = x-pad;
  const double bottom = y-pad; //see https://github.com/pvigier/Quadtree/issues/10#issuecomment-3058271986
  const double width = pad*2;
  const double height = pad*2;
  return {left, bottom, width, height};
}

//bounding box of the segment [(x0,y0),(x1,y1)] grown by 'pad' on all sides
quadtree::Box<double> makeBoxAroundSegment(double x0, double y0,
                                           double x1, double y1, double pad) {
  const double left = std::min(x0,x1)-pad;
  const double bottom = std::min(y0,y1)-pad; //'bottom' is the min y corner, see makeBoxAroundPt
  const double width = std::abs(x1-x0)+(pad*2);
  const double height = std::abs(y1-y0)+(pad*2);
  return {left, bottom, width, height};
}

//squared distance from point (px,py) to the segment [(x0,y0),(x1,y1)]
double distanceSquaredPtToSegment(double px, double py,
                                  double x0, double y0, double x1, double y1) {
  const double dx = x1-x0;
  const double dy = y1-y0;
  const double lenSquared = dx*dx + dy*dy;
  double t = 0; //parametric position of the closest point on the segment
  if(lenSquared > 0) {
    t = ((px-x0)*dx + (py-y0)*dy) / lenSquared;
    t = std::max(0.0, std::min(1.0, t)); //clamp to the segment
  }
  const double cx = px - (x0 + t*dx);
  const double cy = py - (y0 + t*dy);
  return cx*cx + cy*cy;
}

//number of contour edges between two points, taking the shorter way around the
//closed loop of 'numPts' points; an open arc has only one way between them
int numPtsBetween(int a, int b, int numPts, bool isOpen) {
  assert(numPts > 0);
  const int diff = std::abs(a-b);
  return isOpen ? diff : std::min(diff, numPts-diff);
}

//find pairs of points that are not consecutative, but are within some length
//tolerance of each other - mark these points as model vertices to help prevent
//intersecting bsplines
std::multimap<int,int> findNarrowChannels(GeomInfo& geom, double coincidentVtxToleranceSquared, bool debug=false, std::string debugPrefix="") {
  assert(geom.numVtx >= 0);

  //use a quadtree
  struct Node
  {
    quadtree::Box<double> box;
    int id; //index of the contour edge the box bounds
  };
  auto getBox = [](Node* node)
  {
    return node->box;
  };
  //As the bbox is defined by the limits of the contour (geom)
  // then, we need to pad the bbox to support contour points
  // that form an axis aligned rectangle.
  //Since the contour points are enclosed by a bbox that is
  // 'padding' wide and tall, then we need to pad the bbox by
  // 2*padding on each side.
  auto bbox = getBoundingPlane(geom);
  double padding = std::sqrt(coincidentVtxToleranceSquared)/2;
  auto domain = quadtree::Box<double>(bbox.minX-(2*padding),
                                      bbox.minY-(2*padding),
                                      bbox.maxX-bbox.minX+(4*padding),
                                      bbox.maxY-bbox.minY+(4*padding));
  auto quadtree = quadtree::Quadtree<Node*, decltype(getBox), std::equal_to<Node*>, double>(domain, getBox);

  //The quadtree holds a box per contour edge (edge 'i' runs from point 'i' to
  // the next point in the loop).  Testing a point against the *segments* of the
  // opposing side of a channel - instead of against the opposing points - is
  // needed because the points bounding a narrow channel are often staggered:
  // the sides can be well within the tolerance of each other while the nearest
  // pair of points along them is many times the tolerance apart.
  //An open arc has no edge from its last point back to its first.
  const int numSegments = geom.isOpen ? geom.numVtx-1 : geom.numVtx;
  std::vector<Node> nodes;
  nodes.reserve(numSegments);
  for(int i = 0; i < numSegments; i++) {
    const int next = geom.getNextPtIdx(i);
    auto box = makeBoxAroundSegment(geom.vtx_x.at(i),geom.vtx_y.at(i),
                                    geom.vtx_x.at(next),geom.vtx_y.at(next),
                                    padding);
    nodes.push_back({box,i});
  }
  for(auto& node : nodes) {
    quadtree.add(&node);
  }

  //a point may be within the tolerance of multiple non-consecutative points
  // (common in narrow channels), so a multimap is used to retain every pair -
  // dropping one would leave its points fit with a bspline that can cross the
  // channel
  std::multimap<int,int> longPairs;
  //pairs are keyed on the smaller index; track them to avoid inserting the
  // same pair twice (once from each end of the segment)
  std::set<std::pair<int,int>> seen;
  for(int pt = 0; pt < geom.numVtx; pt++) {
    const double px = geom.vtx_x.at(pt);
    const double py = geom.vtx_y.at(pt);
    //the box overlap is only a cull - it is an over-estimate that admits
    // candidates further than the tolerance from the segment itself
    auto candidates = quadtree.query(makeBoxAroundPt(px,py,padding));
    for(auto& candidate : candidates) {
      const int edgeStart = candidate->id;
      const int edgeEnd = geom.getNextPtIdx(edgeStart);
      //Skip segments the point is adjacent to along the contour - they are
      // trivially within the tolerance and are not a channel.  Neighbors must
      // be skipped (not just the two segments the point bounds) because the
      // contour is sampled at a spacing near the tolerance, so a point is
      // routinely within the tolerance of the next segment but one even along
      // a straight boundary.
      if(numPtsBetween(pt, edgeStart, geom.numVtx, geom.isOpen) <= 1 ||
         numPtsBetween(pt, edgeEnd, geom.numVtx, geom.isOpen) <= 1) {
        continue;
      }
      const double distSquared =
        distanceSquaredPtToSegment(px,py,
                                   geom.vtx_x.at(edgeStart),geom.vtx_y.at(edgeStart),
                                   geom.vtx_x.at(edgeEnd),geom.vtx_y.at(edgeEnd));
      if(distSquared > coincidentVtxToleranceSquared) {
        continue;
      }
      //mark the point against both ends of the segment so the whole segment is
      // forced linear - the neighbor check above guarantees both ends are more
      // than one edge away from the point
      for(const int other : {edgeStart, edgeEnd}) {
        const auto pair = std::make_pair(std::min(pt,other), std::max(pt,other));
        if(seen.insert(pair).second) {
          longPairs.insert(pair);
        }
      }
    }
  }
  if(debug) {
    std::cout << debugPrefix << "number of narrow channel point pairs within "
      << std::sqrt(coincidentVtxToleranceSquared) << "km found: " << longPairs.size() << '\n';
    std::ofstream out(debugPrefix+"narrowChannelPairs.csv");
    out << "id, pt0_id, pt0_x, pt0_y, pt1_id, pt1_x, pt1_y, ptsBetween, dist\n";
    int i=0;
    for(auto& [a,b] : longPairs) {
      const double dist = std::sqrt(getLengthSquared(geom.vtx_x.at(a),geom.vtx_y.at(a),
                                                     geom.vtx_x.at(b),geom.vtx_y.at(b)));
      out << i++ << ", "
        << a << ", " << geom.vtx_x.at(a) << ", " << geom.vtx_y.at(a) << ", "
        << b << ", " << geom.vtx_x.at(b) << ", " << geom.vtx_y.at(b) << ", "
        << numPtsBetween(a,b,geom.numVtx,geom.isOpen) << ", " << dist << "\n";
    }
  }
  return longPairs;
}

GeomInfo cleanGeom(GeomInfo &dirty, double coincidentVtxToleranceSquared,
                      bool debug) {
  if(dirty.numVtx == 0) {
    return dirty;
  }
  if(dirty.hasBoundaryTriangles()) {
    //a boundary-triangle contour is already clean
    return dirty;
  }
  assert(checkVertexUse(dirty));
  if(dirty.isOpen) {
    // an open arc is a chain of edges that does not close
    assert(dirty.numEdges == dirty.numVtx - 1);
  } else {
    // trying to check the the dirty geom has a chain of edges
    assert(dirty.numEdges == dirty.numVtx);
    // the edges form a loop
    assert(dirty.edges.at(0)[0] == dirty.edges.back()[1]);
  }

  int numPtsRemoved = 0;
  GeomInfo clean;
  clean.isOpen = dirty.isOpen;
  clean.vtx_x.reserve(dirty.numVtx);
  clean.vtx_y.reserve(dirty.numVtx);
  // Look for vertices that are nearly coincident
  clean.vtx_x.push_back(dirty.vtx_x[0]);
  clean.vtx_y.push_back(dirty.vtx_y[0]);
  for (int i = 1; i < dirty.numVtx; i++) {
    auto close =
        isPtCoincident(dirty.vtx_x[i - 1], dirty.vtx_y[i - 1], dirty.vtx_x[i],
                       dirty.vtx_y[i], coincidentVtxToleranceSquared);
    if (!close) {
      clean.vtx_x.push_back(dirty.vtx_x[i]);
      clean.vtx_y.push_back(dirty.vtx_y[i]);
    } else if (dirty.isOpen && i == dirty.numVtx - 1) {
      // keep the end of an open arc and drop the point before it instead
      if (clean.vtx_x.size() < 2) {
        std::cerr << "ERROR: open arc collapses to a single point after "
                     "merging coincident points... exiting\n";
        exit(EXIT_FAILURE);
      }
      numPtsRemoved++;
      clean.vtx_x.back() = dirty.vtx_x[i];
      clean.vtx_y.back() = dirty.vtx_y[i];
    } else {
      numPtsRemoved++;
      if (debug) {
        std::cout << "coincident pt " << i - 1 << " (" << dirty.vtx_x[i - 1]
                  << ", " << dirty.vtx_y[i - 1] << ") " << i << " ("
                  << dirty.vtx_x[i] << ", " << dirty.vtx_y[i] << ")\n";
      }
    }
  }
  clean.numVtx = clean.vtx_x.size();
  if(debug)
    std::cout << "removed " << numPtsRemoved << " coincident points\n";

  // loops have an equal number of verts and edges, open arcs have one
  // fewer edge
  clean.edges.reserve(dirty.numVtx);
  for (int i = 0; i < clean.numVtx - 1; i++)
    clean.edges.push_back({i, i + 1});
  if (!clean.isOpen)
    clean.edges.push_back({clean.numVtx - 1, 0}); // close the loop

  clean.numEdges = clean.edges.size();
  assert(clean.numEdges == (clean.isOpen ? clean.numVtx - 1 : clean.numVtx));

  return clean;
}

void makeOrientationPositive(GeomInfo& geom, bool debug) {
  if(geom.numVtx == 0) return;
  if(geom.isOpen) return; //orientation does not apply to an open arc
  if( !isPositiveOrientation(geom) ) {
    if(debug)
      std::cerr << "orientation is not positive... reversing\n";
    geom.reverseContourPoints();
  }
}

OnCurve::OnCurve(double onCurveAngleTol, bool isDebug) :
  deg_angle_lower(onCurveAngleTol),
  deg_angle_upper(-onCurveAngleTol),
  tc_angle_lower(TC::degreesTo(deg_angle_lower)),
  tc_angle_upper(TC::degreesTo(deg_angle_upper)),
  debug(isDebug)
{
  if(debug) {
    std::cout << "OnCurve deg_angle_lower " << deg_angle_lower <<
      " tc_angle_lower " << tc_angle_lower << "\n";
    std::cout << "OnCurve deg_angle_upper " << deg_angle_upper <<
      " tc_angle_upper " << tc_angle_upper << "\n";
  }
}

//similar to scorec/tomms @ 2f97d13 (simapis-mod branch)
int OnCurve::operator()(double tc_m1, double tc, double tc_p1) {
  if ((tc_m1>tc_angle_lower) && (tc_m1<tc_angle_upper) &&
      (tc   >tc_angle_lower) && (tc   <tc_angle_upper) &&
      (tc_p1>tc_angle_lower) && (tc_p1<tc_angle_upper)) {
    return 1;
  } else {
    return 0;
  }
}



void writeToCSV(std::string fname, GeomInfo& geom,
    std::vector<double>& angle,
    std::vector<int>& isPointOnCurve,
    std::vector<int>& isMdlVtx) {
  std::ofstream csv(fname);
  assert(csv.is_open());
  csv << "x,y,z,isOnCurve,angle,isMdlVtx\n";
  for (int j = 0;j < isPointOnCurve.size(); j++) {
    csv << geom.vtx_x.at(j) << ", " << geom.vtx_y.at(j) << ", " << 0
      << ", " << isPointOnCurve.at(j) << ", " << angle.at(j)
      << ", " << isMdlVtx.at(j) << "\n";
  }
  csv.close();
}

int findFirstPt(std::vector<int>& prop, const int offset, const int match) {
  auto it = std::find(prop.begin()+offset, prop.end(), match);
  if( it == prop.end()) {
    return -1;
  } else {
    return it - prop.begin();
  }
}

/**
 * \brief determine where model vertices and smooth curves are along the contours
 * \param geom (in) provides coordinates of input points on the contour
 * \param coincidentPtTolSquared (in) tolerance in distance units (e.g., km for landice) for determining
 *        if consecutive points along the contour should be considered as coincident, the value
 *        is assumed to be squared
 * \param angleTol (in) tolerance in degrees for determining if a model vertex
 *        should be placed at a point
 * \param onCurveAngleTol (in) tolerance in degrees for determining if points along the
 *        contour should be considered as along a smooth curve - see onCurve(...) for
 *        details
 * \param debug (in) true to enable debug outputs
 * \return two vectors whose length is equal to the number of points in geom
 *         isPointOnCurve = 1: point is on a smooth curve - see onCurve(...) for details, 0: otherwise
 *         isMdlVtx = 1: point bounds two edges which have a narrow angle (> angleTol or < -angleTol) between them
 */
std::tuple<std::vector<int>,std::vector<int>>
discoverTopology(GeomInfo& geom, double coincidentPtTolSquared, double angleTol, double onCurveAngleTol, bool debug, std::string debugPrefix) {
  if(geom.numVtx <= 0) { // no internal contour
    return {std::vector<int>(), std::vector<int>()};
  }
  const double deg_angle_lower = angleTol;
  const double deg_angle_upper = -deg_angle_lower;
  const double tc_angle_lower = TC::degreesTo(deg_angle_lower);
  const double tc_angle_upper = TC::degreesTo(deg_angle_upper);
  if(debug) {
    std::cout << "tc(30) " << TC::degreesTo(30) << "\n";
    std::cout << "tc(60) " << TC::degreesTo(60) << "\n";
    std::cout << "tc(90) " << TC::degreesTo(90) << "\n";
    std::cout << "tc(120) " << TC::degreesTo(120) << "\n";
    std::cout << "tc(150) " << TC::degreesTo(150) << "\n";
    std::cout << "tc(180) " << TC::degreesTo(180) << "\n";
    std::cout << "tc(270) " << TC::degreesTo(270) << "\n";
    std::cout << "tc(-120) " << TC::degreesTo(-120) << "\n";
    std::cout << "deg_angle_lower " << deg_angle_lower <<
                 " tc_angle_lower " << tc_angle_lower << "\n";
    std::cout << "deg_angle_upper " << deg_angle_upper <<
                 " tc_angle_upper " << tc_angle_upper << "\n";
    std::cout << "numPts " << geom.numVtx-geom.firstContourPt << " lastPt " << geom.numVtx << "\n";
  }

  std::vector<double> angle;
  std::vector<int> isMdlVtx;
  std::vector<int> isPointOnCurve; //1: along a curve, 0: otherwise
  angle.reserve(geom.numVtx);
  isMdlVtx.reserve(geom.numVtx);
  isPointOnCurve.reserve(geom.numVtx);
  //hack: add data for the first four boundary verts so 'createEdges' indexing
  //matches the GeomInfo struct indexing
  for(int i=0; i<geom.firstContourPt; i++){
    angle.push_back(TC::degreesTo(90)); //hack - 90deg corners
    isMdlVtx.push_back(1); //hack - all model verts
    isPointOnCurve.push_back(0); //hack - not on curve
  }

  //compute angle and determine if each pt is a model vertex
  for(int i=geom.firstContourPt; i<geom.numVtx; i++) {
    const int m1 = geom.getPrevPtIdx(i);
    const int p1 = geom.getNextPtIdx(i);
    if(m1 == -1 || p1 == -1) {
      //the ends of an open arc are always model vertices
      angle.push_back(TC::degreesTo(180)); //straight - there is no corner
      isMdlVtx.push_back(1);
      continue;
    }
    const double norm_prev_x = geom.vtx_x.at(m1) - geom.vtx_x.at(i);
    const double norm_prev_y = geom.vtx_y.at(m1) - geom.vtx_y.at(i);
    const double norm_next_x = geom.vtx_x.at(p1) - geom.vtx_x.at(i);
    const double norm_next_y = geom.vtx_y.at(p1) - geom.vtx_y.at(i);
    const double tc_angle = TC::angleBetween(norm_prev_x, norm_prev_y, norm_next_x, norm_next_y);
    angle.push_back(tc_angle);
    isMdlVtx.push_back(tc_angle < tc_angle_lower || tc_angle > tc_angle_upper);
  }

  //mark points that are on smooth curves
  OnCurve onCurve(onCurveAngleTol);
  const double smoothAngle = (onCurve.getLowerTolTC()+onCurve.getUpperTolTC())/2;
  for (int j = geom.firstContourPt;j < geom.numVtx; ++j) {
    const int m1 = geom.getPrevPtIdx(j);
    const int p1 = geom.getNextPtIdx(j);
    if(m1 == -1 || p1 == -1) {
      isPointOnCurve.push_back(0); //the end of an open arc is not on a curve
      continue;
    }
    const double tc_m1 = isMdlVtx.at(m1) ? smoothAngle : angle.at(m1); //ignore the point if it is a model vtx
    const double tc = angle.at(j);
    const double tc_p1 = isMdlVtx.at(p1) ? smoothAngle : angle.at(p1); //ignore the point if it is a model vtx
    const auto on = onCurve(tc_m1, tc, tc_p1);
    isPointOnCurve.push_back(on);
  }

  if(debug) {
    writeToCSV(debugPrefix+"init.csv", geom, angle, isPointOnCurve, isMdlVtx);
  }

  //mark pairs of points that are within a tolerance of each other as not on
  //smooth curves to force a linear spline through them
  auto narrowPtPairs = findNarrowChannels(geom, coincidentPtTolSquared, debug, debugPrefix);
  for(auto& [a,b] : narrowPtPairs) {
    isPointOnCurve.at(a) = 0;
    isPointOnCurve.at(b) = 0;
  }

  if(debug) {
    writeToCSV(debugPrefix+"narrowChannels.csv", geom, angle, isPointOnCurve, isMdlVtx);
  }

  //Force the points on either side of a sharp reversal (a spike or the tip of a
  //narrow fjord) to be linear.  A cubic spline through such a reversal
  //overshoots outside of it and can cross the opposing side, producing a model
  //that cannot be meshed.  The reversal itself is already a model vertex; it is
  //the curves running into it that have to be straightened.
  const double reversalTurnTol = 120; //degrees
  //A neighbor lying on a straight run has no curvature to overshoot with, so
  //leave it alone - straightening it would only introduce a model vertex in the
  //middle of a line.  This keeps the rule off of reversals that are an artifact
  //of the contour closing back on itself, e.g. the free ends of an open arm.
  const double straightTurnTol = 1; //degrees
  int numReversalPts = 0;
  for(int i=geom.firstContourPt; i<geom.numVtx; i++) {
    if(turnAngleDegrees(geom, i) <= reversalTurnTol) {
      continue;
    }
    numReversalPts++;
    for(const int nbor : {geom.getPrevPtIdx(i), geom.getNextPtIdx(i)}) {
      if(isMdlVtx.at(nbor) || turnAngleDegrees(geom, nbor) <= straightTurnTol) {
        continue;
      }
      isPointOnCurve.at(nbor) = 0;
    }
  }
  if(debug) {
    std::cout << debugPrefix << "number of sharp reversals (turn > "
      << reversalTurnTol << " deg): " << numReversalPts << "\n";
    writeToCSV(debugPrefix+"sharpReversals.csv", geom, angle, isPointOnCurve, isMdlVtx);
  }

  //eliminate curve segments (consecutive points) that don't have at least four points
  const int isOnCurve = 1;
  int firstPtOnCurve = findFirstPt(isPointOnCurve, geom.firstContourPt, isOnCurve);
  if(firstPtOnCurve != -1) { // at least one point marked as on a curve
    int startingCurvePtIdx = firstPtOnCurve;
    std::vector<int> ptsOnCurve;
    ptsOnCurve.push_back(startingCurvePtIdx);
    int ptsVisited = 0; //don't count the first vertex until we close the loop
    int ptIdx = geom.getNextPtIdx(startingCurvePtIdx);
    int maxSegment = 0;
    int minSegment = std::numeric_limits<int>::max();
    //An open arc stops at its last point instead of wrapping.  Its last point
    //is never on a curve, so the final segment is checked when it is visited.
    while(ptIdx != -1 && ptsVisited < isPointOnCurve.size()-geom.firstContourPt) {
      if (isPointOnCurve.at(ptIdx) == 1) {
        ptsOnCurve.push_back(ptIdx);
      } else {
        if(ptsOnCurve.size() > 0) {
          if(ptsOnCurve.size() > maxSegment) {
            maxSegment = ptsOnCurve.size();
          }
          if(ptsOnCurve.size() < minSegment) {
            minSegment = ptsOnCurve.size();
          }
          if(ptsOnCurve.size() < 4) { //segment is too short
            for(int i=0; i<ptsOnCurve.size(); i++) {
              const auto pt = ptsOnCurve.at(i);
              isPointOnCurve.at(pt) = 0; //mark as linear
            }
          }
          ptsOnCurve.clear();
        }
      }
      ptsVisited++;
      ptIdx = geom.getNextPtIdx(ptIdx);
    }
    if(debug) {
      std::cout << "onCurve minSegment " << minSegment << " maxSegment " << maxSegment << std::endl;
    }
  }

  //if the last point on a curve does not have a model vertex then add one
  std::vector<int> isMdlVtxMod(isMdlVtx);
  for (int j = geom.firstContourPt;j < geom.numVtx; ++j) {
    const int m1 = geom.getPrevPtIdx(j);
    if(m1 == -1) {
      continue; //the start of an open arc is already a model vertex
    }
    if( isPointOnCurve.at(m1) == 0 && isPointOnCurve.at(j) == 1 && isMdlVtx.at(m1) != 1) {
      isMdlVtxMod.at(j) = 1;
    }
  }

  if(debug) {
    writeToCSV(debugPrefix+"rmvSegmentsAddVerts.csv", geom, angle, isPointOnCurve, isMdlVtxMod);
  }
  return {isPointOnCurve,isMdlVtxMod};
}

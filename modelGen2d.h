#ifndef MODELGEN2D_H
#define MODELGEN2D_H

#include <algorithm> //[min|max]element
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <limits> //std::numeric_limits
#include <map>
#include <string>
#include <tuple>
#include <vector>
#include <functional> //std::function
#include <math.h>

#include "splineInterpolation.h"

struct PointClassification {
  std::vector<int> dim;
  std::vector<int> id;
  std::vector<int> splineIdx;
  void writeToOsh(std::string filename);
  PointClassification(int n) : dim(n), id(n), splineIdx(n) {}
};


// Explicit polygonal-vertex entries needed to close boundary cells'
// polygons (MPAS cellsOnVertex rows) that Simmetrix's triangle mesh alone
// will not reproduce -- e.g. a polygonal vertex with a missing (boundary)
// cell, or one whose 3 owning cells don't form one of the preserved
// boundary triangles. These are not part of the Simmetrix mesh
// geometry/topology at all -- they are only carried through so
// writeMeshSimToNetCDF can append them as extra polygonal-vertex entries
// (xVertex/yVertex/cellsOnVertex) in the output NetCDF.
struct BoundaryPolygons {
  std::vector<double> vtx_x;
  std::vector<double> vtx_y;
  // cellPositions[i] gives the all_vertices index (the same "all_vertices"
  // index space GeomInfo::all_vertices_x/y and MS_specifyVertex's tag `i`
  // use) of each of entry i's (up to 3) owning cells, or -1 where a cell
  // is missing (boundary edge). Unlike boundary traversal position, this
  // covers any real cell -- boundary-loop or interior -- since it is not
  // reordered by GeomInfo::reverseContourPoints (which only reverses the
  // boundary contour points, not all_vertices).
  std::vector<std::array<int, 3>> cellPositions;
  bool empty() const { return cellPositions.empty(); }
};

//FIXME - make this a class
struct GeomInfo {
  int numVtx = 0;
  int numEdges = 0;
  std::vector<double> vtx_x;
  std::vector<double> vtx_y;
  std::vector<int> vtxIds; //application indexing for vertices, used to map data
                           //back to the application
  std::vector<int> verts; //indexing used by the edges vector
  using Triangle = std::array<int,3>;
  std::vector<std::array<int, 2>> edges;
  std::vector<Triangle> triangles;
  std::vector<double> all_vertices_x; //all mesh points (boundary+interior),
  std::vector<double> all_vertices_y; //in the file's original order; triangles
                                       //index into these arrays
  std::vector<int> boundaryOrder; //0-based position of each all_vertices
                                   //point in the CW/CCW boundary traversal,
                                   //-1 for interior (non-boundary) points
  BoundaryPolygons boundaryPolygons; //explicit polygons for boundary cells
                                      //that Simmetrix's triangle fan alone
                                      //cannot close; empty if not supplied
  static const int firstContourPt = 0; //FIXME - remove this
  bool isOpen = false; //true: the points form an open arc, there is no edge
                       //from the last point back to the first
  bool hasBoundaryTriangles() const {
    return !triangles.empty();
  }
  void addVtx(int id, double x, double y) {
    numVtx++;
    verts.push_back(id);
    vtx_x.push_back(x);
    vtx_y.push_back(y);
  }
  void addEdge(int vtxA, int vtxB) {
    numEdges++;
    edges.push_back({vtxA,vtxB});
  }
  //returns -1 past either end of an open arc
  int getPrevPtIdx(int i) {
    if(i == firstContourPt) {
      return isOpen ? -1 : vtx_x.size()-1;
    } else {
      return i-1;
    }
  }
  int getNextPtIdx(int i) {
    if(i == vtx_x.size()-1) {
      return isOpen ? -1 : firstContourPt;
    } else {
      return i+1;
    }
  }
  void reverseContourPoints() {
    std::reverse(vtx_x.begin()+firstContourPt, vtx_x.end());
    std::reverse(vtx_y.begin()+firstContourPt, vtx_y.end());
    edges.clear(); //indices become invalid
    if (hasBoundaryTriangles()) {
      assert(firstContourPt == 0); //related to FIXME above
      //keep boundaryOrder consistent
      for (auto& order : boundaryOrder) {
        if (order >= 0) {
          order = numVtx - 1 - order;
        }
      }
      //boundaryPolygons.cellPositions reference all_vertices indices,
      //which are not reordered above (only the boundary contour points
      //vtx_x/vtx_y are), so no remapping is needed here.
    }
  }
};

struct ModelFeatures {
  GeomInfo inner;
  GeomInfo outer;
};

BoundaryPolygons readBoundaryPolygonsVtk(std::string fname, bool debug = false);

struct PlaneBounds {
  double minX;
  double maxX;
  double minY;
  double maxY;
};

PlaneBounds getBoundingPlane(GeomInfo &geom);


namespace Omega_h {
  class Library; //fwd declare
};
GeomInfo readOmegahGeom(Omega_h::Library& lib, std::string fname, bool debug = false);
// W. R. Franklin, "PNPOLY - Point Inclusion in Polygon Test"
// https://wrfranklin.org/Research/Short_Notes/pnpoly.html
// M. Shimrat, "Algorithm 112: Position of point relative to polygon,"
// Communications of the ACM, 5(8):434, 1962.
bool isPointInContour(const GeomInfo& contour, double testx, double testy);
//'expectOpen' = true: the file's LINES must form an open arc (n points, n-1
//lines), which is returned as the outer contour with isOpen set
ModelFeatures readVtkGeom(std::string fname, bool expectBoundaryTriangles = false, bool debug = false, bool expectOpen = false);
ModelFeatures readJigGeom(std::string fname, bool debug = false);

double getLengthSquared(double ax, double ay, double bx, double by);
bool isPtCoincident(double ax, double ay, double bx, double by,
                    double tolSquared = 1);

int findFirstPt(std::vector<int>& prop, const int offset, const int match);

void convertMetersToKm(GeomInfo &geom);
GeomInfo cleanGeom(GeomInfo &dirty, double coincidentVtxToleranceSquared,
                      bool debug = false);
void makeOrientationPositive(GeomInfo& geom, bool debug=false);

//'debugPrefix' is prepended to the names of the files written when 'debug' is
//set; pass a distinct prefix per contour so concurrent calls don't overwrite
//each other's output
std::tuple<std::vector<int>,std::vector<int>>
discoverTopology(GeomInfo& geom, double coincidentPtTolSquared, double angleTol, double onCurveAngleTol, bool debug = false, std::string debugPrefix = "");

class OnCurve {
  public:
  OnCurve(double onCurveAngleTol, bool isDebug=false);
  //similar to scorec/tomms @ 2f97d13 (simapis-mod branch)
  int operator()(double tc_m1, double tc, double tc_p1);
  double getLowerTolTC() const { return tc_angle_lower; }
  double getUpperTolTC() const { return tc_angle_upper; }
  private:
  const double deg_angle_lower;
  const double deg_angle_upper;
  const double tc_angle_lower;
  const double tc_angle_upper;
  const bool debug;
};

#endif

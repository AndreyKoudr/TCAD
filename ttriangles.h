/**
BSD 2-Clause License

Copyright (c) 2020, Andrey Kudryavtsev (andrewkoudr@hotmail.com)
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#pragma once

#include "tpoint.h"
#include "tmisc.h"
#include "tpoints.h"
#include "ttransform.h"
#include "tplane.h"
#include "tjacobipoly.h"
#include "tdata.h"
// used to speedup triangle/triangle intersections by spacial partitioning
#include "obackground.h"

#include "strings.h"

#include <assert.h>
#include <vector>
#include <array>
#include <set>
#include <unordered_set>
#include <map>
#include <string>
#include <algorithm>
#include <fstream>

#include <thread>
#include <mutex>

#define NOMINMAX
#include "windows.h"

// output all debug info
//#define DEBUG_TRIS

#ifdef NDEBUG
  #undef DEBUG_TRIS
#endif

/** Save curve as points. */
extern bool savePointsIgesD(std::vector<tcad::TPoint<double>> &curve, 
  const std::string &filename, int splinedegree, int minpoints);

namespace tcad {

extern bool print; 

extern std::mutex cmutex;


/**
  Class TTriangles - a collection of triangles
  --------------------------------------------

  Simple templated class to keep a surface as a set of 3D triangles represented by node coordinates <I>coords</I>
and connectivity array <I>corners</I> (3 coordinate indices for every triangle (face)). So, the
three coordinates for an i-th triangle can be extracted as

  coord0 = coords[corners[i * 3]];
  coord1 = coords[corners[i * 3 + 1]];
  coord2 = coords[corners[i * 3 + 2]];

  There is a massive infrastructure to handle face topology like getCornerTris() (find all triangles around
corner), getEdgeTris() (find all triangles around an edge) etc. There are two functions to define
if a triangulation is manifold() or solid(). buildConnectivityArray() excludes node duplicates and renumbers
corners accordingly. Tolerance there is very important. intersectByPlane() cuts triangles and reconstructs
the intersection line. getBoundary() makes a boundary as an ordered closed set of points.
  
  Triangles can be loaded and saved from/into STL files. No checks about node numeration :
it is supposed that face normal is defined by counter-clockwise numeration of nodes when
looking from the normal sharp end (see faceNormal()).

  When loading, duplicate nodes are excluded with a tolerance and face corners renumbered.
The tolerance specified in loadSTL() is important, it must be large enough - it is
used in exclusion of duplicate coordinates. If tolerance too large, degenerated triangles 
may appear; if too small - duplicate nodes may not be all excluded.

  STL files in the binary form may contain multiple parts by simply glueing multiple STL files
together; there is a provision in the code for that; not well tested though. Binary STL
files contain floats in only 4-byte format.

  In text STL files the code selects proper number of digits in text representation for
templated float and double classes.

*/

/** To compare edges. */
bool edgeComp(const std::pair<LINT,LINT> &a, const std::pair<LINT,LINT> &b);

/** Edges equal? */
bool edgesEqual(const std::pair<LINT,LINT> &a, const std::pair<LINT,LINT> &b, bool *reversed = nullptr);

/** Comparison function for this edges. */
class EdgeCompare {
public:
  bool operator()(const std::pair<LINT,LINT> &a, const std::pair<LINT,LINT> &b) const
  {
    std::pair<LINT,LINT> aa = a;
    std::pair<LINT,LINT> bb = b;

    if (aa.second < aa.first)
    {
      LINT temp = aa.first; aa.first = aa.second; aa.second = temp;
    }

    if (bb.second < bb.first)
    {
      LINT temp = bb.first; bb.first = bb.second; bb.second = temp;
    }

    if (aa.first < bb.first)
    {
      return true;
    } else if (aa.first > bb.first)
    {
      return false;
    } else
    {
      if (aa.second < bb.second)
      {
        return true;
      } else if (aa.second > bb.second)
      {
        return false;
      } else
      {
        return false;
      }
    }
  }
};

/** Does edge contains this tri? */
bool edgeContainsTri(std::pair<LINT,LINT> edge, LINT tri, std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> &edgeTris,
  LINT &othertri);

/** Find intersection by tri number among not busy edges. */
int findIntersectionByTri(LINT tri, std::vector<std::pair<LINT,LINT>> &iedges, std::vector<bool> &ibusy, 
  std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> &edgeTris, LINT &othertri);

/** Find free hanging edge among not busy. */
bool findFreeEdge(std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> &edgeTris,
  std::set<std::pair<LINT,LINT>,EdgeCompare> &busy, std::pair<LINT,LINT> &startedge);

/** Cut triangle by triangle. tri and other being corner coordinates. */
template <class T> int intersectTriangleByTriangle(std::array<TPoint<T>,3> &tri,
  std::array<TPoint<T>,3> &other, bool bodyleft, // body to the left, part to the right is thrown off
  std::vector<TPoint<T>> &intrs, T tolerance, T parmtolerance = PARM_TOLERANCE)
{
  std::pair<TPoint<T>,TPoint<T>> edges[3];
  std::pair<TPoint<T>,TPoint<T>> oedges[3];
  edges[0] = std::pair<TPoint<T>,TPoint<T>>(tri[0],tri[1]);
  edges[1] = std::pair<TPoint<T>,TPoint<T>>(tri[1],tri[2]);
  edges[2] = std::pair<TPoint<T>,TPoint<T>>(tri[2],tri[0]);
  oedges[0] = std::pair<TPoint<T>,TPoint<T>>(other[0],other[1]);
  oedges[1] = std::pair<TPoint<T>,TPoint<T>>(other[1],other[2]);
  oedges[2] = std::pair<TPoint<T>,TPoint<T>>(other[2],other[0]);

//  // to track coplanar case
//  TPoint<T> normal = +((tri[1] - tri[0]) ^ (tri[2] - tri[1]));
//  TPoint<T> onormal = +((other[1] - other[0]) ^ (other[2] - other[1]));
//
//  // angle between triangles in degrees
//  T angdeg = (normal < onormal) * PCI;
//
//if (std::abs(angdeg) < 2.0 || std::abs(angdeg - 180.0) < 2.0)
//debugString(std::string("ang = ") + to_string(angdeg,14));

//!!! remove
//bool found0 = false;
//bool found1 = false;
//for (int i = 0; i < 3; i++)
//{
//  if (!(tri[i] - TPoint<T>(0.475,0.0,0.35)) < 0.00001)
//  {
//    found0 = true;
//  }
//  if (!(other[i] - TPoint<T>(0.475,0.0,0.35)) < 0.000001)
//  {
//    found1 = true;
//  }
//}
//
//if (found0 && found1)
//{
//  int aggaga = 0;
//}

  intrs.clear();

  // tri edges with other triangle
  for (int k = 0; k < 3; k++)
  {
    T U = 0.0;
    TPoint<T> intersection;
    // tolerance not used inside
    if (segTriIntersect(edges[k].first,edges[k].second,other,U,intersection,parmtolerance))
    {
      intrs.push_back(intersection);
    }
  }

  // other edges with tri
  for (int k = 0; k < 3; k++)
  {
    T U = 0.0;
    TPoint<T> intersection;
    // tolerance not used inside
    if (segTriIntersect(oedges[k].first,oedges[k].second,tri,U,intersection,parmtolerance))
    {
      intrs.push_back(intersection);
    }
  }

  // remove duplicates
  removeDuplicates(intrs,true,tolerance); // true is correct here

  // we need two points, exclude "less rounded"
  //!!!!!!!  DO NOT DO excludeClosestNumbers<T>(intrs,tolerance,2);

  //!!!!!! important : set correct orientation of intersection curve : part to the right is
  // thrown off
  if (intrs.size() == 2)
  {
    TPoint<T> normal = (tri[1] - tri[0]) ^ (tri[2] - tri[1]);
    TPoint<T> onormal = (other[1] - other[0]) ^ (other[2] - other[1]);
    TPoint<T> d = intrs[1] - intrs[0];
    TPoint<T> cross = d ^ normal;

    bool codirected = cross > onormal;

    if (bodyleft)
    {
      if (!codirected)
      {
        std::reverse(intrs.begin(),intrs.end());
      }
    } else
    {
      if (codirected)
      {
        std::reverse(intrs.begin(),intrs.end());
      }
    }
  }

  return int(intrs.size());
}

template <class T> class TTriangles {
public:
                              
  // node coordinates
  std::vector<TPoint<T>> coords;
                              
  // corner indices into vectors, 3 per face (triangle)
  std::vector<LINT> corners;
                              
  // replacement after exclusion of node duplicates
  std::vector<LINT> replacement;

  // auxiliary data on UV surface coordinates of every triangle
  // node if created from a surface 
  std::vector<std::array<TPoint<T>,3>> UVcorners;
      
  /** Constructor. */
  TTriangles() = default;

  /** Constructor. */
  TTriangles(const TTriangles &copy) 
  {
    coords = copy.coords;
    corners = copy.corners;
    UVcorners = copy.UVcorners;
    replacement = copy.replacement;
  }

  /** Constructor from triples of points. */
  TTriangles(std::vector<std::array<TPoint<T>,3>> &triangles, T tolerance = PARM_TOLERANCE) 
  {
    for (int i = 0; i < int(triangles.size()); i++)
    {
      addTri(triangles[i][0],triangles[i][1],triangles[i][2],tolerance);
    }

    buildConnectivityArray(tolerance);
  }

  /** Assignment. */
  TTriangles &operator=(const TTriangles &copy)
  {
    coords = copy.coords;
    corners = copy.corners;
    UVcorners = copy.UVcorners;
    replacement = copy.replacement;

    return *this;
  }
                              
  /** Destructor. */
  ~TTriangles() = default;

  /** Number of triangles (faces) */
  inline LINT numFaces() const;

  /** Clear all, save memory. */
  void clear();

  /** Add flat triangle of three corners like that from STL file; call coords.reserve()
    before adding.
    NB to avoid checks (much faster), set tolerance to zero.
    angledegtolerance is set to throw off sliver tris. */
  bool addTri(TPoint<T> v0, TPoint<T> v1, TPoint<T> v2, T tolerance, T angletolerancedeg = T(0.0), 
    T sliverdeg = T(0.0), bool revert = false);

  /** Add other triangles, no checks. */
  void addTriangles(TTriangles<T> &tris);

  /** Build connectivity array (with unique corners) by exclusion of
    duplicate coords and renumbering node indices (corners).
    a "false" return means that tolerance was too high but was fixed
    by removing tris with duplicate nodes. */
  bool buildConnectivityArray(const T tolerance, std::vector<LINT> *preplacement = nullptr, bool fixsliver = true);

  /** Build connectivity array (with unique corners) by exclusion of duplicate coords 
    and renumbering node indices (corners) and reshuffe and cutting array of node data. */
  template <typename TI> bool buildConnectivityArray(const T tolerance, std::vector<TI>& coorddata)
  {
    if (numFaces() == 0)
      return false;

    assert(coords.size() > 0);
    assert(corners.size() > 0);
    assert(coorddata.size() == coords.size());
                              // make two passes
    for (int j = 0; j < 2; j++)
    {
                              // exclude duplicate nodes
      std::vector<LINT> replacement;
      if (!removeDupNodes(coords,replacement,tolerance))
        return false;
                              // renumber all indices
      for (size_t i = 0; i < corners.size(); i++)
      {
        corners[i] = replacement[corners[i]];
      }

      // this is very important, do not remove
      auto coorddata1 = coorddata;

      for (size_t i = 0; i < replacement.size(); i++)
      {
        coorddata[replacement[i]] = coorddata1[i];
      }
    }

    coorddata.resize(coords.size());

    return true;
  }

  /** Node duplicates excluded? */
  bool duplicatesExcluded()
  {
    return (coords.size() < corners.size());
  }

  /** Get min/max of node coordinates. */
  std::pair<TPoint<T>,TPoint<T>> minmax();

  /** Get size. */
  T maxSize();

  /** Get triangles around every corner. */
  void getCornerTris(std::vector<std::vector<LINT>> &cornerTris);

  /** Get average corner normals (normalised). The function generates and contains 
    inside big cornerTris which are discarded after use. */
  void getCornerNormals(std::vector<TPoint<T>> &normals);

  /** Find neighbour tris in specified number of layers 
    around tris already in triNumbers list (must not be empty). */
  void getTriNeighbours(const int numLayersAround, 
    const std::vector<std::vector<LINT>> &cornerTris, std::set<LINT> &triNumbers);

  /** Get edges and triangles on sides. */
  void getEdgeTris(std::map<std::pair<LINT,LINT>, std::vector<LINT>,EdgeCompare> &edgeTris);

  /** Get unique corners around a node */
  void getCornersAround(std::vector<std::set<LINT>> &cornersAround);

  /** Face pierced by segment. */
  bool segIntersect(const TPoint<T> &point0, const TPoint<T> &point1, const int tri,
    T &U, TPoint<T> &intersection, const T tolerance, const T parmtolerance = PARM_TOLERANCE);

  /** Get tri normal normalised. */
  TPoint<T> faceNormal(LINT faceNo) const;

  /** Get tri centre. */
  TPoint<T> faceCentre(LINT faceNo, T *R = nullptr) const;

  /** Flip face normal. */
  void flipNormal(LINT faceNo);

  /** Flip all normals. */
  void flipNormals();

  /** Get tri area. */
  T faceArea(LINT faceNo) const;

  /** Area of all tris. */
  T area() const;
                               
  /** Centre of all tris. */
  TPoint<T> centre() const;

  /** Get tri size as max of sides. */
  T faceMaxSize(LINT faceNo) const;

  /** Get tri size as min of sides. */
  T faceMinSize(LINT faceNo) const;

  /** Get tri corners. */
  inline std::array<TPoint<T>,3> threeCorners(LINT faceNo) const;

  /** Get tri corners. */
  inline std::array<int,3> threeCornerNumbers(LINT faceNo) const;

  /** Get face min/max. */
  void faceMinMax(LINT faceNo, TPoint<T> &min, TPoint<T> &max) const;

  /** Make face box. */
  void faceBox(LINT faceNo, std::array<TPoint<T>,8> &box) const;

  /** Make all face boxes. */
  void makeFaceBoxes(std::vector<std::array<TPoint<T>,8>> &boxes) const;

  /** Apply Laplace smooth to nodes; coef = 0 - old nodes;
    0.5 - mean; 1.0 - pure Laplace (dangerous, may produce degenarate
    tris). */
  void smoothLaplace(const T coef);

  /** Load tris from STL file, exclude duplicate nodes with
    tolerance and renumber corners, throw off sliver tris. */
  bool loadSTL(const std::string filename, std::string &partname, bool &binary, T &tolerance, 
    T angledegtolerance = T(0.0), T sliverdegtolerance = T(0.0));

  /** Save as STL file. */
  bool saveSTL(const std::string filename, const std::string partname, bool binary) const;

  /** Save triangles into OBJ file. */
  bool saveOBJ(const std::string filename, const std::string partname) const;

  /** Save a face as STL file. */
  bool saveFaceSTL(int faceNo, const std::string filename, const std::string partname, bool binary) const;

  /** Save box as STL. */
  bool saveBoxSTL(std::array<TPoint<T>,8> &box, const std::string filename, 
    const std::string partname, bool binary) const;

  /** Save boxes as STL. */
  bool saveBoxesSTL(std::vector<std::array<TPoint<T>,8>> &boxes, const std::string filename, 
    const std::string partname, bool binary) const;

  /** Generate points from triangle surfaces. pointsPerTri - 
    number of points per traingle (approximate). Points may be duplicate. */
  bool generatePoints(int pointsPerTri, bool excludeDuplicates, T tolerance, 
    std::vector<TPoint<T>> &points);

  /** Generate points from triangle surfaces. pointsPerTri - 
    number of points per traingle (approximate). Points may be duplicate. */
  bool generatePointsByRefine(T fraction, bool excludeDuplicates, T tolerance, 
    std::vector<TPoint<T>> &points);

  /** Get free boundary edges with triangle multiplicity 1. */
  void getBoundaryEdges(T tolerance, std::vector<std::pair<LINT,LINT>> &edges);

  /** Edges to unique nodes. */
  void edgesToNodes(std::vector<std::pair<LINT,LINT>> &edges, std::set<LINT> &nodes);

  /** Manifold? - no edges with more than 2 neighbour triangles, just 1 or 2? */
  bool manifold(T tolerance, std::vector<std::pair<LINT,LINT>> &badedges,
    std::vector<std::pair<LINT,LINT>> *boundaryedges = nullptr);

  /** Solid? - all edges with 2 neighbour triangles. */
  bool solid(T tolerance, std::vector<std::pair<LINT,LINT>> &badedges,
    std::vector<std::pair<LINT,LINT>> *boundaryedges = nullptr);

  /** Remove edges from coords. */
  int removeBadEdges(std::vector<std::pair<LINT,LINT>> &badedges,
    std::vector<std::pair<LINT,LINT>> &boundaryedges);

  /** Safe tolerance calculated om min edge size to be used on removeDuplicates().
    It MUST be called BEFORE removeDuplicates() and buildConnectivityArray(). */
  T minEdge();

  /** Max edge length. */
  T maxEdge();

  /** Make NACA0012 airfoil X[-0.5..0.5], Z[-span * 0.5, +span * 0.5]
    numX - #intervals along chord X, numZ - along span. */
  bool makeNACA0012(LINT numX, LINT numZ, T span, int fitdegree = 4);

  /** Make triangles from a (twisted) quad between 4 corners. */
  void makeQuad(TPoint<T> corners[4], LINT numU, LINT numV);

  /** Transform all triangles. */
  void makeTransform(TTransform<T> &transform);

  /** Get closest point on triangle. NOT WORKING, FIXED, always returns CLOSEST_UNKNOWN, 
    it uses closestPointOnTriangle() instead. */
  enum {
    CLOSEST_EDGE01, // closest point is on edge 01
    CLOSEST_EDGE12, // ..12
    CLOSEST_EDGE20, // ..20
    CLOSEST_INSIDE, // inside triangle
    CLOSEST_UNKNOWN
  };

  TPoint<T> closestPoint(LINT faceNo, const TPoint<T> &point, int &closestpos) const;

  /** Point is inside triangle in XY plane. */
  bool pointInsideFaceXY(LINT faceNo, const TPoint<T> &point, T tolerance) const;

  /** Point is a corner or inside a triangle in XY plane. */
  bool pointInsideXY(const TPoint<T> &point, T tolerance) const;

  /** Add arrow to display velocity. */
  void addArrow(TPoint<T> p, TPoint<T> velocity);

  /** Get signed distance to face plane. */
  T signedDist(LINT faceNo, const TPoint<T> &point) const;

  /** Cut by plane into intersection line. boundary is UV boundary curve ofr surface. */
  bool intersectByPlane(TPlane<T> &plane, std::vector<std::vector<TPoint<T>>> &lines, T tolerance,
    T parmtolerance = PARM_TOLERANCE,
    std::vector<std::vector<TPoint<T>>> *boundary = nullptr);

  /** Fill celltris array with tri numbers. */
  void fillCells(OBackground<T> &cells, std::vector<std::vector<LINT>> &celltris);

  /** Prepare cells for space partitioning. */
  bool prepareCells(TTriangles<T> &other, T maxedge,
    OBackground<T> &cells, std::vector<std::vector<LINT>> &celltris, std::vector<std::vector<LINT>> &ocelltris,
    std::vector<LINT> &activecells, TPoint<T> &UVmin, TPoint<T> &UVmax, 
    TPoint<T> &oUVmin, TPoint<T> &oUVmax, T parmtolerance = PARM_TOLERANCE, 
    T expandcoef = MINMAX_COEF, bool debug = false, LINT maxcells = MAX_CELLS); 

  /** Get UV min/max in active cells. */
  bool parmMinMax(std::vector<std::vector<LINT>> &celltris, 
    std::vector<LINT> &activecells, TPoint<T> &min, TPoint<T> &max);

  /** Intersect with other tris. boundary0,1 contain in U,V parameters in X,Y for 
    first and second surfaces for trimming. Set BOTH boundaries to null or not null 
    at the same time. */
  bool intersect(TTriangles<T> &other, int bodyleft, 
    std::vector<std::vector<TPoint<T>>> &lines, 
    T parmtolerance = TOLERANCE(T),
    std::vector<std::vector<TPoint<T>>> *boundary0 = nullptr,
    std::vector<std::vector<TPoint<T>>> *boundary1 = nullptr,
    int numthreads = NUM_THREADS, T extendcoef = MINMAX_COEF, T maxedgecoef = MAXEDGE_COEF); 

  /** Intersect with other tris. boundary0,1 contain in U,V parameters in X,Y for 
    first and second surfaces for trimming. Set BOTH boundaries to null or not null 
    at the same time. boxes are ready for every triangle. */
  bool intersect(TTriangles<T> &other, int bodyleft,
    std::vector<std::array<TPoint<T>,8>> &boxes,
    std::vector<std::array<TPoint<T>,8>> &oboxes,
    std::vector<std::vector<TPoint<T>>> &lines, T parmtolerance,
    std::vector<std::vector<TPoint<T>>> *boundary0,
    std::vector<std::vector<TPoint<T>>> *boundary1,
    int numthreads, T extendcoef = MINMAX_COEF, T maxedgecoef = MAXEDGE_COEF); 

  /** Get pieces (normally one) of boundary as ordered boundary nodes. maxlinelength
    is max line length to prevent crashes (not clear). */
  bool getBoundaryNodes(std::vector<std::vector<LINT>> &ilines, T tolerance, LINT maxlinelength = 10000);

  /** Convert lines of indices into that of XYZ coords. */
  void indexLinesToNodes(std::vector<std::vector<LINT>> &ilines,
    std::vector<std::vector<TPoint<T>>> &lines);

  /** Get rough boundary points, duplicates NOT excluded. */
  bool getBoundaryPoints(std::vector<TPoint<T>> &boundary, T tolerance);

  /** Get edge min/max. */
  bool getEdgeMinMax(T &min, T &max);

  /** Get edge min/max for XYZ components. */
  bool getEdgeMinMax(TPoint<T> &dmin, TPoint<T> &dmax);

  /** Connect edges into a closed curve. */
  bool edgesIntoCurves(std::vector<std::pair<TPoint<T>,TPoint<T>>> &edges,
    std::vector<std::vector<TPoint<T>>> &line, T tolerance);

  /** Get boundary from free edges, maybe not a single close line. */
  bool getBoundary(std::vector<std::vector<TPoint<T>>> &boundary, T tolerance);

  /** Delete face, no checks. */
  void deleteFace(LINT faceNo);

  /** Delete triangles with duplicate nodes (good to call after buildConnectivity()). */
  bool checkSliver(bool fix = false);

  /** Centre of mass as average of face centres. */
  TPoint<T> getCentre() const;

  /** Get corner numbers. */
  inline void getFaceCorners(LINT faceNo, LINT &i0, LINT &i1, LINT &i2);

  /** Face edges. */
  inline void getFaceEdges(LINT faceNo, std::pair<LINT,LINT> edges[3]);

  /** Face edges as coordinates. */
  void getFaceEdges(LINT faceNo, std::pair<TPoint<T>,TPoint<T>> pedges[3]);

  /** Cut face. */
  int cutFaceByPlane(TPlane<T> &plane, LINT faceNo, std::vector<TPoint<T>> &intrs, T tolerance);

  /** Get all face centres with radius at W. R coef is R expansion coefficient. */
  void getCentresAndRadii(std::vector<TPoint<T>> &centres, T Rcoef = 2.1);

  /** Make triangles from a closed countour by ear cutting (clipping). 
    It is suppposed to work on parametric coordinates in XY plane. 
    loop is considered to be closed but the last point is NOT the same as the 
    start point (but one point before). 
    edgelen defines a desirable triangle edge length, the best results are achieved
    when this length is close to the mean length of loop segments. Set edglen to 
    -1.0 to compute it as average of loop segments. */
  bool triangulate(std::vector<TPoint<T>> &loop, T edgelen = -1.0, T sliverAR = 0.1, 
    T tolerance = PARM_TOLERANCE);

  /** Find intersection of a segment with all triangles, backfaced returns true 
    if tri normal * ray are co-directed. */
  int segIntersectAll(const TPoint<T> &point0, const TPoint<T> &point1, 
    T &U, TPoint<T> &intersection, TPoint<T> &normal, bool &backfaced, const T parmtolerance = PARM_TOLERANCE);

  /** Refine triangles into subtriangles using ear-clipping tessellation. 
    Every side divided into fraction-long segments (approximately). */
  void refine(const T fraction, TTriangles &newtris,
    T parmtolerance = PARM_TOLERANCE);

private:

  // Subdive a sliver tri, 0 is the sharpest node. Conformity of mesh is destroyed!
  void addSliver(TPoint<T> v0, TPoint<T> v1, TPoint<T> v2, LINT numdivs, bool revert);
                              // save as STL file
  bool saveSTL(FILE *fp, std::string partname, bool binary) const;
                              // save triangles into OBJ file
  bool saveOBJ(FILE *fp, const std::string partname) const;

  /** Find two boundary nodes around boundary node. */
  bool getBoundaryNodesAround(LINT node, std::vector<std::vector<LINT>> &cornerTris, 
    std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> &edgeTris, 
    LINT &node0, LINT &node1);
};

template<class T> LINT TTriangles<T>::numFaces() const
{
  assert(corners.size() % 3 == 0);
  return (LINT)(corners.size()) / 3;
}

template<class T> void TTriangles<T>::clear()
{
  std::vector<TPoint<T>> ocoords;
  std::vector<LINT> ocorners;
  std::vector<std::array<TPoint<T>,3>> ouvcorners;

  coords.swap(ocoords);
  corners.swap(ocorners);
  UVcorners.swap(ouvcorners);

  replacement.clear();
}

template<class T> void TTriangles<T>::addSliver(TPoint<T> v0, TPoint<T> v1, TPoint<T> v2, LINT numdivs, bool revert)
{
  // 0 is the shapest node
 
  // two long sides
  TPoint<T> v01 = v1 - v0;
  TPoint<T> v02 = v2 - v0;

  // make starting tri
  addTri(v0,v0 + v01 / T(numdivs),v0 + v02 / T(numdivs),0,0,0,revert);

  for (LINT i = 1; i < numdivs; i++)
  {
    TPoint<T> c0 = v0 + v01 * (T(i) / T(numdivs));
    TPoint<T> c1 = v0 + v01 * (T(i + 1) / T(numdivs));
    TPoint<T> c2 = v0 + v02 * (T(i + 1) / T(numdivs));
    TPoint<T> c3 = v0 + v02 * (T(i) / T(numdivs));

    T d02 = !(c2 - c0);
    T d13 = !(c3 - c1);

    if (d02 < d13)
    {
      addTri(c0,c1,c2,0,0,0,revert);
      addTri(c0,c2,c3,0,0,0,revert);
    } else
    {
      addTri(c0,c1,c3,0,0,0,revert);
      addTri(c3,c1,c2,0,0,0,revert);
    }
  }
}

template<class T> bool TTriangles<T>::addTri(TPoint<T> v0, TPoint<T> v1, TPoint<T> v2, T tolerance,
  T angletolerancedeg, T sliverdeg, bool revert)
{
  TPoint<T> v01 = v1 - v0;
  TPoint<T> v12 = v2 - v1;
  TPoint<T> v20 = v0 - v2;
                           
  T len01 = !v01;
  T len12 = !v12;
  T len20 = !v20;

  TPoint<T> d01 = +v01;
  TPoint<T> d12 = +v12;
  TPoint<T> d20 = +v20;

  T angle0 = asin(!(d01 ^ d20)) * PCI;
  T angle1 = asin(!(d12 ^ d01)) * PCI;
  T angle2 = asin(!(d20 ^ d12)) * PCI;

  T anglemin = std::min<T>(angle0,std::min<T>(angle1,angle2));
                              // avoid checks
  if (tolerance > T(0.0) || angletolerancedeg > T(0.0))
  {
                              // check degeneration
    if (len01 <= tolerance)
      return false;
    if (len12 <= tolerance)
      return false;
    if (len20 <= tolerance)
      return false;

    T area = !(v01 ^ v12) * T(0.5);
    if (area < tolerance * tolerance)
      return false;

    T angle = (!(v01 ^ v12)) / ((!v01 * !v12)) * PCI;
    if (angle < angletolerancedeg)
      return false;
  }

  if (sliverdeg > T(0.0) && anglemin <= sliverdeg)
  {
    // subdivide sliver
    // 1-2 is min side
    if (len12 <= len01 && len12 <= len20)
    {
      addSliver(v0,v1,v2,10,revert);
      return true;
    // 2-0 is min side
    } else if (len20 <= len01 && len20 <= len12)
    {
      addSliver(v1,v2,v0,10,revert);
      return true;
    } else // 0-1 is min side
    {
      addSliver(v2,v0,v1,10,revert);
      return true;
    }
  }

                              // connectivity array (with coord duplicates)
  if (revert)
  {
    corners.push_back(coords.size());
    corners.push_back(coords.size() + 2);
    corners.push_back(coords.size() + 1);
  } else
  {
    corners.push_back(coords.size());
    corners.push_back(coords.size() + 1);
    corners.push_back(coords.size() + 2);
  }
                            // coordinates contain all three nodes
  coords.push_back(v0);
  coords.push_back(v1);
  coords.push_back(v2);

  assert(corners.size() % 3 == 0);

  return true;
}

template<class T> void TTriangles<T>::addTriangles(TTriangles<T> &tris)
{
  for (int i = 0; i < tris.numFaces(); i++)
  {
    this->addTri(
      tris.coords[tris.corners[i * 3]],
      tris.coords[tris.corners[i * 3 + 1]],
      tris.coords[tris.corners[i * 3 + 2]],0.0);
  }
}

template<class T> bool TTriangles<T>::saveSTL(FILE *fp, std::string partname, bool binary) const
{
  if (binary)
  {
    size_t error = 0;

    char header[80] = {0};
                            // remove "solid" if any
    std::string name = upCase(partname);
    if (name.substr(0,5) == "SOLID")
    {
                            // spoil first character by replacing by space
      partname[0] = ' ';
    }
                            // limit name length by 80 characters
    if (partname.length() > 80)
      partname.erase(80,std::string::npos);
                            // move string to header
    assert(partname.length() <= 80);
    memmove(header,partname.c_str(),partname.length());
                            // save header
    error = fwrite(header,sizeof(header),1,fp);
    if (error == 0) return false;
                            // save number of triangles
    int numtriangles = static_cast<int>(numFaces());
    assert(sizeof(numtriangles) == 4);
    error = fwrite(&numtriangles,sizeof(numtriangles),1,fp);
    if (error == 0) return false;
                            // save triangles (vectors must be 4-byte floats)
    float v[3] = {0};
    for (int i = 0; i < numFaces(); i++)
    {
      int i3 = i * 3;
                            // save normal
      TPoint<T> normal = faceNormal(i);
      v[0] = static_cast<float>(normal.X);
      v[1] = static_cast<float>(normal.Y);
      v[2] = static_cast<float>(normal.Z);
      error = fwrite(v,sizeof(v),1,fp);
      if (error == 0) return false;
                            // save three triangle nodes
      TPoint<T> co[3];
      co[0] = coords[corners[i3]];
      co[1] = coords[corners[i3 + 1]];
      co[2] = coords[corners[i3 + 2]];

      for (int j = 0; j < 3; j++)
      {
        v[0] = static_cast<float>(co[j].X);
        v[1] = static_cast<float>(co[j].Y);
        v[2] = static_cast<float>(co[j].Z);
        error = fwrite(v,sizeof(v),1,fp);
        if (error == 0) return false;
      }
                            // save attribute
      short int attr = 0;
      assert(sizeof(attr) == 2);
      error = fwrite(&attr,sizeof(attr),1,fp);
      if (error == 0) return false;
    }

    return true;
  } else
  {
    int error = 0;

    error = fprintf(fp,"solid %s\n",partname.c_str());
    if (error < 0) return false;

    //assert(coords.size() % 3 == 0);

                            // format string depends only on current float type
    int numdigits = std::numeric_limits<T>::digits10;
    std::string digitsstr = std::to_string(numdigits);
    std::string formatstr = std::string("vertex ") + std::string("%.") + digitsstr + "e %." + digitsstr + "e %." + digitsstr + "e\n";
    std::string normalstr = std::string("facet normal ") + std::string("%.") + digitsstr + "e %." + digitsstr + "e %." + digitsstr + "e\n";

    for (int i = 0; i < numFaces(); i++)
    {
      int i3 = i * 3;

      TPoint<T> normal = faceNormal(i);

      error = fprintf(fp,normalstr.c_str(),normal.X,normal.Y,normal.Z);
      if (error < 0) return false;
      error = fprintf(fp,"outer loop\n");
      if (error < 0) return false;
                            // save three triangle nodes
      TPoint<T> co[3];
      co[0] = coords[corners[i3]];
      co[1] = coords[corners[i3 + 1]];
      co[2] = coords[corners[i3 + 2]];

      error = fprintf(fp,formatstr.c_str(),co[0].X,co[0].Y,co[0].Z);
      if (error < 0) return false;
      error = fprintf(fp,formatstr.c_str(),co[1].X,co[1].Y,co[1].Z);
      if (error < 0) return false;
      error = fprintf(fp,formatstr.c_str(),co[2].X,co[2].Y,co[2].Z);
      if (error < 0) return false;

      error = fprintf(fp,"endloop\n");
      if (error < 0) return false;
      error = fprintf(fp,"endfacet\n");
      if (error < 0) return false;
    }

    error = fprintf(fp,"endsolid %s\n",partname.c_str());
    if (error < 0) return false;

    return true;
  }
}

template<class T> bool TTriangles<T>::saveSTL(const std::string filename, const std::string partname, 
  bool binary) const
{
  FILE *fp = nullptr;
  if (fopen_s(&fp,filename.c_str(),"wb") != 0)
    return false;

  bool res = saveSTL(fp,partname,binary);

  fclose(fp);

  return res;
}

template<class T> bool TTriangles<T>::saveFaceSTL(int faceNo, const std::string filename, const std::string partname, 
  bool binary) const
{
  TTriangles<T> tris;
  
  std::array<TPoint<T>,3> corners = threeCorners(faceNo);
  tris.addTri(corners[0],corners[1],corners[2],0.0);

  return tris.saveSTL(filename,partname,binary);
}

template<class T> bool TTriangles<T>::saveBoxSTL(std::array<TPoint<T>,8> &box, const std::string filename, 
  const std::string partname, bool binary) const
{
  TTriangles<T> tris;
  
  tris.addTri(box[0],box[1],box[4],0.0);
  tris.addTri(box[4],box[1],box[5],0.0);

  tris.addTri(box[1],box[2],box[5],0.0);
  tris.addTri(box[5],box[2],box[6],0.0);

  tris.addTri(box[2],box[3],box[6],0.0);
  tris.addTri(box[6],box[3],box[7],0.0);

  tris.addTri(box[3],box[0],box[4],0.0);
  tris.addTri(box[4],box[7],box[3],0.0);

  tris.addTri(box[1],box[0],box[3],0.0);
  tris.addTri(box[3],box[2],box[1],0.0);

  tris.addTri(box[4],box[5],box[6],0.0);
  tris.addTri(box[6],box[7],box[4],0.0);

  return tris.saveSTL(filename,partname,binary);
}

template<class T> bool TTriangles<T>::saveBoxesSTL(std::vector<std::array<TPoint<T>,8>> &boxes, const std::string filename, 
  const std::string partname, bool binary) const
{
  TTriangles<T> tris;
  
  for (int i = 0; i < int(boxes.size()); i++)
  {
    std::array<TPoint<T>,8> &box = boxes[i];

    tris.addTri(box[0],box[1],box[4],0.0);
    tris.addTri(box[4],box[1],box[5],0.0);

    tris.addTri(box[1],box[2],box[5],0.0);
    tris.addTri(box[5],box[2],box[6],0.0);

    tris.addTri(box[2],box[3],box[6],0.0);
    tris.addTri(box[6],box[3],box[7],0.0);

    tris.addTri(box[3],box[0],box[4],0.0);
    tris.addTri(box[4],box[7],box[3],0.0);

    tris.addTri(box[1],box[0],box[3],0.0);
    tris.addTri(box[3],box[2],box[1],0.0);

    tris.addTri(box[4],box[5],box[6],0.0);
    tris.addTri(box[6],box[7],box[4],0.0);
  }

  return tris.saveSTL(filename,partname,binary);
}


template<class T> bool TTriangles<T>::saveOBJ(FILE *fp, const std::string partname) const
{
                            // we save only corners
  assert(coords.size() > 0);

  int error = 0;
                            // header
  error = fprintf(fp,"# %s\n",partname.c_str());
  if (error < 0) return false;
                            // save coordinates
  error = fprintf(fp,"\n# coordinates\n\n");
  if (error < 0) return false;
                            // format string depends only on current float type
  int numdigits = std::numeric_limits<T>::digits10;
  std::string digitsstr = std::to_string(numdigits);
  std::string formatstr = std::string("v ") + std::string("%.") + digitsstr + "e %." + digitsstr + "e %." + digitsstr + "e\n";

  for (int i = 0; i < coords.size(); i++)
  {
    error = fprintf(fp,formatstr.c_str(),coords[i].X,coords[i].Y,coords[i].Z);
    if (error < 0) return false;
  }
                            // save coordinates
  error = fprintf(fp,"\n# faces\n\n");
  if (error < 0) return false;

  for (int i = 0; i < numFaces(); i++)
  {
    int i3 = i * 3;
    int i0 = corners[i3];
    int i1 = corners[i3 + 1];
    int i2 = corners[i3 + 2];

    error = fprintf(fp,"f %zd %zd %zd\n",i0 + 1,i1 + 1,i2 + 1);
    if (error < 0) return false;
  }

  return true;
}

template<class T> bool TTriangles<T>::saveOBJ(const std::string filename, const std::string partname) const
{
  FILE *fp = nullptr;
  if (fopen_s(&fp,filename.c_str(),"wb") != 0)
    return false;

  bool res = saveOBJ(fp,partname);

  fclose(fp);

  return res;
}

template<class T> bool TTriangles<T>::loadSTL(const std::string filename, std::string &partname, 
  bool &binary, T &tolerance, T angledegtolerance, T sliverdegtolerance)
{
  FILE *fp = nullptr;
  if (fopen_s(&fp,filename.c_str(),"rb") != 0)
    return false;
                            // result
  bool OK = false;
                            // read first bytes to find out if the file is binary or text
  binary = false;

  char header[200];
  size_t bytesread = fread(header,1,sizeof(header),fp);
  OK = (bytesread > 0);
  if (!OK) 
  {
    fclose(fp);
    return false;
  }
                            // text file will contain "solid" and a number of LFs in 200 bytes
                            // truncate header and use std::string to find "solid"
  header[199] = 0;
  auto sheader = std::string(header);
                          // "solid" starting from zero byte
  bool solidfound = (sheader.find("solid",0,5) == 0) ||
    (sheader.find("SOLID",0,5) == 0);
                          // count number of LFs
  int LFcount = 0;
  for (int i = 0; i < bytesread; i++)
  {
    if (header[i] == 10) LFcount++;
  }
                          // 100% the file is ASCII
  binary = !(solidfound && LFcount > 0);
                          // file is binary just seek its beginning
  if (binary)
  {
    partname = std::string(header);
                          // go to start of file
    OK = (fseek(fp,0,SEEK_SET) == 0);
                          // read non-standard file as many files glued together
    while (!feof(fp))
    {
                          // all int-s are 32-bit in STL file
      assert(sizeof(int) == 4);
                          // skip header
      OK = OK && (fseek(fp,80,SEEK_CUR) == 0);
                          // read number of triangles
      int numtriangles = 0;
      OK = OK && (fread(&numtriangles,1,sizeof(numtriangles),fp) == sizeof(numtriangles));
      if (!OK) 
      {
        fclose(fp);

        if (tolerance == 0.0)
        {
          std::pair<TPoint<T>,TPoint<T>> mm = minmax();
          TPoint<T> d = mm.second - mm.first;
          tolerance = !d * 0.000001;
        }
                            // OK, if some triangles already loaded
        bool ok = buildConnectivityArray(tolerance);
        return ok;
      }
      OK = (numtriangles > 0);
      if (!OK) 
      {
        fclose(fp);

        if (tolerance == 0.0)
        {
          std::pair<TPoint<T>,TPoint<T>> mm = minmax();
          TPoint<T> d = mm.second - mm.first;
          tolerance = !d * 0.000001;
        }
                            // OK, if some triangles already loaded
        bool ok = buildConnectivityArray(tolerance);
        return ok;
      }
                          // read all triangles
      assert(sizeof(float) == 4);
      float xyz[3];

      for (int i = 0; i < numtriangles; i++)
      {
        //TPoint<T> normal;

        OK = (fread(xyz,1,sizeof(xyz),fp) == sizeof(xyz));
        if (!OK) 
        {
          fclose(fp);
          return false;
        }

        //normal.X = static_cast<T>(xyz[0]);
        //normal.Y = static_cast<T>(xyz[1]);
        //normal.Z = static_cast<T>(xyz[2]);
        //normal = +normal;
                            // three vertices
        TPoint<T> v[3];

        for (int j = 0; j < 3; j++)
        {
          OK = (fread(xyz,1,sizeof(xyz),fp) == sizeof(xyz));
          if (!OK) 
          {
            fclose(fp);
            return false;
          }

          v[j].X = static_cast<T>(xyz[0]);
          v[j].Y = static_cast<T>(xyz[1]);
          v[j].Z = static_cast<T>(xyz[2]);
        }

        addTri(v[0],v[1],v[2],tolerance,angledegtolerance,sliverdegtolerance);
                            // 2 bytes of unused data
        short int temp = 0;
        OK = (fread(&temp,1,2,fp) == 2);
        if (!OK) 
        {
          fclose(fp);
          return false;
        }
      }
    }

    fclose(fp);

    if (tolerance == 0.0)
    {
      std::pair<TPoint<T>,TPoint<T>> mm = minmax();
      TPoint<T> d = mm.second - mm.first;
      tolerance = !d * 0.000001;
    }

    // this thing spoils connectivity
    if (sliverdegtolerance > T(0.0))
    {
      return false;
    } else
    {
                            // remove duplicate nodes and renumber corners
      bool ok = buildConnectivityArray(tolerance);
      return ok;
    }
  } else
                            // ASCII
  {
                            // close binary file and open as text
    fclose(fp);

    std::ifstream file;
    std::ios_base::openmode oMode(std::ios::in|std::ios::binary);
    file.open(filename.c_str(), oMode);

    if (!file.is_open())
    {
      return false;
    }
                            // line by line...

                            // loop theoretically may contain more than 3 nodes but
                            // it does not seem possible as binary version does not allow
                            // it at all
    int nodecount = 0;
    TPoint<T> normal;
    TPoint<T> v[3];

    while (!file.eof())
    {
      std::string line;
      std::getline(file,line);
                            // last line might well be without ending (CR)/LF
      if (file.fail()) {
        break;
      }
                            // trim line
      line = trim(line," \n\r\t");
                            // skip empty
      if (line.length() == 0)
        continue;
                            // original line
      std::string original = line;
                            // uppercase
      line = upCase(line);
                            // lines starting with SOLID
      if (line.substr(0,5) == "SOLID")
      {
        if (original.length() > 6)
        {
                            // store part name
          partname = original.substr(6);
          partname = trim(partname," \n\r\t");
        }
        continue;
      }
                            // lines starting with ENDSOLID
      if (line.substr(0,8) == "ENDSOLID")
      {
        continue;
      }

      if (line == "ENDFACET")
      {
      } else if (line.substr(0,5) == "FACET")
      {
                            // normal for this facet, this line is expected to be like
                            // "facet normal -0.7074 0.0 0.7074"
        int pos1[100],pos2[100];
        int numwords = parseWords(line,' ',pos1,pos2,100);
                            // skip this line
        if (numwords != 5)
        {
          normal = TPoint<T>();
                            // error, issue warning, do not return
          continue;
        }
                            // do not parse normal

      } else if (line == "OUTER LOOP")
      {
        nodecount = 0;

      } else if (line == "ENDLOOP")
      {
        if (nodecount >= 3)
        {
                            // add triangle
          addTri(v[0],v[1],v[2],tolerance,angledegtolerance,sliverdegtolerance);
        } else
        {
                            // Wrong count of nodes
                            // error, issue warning, do not return
        }

                            // "vertex -1.0 0.5 0.33"
      } else if (line.substr(0,6) == "VERTEX")
      {
        int pos1[100],pos2[100];
        int numwords = parseWords(line,' ',pos1,pos2,100);
                            // "vertex" line contains less than 3 coordinates, take only
                            // first available coordinates, others left zeroes
        if (nodecount < 3)
        {
          if (numwords < 4)
          {
            if (numwords == 2)
            {
              v[nodecount].X = static_cast<T>(atof(line.substr(pos1[1],(pos2[1] - pos1[1] + 1)).c_str()));
              v[nodecount].Y = T(0.0);
              v[nodecount].Z = T(0.0);
            } if (numwords == 3)
            {
              v[nodecount].X = static_cast<T>(atof(line.substr(pos1[1],(pos2[1] - pos1[1] + 1)).c_str()));
              v[nodecount].Y = static_cast<T>(atof(line.substr(pos1[2],(pos2[2] - pos1[2] + 1)).c_str()));
              v[nodecount].Z = T(0.0);
            }
                              // error, issue warning, do not return
          } else
          {
            v[nodecount].X = static_cast<T>(atof(line.substr(pos1[1],(pos2[1] - pos1[1] + 1)).c_str()));
            v[nodecount].Y = static_cast<T>(atof(line.substr(pos1[2],(pos2[2] - pos1[2] + 1)).c_str()));
            v[nodecount].Z = static_cast<T>(atof(line.substr(pos1[3],(pos2[3] - pos1[3] + 1)).c_str()));
          }

          nodecount++;
        }
      } else

                            // unidentified line
      {
                            // error, issue warning, do not return
      }
    } // while loop on all lines

    file.close();

    if (tolerance == 0.0)
    {
      std::pair<TPoint<T>,TPoint<T>> mm = minmax();
      TPoint<T> d = mm.second - mm.first;
      tolerance = !d * PARM_TOLERANCE;
    }

    // this thing spoils connectivity
    if (sliverdegtolerance > T(0.0))
    {
      return false;
    } else
    {

                            // remove duplicate nodes and renumber corners
      bool ok = buildConnectivityArray(tolerance);
      return ok;
    }
  } // ASCII

  return false;
}

template <class T> bool TTriangles<T>::buildConnectivityArray(const T tolerance, std::vector<LINT> *preplacement, bool fixsliver)
{
  if (numFaces() == 0)
    return false;

  assert(coords.size() > 0);
  assert(corners.size() > 0);

#ifdef DEBUG_TRIS
  debugString(std::string("coords size before ") + std::to_string(int(coords.size())));
#endif
                            // exclude duplicate nodes
  if (!removeDuplicates(coords,true,tolerance,&replacement))    
    return false;

#ifdef DEBUG_TRIS
  debugString(std::string("coords size after ") + std::to_string(int(coords.size())));
#endif

                            // renumber all indices
  for (int i = 0; i < corners.size(); i++)
  {
    corners[i] = replacement[corners[i]];
  }

  //// test for correct node numbering : coincident nodes indicate that
  //// tolerance is TOO high
  //for (int i = 0; i < corners.size(); i += 3)
  //{
  //  if (corners[i] == corners[i + 1] || corners[i] == corners[i + 2] || corners[i + 1] == corners[i + 2])
  //    return false;
  //}

  // check and fix instead
  bool check = checkSliver(fixsliver);

#ifdef DEBUG_TRIS
  debugString("NODES");
  for (int i = 0; i < coords.size(); i++)
  {
    debugString(
      std::to_string(i) + std::string(" ") +
      std::to_string(coords[i].X) + std::string(" ") +
      std::to_string(coords[i].Y) + std::string(" ") +
      std::to_string(coords[i].Z)
    );
  }
  debugString("CORNERS");
  for (int i = 0; i < corners.size(); i += 3)
  {
    debugString(
      std::string("face ") + std::to_string(i / 3) + std::string(" corner ") + std::to_string(i) + std::string(" ") +
      std::to_string(int(corners[i])) + std::string(" ") +
      std::to_string(int(corners[i + 1])) + std::string(" ") +
      std::to_string(int(corners[i + 2]))
    );
  }
#endif

  if (preplacement)
    *preplacement = replacement;

  // not necessarily bad
  return check;
}

template <class T> std::pair<TPoint<T>,TPoint<T>> TTriangles<T>::minmax()
{
  assert(coords.size() > 0);
  TPoint<T> min = coords[0];
  TPoint<T> max = coords[0];

  for (int i = 1; i < coords.size(); i++)
  {
    for (int j = 0; j < 3; j++)
    {
      min.XYZ[j] = std::min(min.XYZ[j],coords[i].XYZ[j]);
      max.XYZ[j] = std::max(max.XYZ[j],coords[i].XYZ[j]);
    }
  }

  return std::pair<TPoint<T>,TPoint<T>>(min,max);
}

template <class T> T TTriangles<T>::maxSize()
{
  std::pair<TPoint<T>,TPoint<T>> mm = minmax();
  TPoint<T> d = mm.second - mm.first;
  return !d;
}

template <class T> void TTriangles<T>::getCornerTris(std::vector<std::vector<LINT>> &cornerTris)
{
  assert(coords.size() > 0);
  cornerTris.clear();
  cornerTris.resize(coords.size(),std::vector<LINT>());

  for (int i = 0; i < corners.size(); i += 3)
  {
    int trinumber = i / 3;

    for (int j = 0; j < 3; j++)
    {
      cornerTris[corners[i + j]].push_back(trinumber);
    }
  }
}

template <class T> void TTriangles<T>::getCornerNormals(std::vector<TPoint<T>> &normals)
{
  normals.clear();

  std::vector<std::vector<LINT>> cornerTris;
  getCornerTris(cornerTris);

  assert(cornerTris.size() == coords.size());

  for (int i = 0; i < int(cornerTris.size()); i++)
  {
    TPoint<T> normal;
    for (int j = 0; j < int(cornerTris[i].size()); j++)
    {
      // faceNormal is normalised
      TPoint<T> n = faceNormal(cornerTris[i][j]);
      normal += n;
    }
    normal = +normal;
    normals.push_back(normal);
  }
}

template <class T> void TTriangles<T>::getCornersAround(std::vector<std::set<LINT>> &cornersAround)
{
  assert(coords.size() > 0);
  cornersAround.clear();
  cornersAround.resize(coords.size(),std::set<LINT>());

  for (int i = 0; i < numFaces(); i++)
  {
    LINT i0,i1,i2;
    getFaceCorners(i,i0,i1,i2);

    cornersAround[i0].insert(i1);
    cornersAround[i0].insert(i2);
    cornersAround[i1].insert(i0);
    cornersAround[i1].insert(i2);
    cornersAround[i2].insert(i0);
    cornersAround[i2].insert(i1);
  }
}

template <class T> void TTriangles<T>::getEdgeTris(std::map<std::pair<LINT,LINT>,
  std::vector<LINT>,EdgeCompare> &edgeTris)
{
  assert(coords.size() > 0);
  edgeTris.clear();

  for (int i = 0; i < corners.size(); i += 3)
  {
    LINT trinumber = i / 3;

    std::pair<LINT,LINT> e[3] = {
      std::pair<LINT,LINT>(corners[i],corners[i + 1]),
      std::pair<LINT,LINT>(corners[i + 1],corners[i + 2]),
      std::pair<LINT,LINT>(corners[i + 2],corners[i])
    };

    for (int j = 0; j < 3; j++)
    {
      // swap numbers
      if (e[j].second < e[j].first)
      {
        LINT temp = e[j].second; e[j].second = e[j].first; e[j].first = temp;
      }

      auto it = edgeTris.find(e[j]);
      if (it == edgeTris.end())
      {
        edgeTris.insert(std::pair<std::pair<LINT,LINT>,std::vector<LINT>>(e[j],
          std::vector<LINT>(std::initializer_list<LINT>{trinumber})));
      } else
      {
        it->second.push_back(trinumber);
      }
    }
  }
}

template <class T> void TTriangles<T>::smoothLaplace(const T coef)
{
  std::vector<std::vector<LINT>> cornerTris;
  getCornerTris(cornerTris);

  std::vector<TPoint<T>> newCoords(coords.size());

  for (int i = 0; i < coords.size(); i++)
  {
    std::set<LINT> neiNodes;
    for (auto tri : cornerTris[i])
    {
      neiNodes.insert(corners[tri * 3]);
      neiNodes.insert(corners[tri * 3 + 1]);
      neiNodes.insert(corners[tri * 3 + 2]);
    }

    TPoint<T> sum(0,0,0);
    int count = 0;
    for (auto n : neiNodes)
    {
      if (n != i)
      {
        sum += coords[n];
        count++;
      }
    }

    newCoords[i] = coords[i] + ((sum /= static_cast<T>(count)) - coords[i]) * coef;

#if 0
#ifdef _DEBUG
    T diff = !(coords[i] - newCoords[i]);
    cout << diff << endl;
#endif
#endif
  }

  coords = newCoords;
}

template <class T> TPoint<T> TTriangles<T>::faceNormal(LINT faceNo) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];
  TPoint<T> n = +((coords[i1] - coords[i0]) ^ (coords[i2] - coords[i1]));
  return n;
}

template <class T> void TTriangles<T>::flipNormal(LINT faceNo)
{
  LINT i0 = corners[faceNo * 3];
//  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];

  corners[faceNo * 3 + 2] = i0;
  corners[faceNo * 3] = i2;
}

template <class T> TPoint<T> TTriangles<T>::faceCentre(LINT faceNo, T *R) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];
  TPoint<T> c = (coords[i0] + coords[i1] + coords[i2]) * 0.333333333;
  if (R)
    *R = !(coords[i0] - c);
  return c;
}

template <class T> T TTriangles<T>::faceMaxSize(LINT faceNo) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];

  T size = std::max<T>(!(coords[i0] - coords[i2]),std::max<T>(!(coords[i0] - coords[i1]),!(coords[i1] - coords[i2])));
  return size;
}

template <class T> T TTriangles<T>::faceMinSize(LINT faceNo) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];

  T size = std::min<T>(!(coords[i0] - coords[i2]),std::min<T>(!(coords[i0] - coords[i1]),!(coords[i1] - coords[i2])));
  return size;
}

template <class T> std::array<TPoint<T>,3> TTriangles<T>::threeCorners(LINT faceNo) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];
  return std::array<TPoint<T>,3>({coords[i0],coords[i1],coords[i2]});
}

template <class T> std::array<int,3> TTriangles<T>::threeCornerNumbers(LINT faceNo) const
{
  LINT i0 = corners[faceNo * 3];
  LINT i1 = corners[faceNo * 3 + 1];
  LINT i2 = corners[faceNo * 3 + 2];
  return std::array<int,3>({int(i0),int(i1),int(i2)});
}

template <class T> void TTriangles<T>::faceMinMax(LINT faceNo, TPoint<T> &min, TPoint<T> &max) const
{
  std::array<TPoint<T>,3> corners = threeCorners(faceNo);

  min = pointMin<T>(corners[0],pointMin<T>(corners[1],corners[2]));
  max = pointMax<T>(corners[0],pointMax<T>(corners[1],corners[2]));
}

template <class T> void TTriangles<T>::faceBox(LINT faceNo, std::array<TPoint<T>,8> &box) const
{
  TPoint<T> min,max;
  faceMinMax(faceNo,min,max);

  makeBox<T>(min,max,box);
}

template <class T> void TTriangles<T>::makeFaceBoxes(std::vector<std::array<TPoint<T>,8>> &boxes) const
{
  boxes.clear();

  for (int i = 0; i < numFaces(); i++)
  {
    std::array<TPoint<T>,8> box;
    faceBox(i,box);

    boxes.push_back(box);
  }
}

template <class T> void TTriangles<T>::flipNormals()
{
  for (int i = 0; i < numFaces(); i++)
  {
    flipNormal(i);
  }
}

template <class T> bool TTriangles<T>::segIntersect(const TPoint<T> &point0, const TPoint<T> &point1, 
  const int tri, T &U, TPoint<T> &intersection, const T tolerance, const T parmtolerance)
{
  std::array<TPoint<T>,3> c;
  c[0] = coords[corners[tri * 3 + 0]];
  c[1] = coords[corners[tri * 3 + 1]];
  c[2] = coords[corners[tri * 3 + 2]];

  return segTriIntersect(point0,point1,c,U,intersection,parmtolerance);
}

template <class T> void TTriangles<T>::getTriNeighbours(const int numLayersAround, 
  const std::vector<std::vector<LINT>> &cornerTris, std::set<LINT> &triNumbers)
{
  // trinumbers should not be empty (must contain at least one starting tri number)
  assert(triNumbers.size() > 0);

  for (int i = 0; i < numLayersAround; i++)
  {
    std::set<LINT> newtrinumbers;
    for (auto tri : triNumbers)
    {
      for (int j = 0; j < 3; j++)
      {
        LINT corner = corners[tri * 3 + j];
        for (auto it : cornerTris[corner])
        {
          newtrinumbers.insert(it);
        }
      }
    }
    triNumbers.insert(newtrinumbers.begin(),newtrinumbers.end());
  }
}

template <class T> bool TTriangles<T>::generatePoints(int pointsPerTri, bool excludeDuplicates, 
  T tolerance, std::vector<TPoint<T>> &points)
{
  int numSteps = (int) sqrt(double(pointsPerTri));
  LIMIT_MIN(numSteps,1);
                            // got through all tris
  for (int i = 0; i < numFaces(); i++)
  {
     int i3 = i * 3;
                            // three triangle nodes
    TPoint<T> co[3];
    co[0] = coords[corners[i3]];
    co[1] = coords[corners[i3 + 1]];
    co[2] = coords[corners[i3 + 2]];

    T d = 1.0 / T(numSteps);
    for (int j = 0; j < numSteps + 1; j++)
    {
      T u = T(j) * d;
      for (int k = 0; k < numSteps + 1; k++)
      {
        T v = T(k) * d;
        T w = 1.0 - u - v;

        if (w >= 0.0)
        {
          TPoint<T> p = co[0] * u + co[1] * v + co[2] * w;
          points.push_back(p);
        }
      }
    }
  }

  if (excludeDuplicates)
  {
    if (tolerance == 0.0)
    {
      std::pair<TPoint<T>,TPoint<T>> mm = minmax();
      TPoint<T> d = mm.second - mm.first;
      tolerance = !d * PARM_TOLERANCE;
    }
                            // remove duplicate nodes and renumber corners
    removeDuplicates(coords,true,tolerance);
  }

  return true;
}

/** Make points on triangle surface with step ~fraction. */ 
template <class T> void refineTriangle(const TPoint<T> corner0, 
  const TPoint<T> corner1, const TPoint<T> corner2, 
  const T fraction, std::vector<TPoint<T>> &points)
{
  // for every corner, two other corners
  static int sides[3][2] = {{1,2},{2,0},{0,1}};

  // corners
  TPoint<T> c[3] = {corner0, corner1, corner2};

  // num divisions of all sides
  int divs[3];
  // side length in front of every corner
  T len[3];
  for (int i = 0; i < 3; i++)
  {
    len[i] = !(c[sides[i][1]] - c[sides[i][0]]);
    divs[i] = int(len[i] / fraction);
    LIMIT_MIN(divs[i],1);
  }

  // the shortest side?
  int start = 0; 
  T startLen = len[0];
  for (int i = 1; i < 3; i++)
  {
    if (len[i] < startLen)
    {
      startLen = len[i];
      start = i;
    }
  }

  // now go along two longest side in front of the shortest
  int ds = std::max<int>(divs[sides[start][0]],divs[sides[start][1]]);

  TPoint<T> vstart = c[start];
  TPoint<T> vend0 = c[sides[start][0]];
  TPoint<T> vend1 = c[sides[start][1]];

  points.push_back(vstart);

  for (int i = 1; i <= ds; i++)
  {
    T U = T(i) / T(ds);

    TPoint<T> v0 = vstart + (vend0 - vstart) * U;
    TPoint<T> v1 = vstart + (vend1 - vstart) * U;

    // cross direction
    T clen = !(v1 - v0);
    int cdivs = int(clen / fraction);
    LIMIT_MIN(cdivs,1);

    for (int j = 0; j <= cdivs; j++)
    {
      T V = T(j) / T(cdivs);
      TPoint<T> v = v0 + (v1 - v0) * V;
      points.push_back(v);
    }
  }
}

/** Refine triangle into subtriangles using ear-clipping tessellation. 
  Every side divided into fraction-long segments (approximately). */
template <class T> void refineTriangle(const TPoint<T> corner0, 
  const TPoint<T> corner1, const TPoint<T> corner2, 
  const T fraction, std::vector<std::array<TPoint<T>,3>> &subtris,
  T parmtolerance = PARM_TOLERANCE)
{
  // always clear
  subtris.clear();

  // for every corner, two other corners
  static int sides[3][2] = {{1,2},{2,0},{0,1}};

  // barycentric coords of nodes (U,V only)
  static TPoint<T> corneruvs[3] = {TPoint<T>(1,0),TPoint<T>(0,1),TPoint<T>(0,0)};

  // corners
  TPoint<T> corners[3] = {corner0, corner1, corner2};

  // border of U,V points
  std::vector<TPoint<T>> border;
  for (int i = 0; i < 3; i++)
  {
    int node0 = sides[i][0];
    int node1 = sides[i][1];
    TPoint<T> c0 = corners[node0];
    TPoint<T> c1 = corners[node1];
    TPoint<T> dc = c1 - c0;
    TPoint<T> uv0 = corneruvs[node0];
    TPoint<T> uv1 = corneruvs[node1];
    TPoint<T> duv = uv1 - uv0;

    // divide side by numdivs
    T sidelen = !dc;
    int numdivs = int(sidelen / fraction);
    LIMIT_MIN(numdivs,1);

    // do not take the last side point
    for (int j = 0; j < numdivs; j++)
    {
      TPoint<T> p = uv0 + duv * (T(j) / T(numdivs));
      border.push_back(p);
    }
  }

  // make UV-subtriangles
  std::vector<std::array<TPoint<T>,3>> UVtris;

  // border ready, tesselate
  if (triangulate(border,UVtris,-1.0,0.1,parmtolerance))
  {
    for (auto &t : UVtris)
    {
      // three corners
      std::array<TPoint<T>,3> subcorners;
      subcorners[0] = corners[0] * t[0].X + corners[1] * t[0].Y + corners[2] * (1.0 - t[0].X - t[0].Y); 
      subcorners[1] = corners[0] * t[1].X + corners[1] * t[1].Y + corners[2] * (1.0 - t[1].X - t[1].Y); 
      subcorners[2] = corners[0] * t[2].X + corners[1] * t[2].Y + corners[2] * (1.0 - t[2].X - t[2].Y); 
      
      subtris.push_back(subcorners);
    }
  } else
  {
    subtris = {{corner0, corner1, corner2}};
  }
}

template <class T> bool TTriangles<T>::generatePointsByRefine(T fraction, bool excludeDuplicates, 
  T tolerance, std::vector<TPoint<T>> &points)
{
                            // go through all tris
  for (int i = 0; i < numFaces(); i++)
  {
     int i3 = i * 3;
                            // three triangle nodes
    TPoint<T> co[3];
    co[0] = coords[corners[i3]];
    co[1] = coords[corners[i3 + 1]];
    co[2] = coords[corners[i3 + 2]];

    refineTriangle(co[0],co[1],co[2],fraction,points);
  }

  if (excludeDuplicates)
  {
    if (tolerance == 0.0)
    {
      std::pair<TPoint<T>,TPoint<T>> mm = minmax();
      TPoint<T> d = mm.second - mm.first;
      tolerance = !d * PARM_TOLERANCE;
    }
                            // remove duplicate nodes and renumber corners
    removeDuplicates(coords,true,tolerance);
  }

  return true;
}

template <class T> void TTriangles<T>::getBoundaryEdges(T tolerance, std::vector<std::pair<LINT,LINT>> &edges)
{
  edges.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance);
  }

  std::map<std::pair<LINT,LINT>, std::vector<LINT>,EdgeCompare> edgeTris;
  getEdgeTris(edgeTris);

  for (auto e : edgeTris)
  {
    if (e.second.size() == 1)
    {
      edges.push_back(e.first);
    }
  }
}

template <class T> void TTriangles<T>::edgesToNodes(std::vector<std::pair<LINT,LINT>> &edges, std::set<LINT> &nodes)
{
  nodes.clear();

  for (auto &e : edges)
  {
    nodes.insert(e.first);
    nodes.insert(e.second);
  }
}

template <class T> bool TTriangles<T>::manifold(T tolerance, std::vector<std::pair<LINT,LINT>> &badedges,
  std::vector<std::pair<LINT,LINT>> *boundaryedges)
{
  bool ok = true;

  badedges.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance);
  }

  if (ok)
  {
    std::map<std::pair<LINT,LINT>, std::vector<LINT>,EdgeCompare> edgeTris;
    getEdgeTris(edgeTris);

    for (auto e : edgeTris)
    {
      if (e.second.size() > 2)
      {
        badedges.push_back(e.first);
        ok = false;
      }
    }

    if (boundaryedges)
      getBoundaryEdges(tolerance,*boundaryedges);
  }

  return ok;
}

template <class T> bool TTriangles<T>::solid(T tolerance, std::vector<std::pair<LINT,LINT>> &badedges,
  std::vector<std::pair<LINT,LINT>> *boundaryedges)
{
  bool ok = true;

  badedges.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance);
  }

  if (ok)
  {
    std::map<std::pair<LINT,LINT>, std::vector<LINT>,EdgeCompare> edgeTris;
    getEdgeTris(edgeTris);

    for (auto e : edgeTris)
    {
      if (e.second.size() != 2)
      {
        badedges.push_back(e.first);
        ok = false;
      }
    }

    if (boundaryedges)
      getBoundaryEdges(tolerance,*boundaryedges);
  }

  return ok;
}

template <class T> int TTriangles<T>::removeBadEdges(std::vector<std::pair<LINT,LINT>> &badedges,
  std::vector<std::pair<LINT,LINT>> &boundaryedges)
{
  int count = 0;

  std::set<LINT> excludenodes;
  edgesToNodes(badedges,excludenodes);

  std::set<LINT> boundarynodes;
  edgesToNodes(boundaryedges,boundarynodes);

  for (auto riter = excludenodes.rbegin(); riter != excludenodes.rend(); ++riter) 
  {
    // do not delete boundary nodes
    if (boundarynodes.find(*riter) == boundarynodes.end())
    {
      coords.erase(coords.begin() + (*riter));
      count++;
    }
  }

  return count;
}

template <class T> bool TTriangles<T>::makeNACA0012(LINT numX, LINT numZ, T span, int fitdegree)
{
  // rescale to -0.5, +0.5]
  std::vector<T> x,y;
  for (auto p : NACA0012xy<T>)
  {
    x.push_back(p.first - 0.5);
    y.push_back(p.second);
  }
 
  TJacobiPoly<T> f(0.0,0.5);

  bool res = f.fit(fitdegree,x,y,GAUSSINT_20);

  T acc = f.accuracy(x,y);

  if (res)
  {
    T DU = 2.0 / numX;
    T Zmin = -span * 0.5;
    T Zmax = +span * 0.5;
    T DZ = span / T(numZ);
    T Z0 = Zmin;

    for (int i = 0; i < numZ; i++)
    {
      T Z1 = Z0 + DZ;

      T U0 = -1.0;
      for (int j = 0; j < numX; j++)
      {
        T U1 = U0 + DU;
        LIMIT_MAX(U1,+1.0);

        T Y0 = f.getValue(U0);
        T Y1 = f.getValue(U1);

        if (j == 0)
        {
          Y0 = 0.0;
        }
        if (j == numX - 1)
        {
          Y1 = 0.0;
        }

        T X0 = U0 * 0.5;
        T X1 = U1 * 0.5;

        // upper surface
        addTri(TPoint<T>(X0,Y0,Z0),TPoint<T>(X1,Y1,Z0),TPoint<T>(X1,Y1,Z1),0.0,0.0,0.0,true);
        addTri(TPoint<T>(X0,Y0,Z0),TPoint<T>(X1,Y1,Z1),TPoint<T>(X0,Y0,Z1),0.0,0.0,0.0,true);

        // lower surface
        addTri(TPoint<T>(X1,-Y1,Z1),TPoint<T>(X1,-Y1,Z0),TPoint<T>(X0,-Y0,Z0),0.0,0.0,0.0,true);
        addTri(TPoint<T>(X0,-Y0,Z1),TPoint<T>(X1,-Y1,Z1),TPoint<T>(X0,-Y0,Z0),0.0,0.0,0.0,true);

        if (i == 0)
        {
          if (j == 0)
          {
            addTri(TPoint<T>(X0,-Y0,Z0),TPoint<T>(X1,-Y1,Z0),TPoint<T>(X1,Y1,Z0),0.0,0.0,0.0,true);
          } else if (j == numX - 1)
          {
            addTri(TPoint<T>(X0,-Y0,Z0),TPoint<T>(X1,-Y1,Z0),TPoint<T>(X0,Y0,Z0),0.0,0.0,0.0,true);
          } else
          {
            addTri(TPoint<T>(X0,-Y0,Z0),TPoint<T>(X1,-Y1,Z0),TPoint<T>(X1,Y1,Z0),0.0,0.0,0.0,true);
            addTri(TPoint<T>(X0,-Y0,Z0),TPoint<T>(X1,Y1,Z0),TPoint<T>(X0,Y0,Z0),0.0,0.0,0.0,true);
          }
        }

        if (i == numZ - 1)
        {
          if (j == 0)
          {
            addTri(TPoint<T>(X1,Y1,Z1),TPoint<T>(X1,-Y1,Z1),TPoint<T>(X0,-Y0,Z1),0.0,0.0,0.0,true);
          } else if (j == numX - 1)
          {
            addTri(TPoint<T>(X0,Y0,Z1),TPoint<T>(X1,-Y1,Z1),TPoint<T>(X0,-Y0,Z1),0.0,0.0,0.0,true);
          } else
          {
            addTri(TPoint<T>(X1,Y1,Z1),TPoint<T>(X1,-Y1,Z1),TPoint<T>(X0,-Y0,Z1),0.0,0.0,0.0,true);
            addTri(TPoint<T>(X0,Y0,Z1),TPoint<T>(X1,Y1,Z1),TPoint<T>(X0,-Y0,Z1),0.0,0.0,0.0,true);
          }
        }

        U0 += DU;
      }

      Z0 += DZ;
    }
  }

  return res;
}

template <class T> T TTriangles<T>::minEdge()
{
  T minedge = std::numeric_limits<T>::max();
  for (int i = 0; i < coords.size(); i += 3)
  {
    T e0 = !(coords[i + 1] - coords[i]);
    T e1 = !(coords[i + 2] - coords[i + 1]);
    T e2 = !(coords[i] - coords[i + 2]);

    minedge = std::min<T>(minedge,std::min<T>(e0,std::min<T>(e1,e2)));
  }

  return minEdge;
}

template <class T> void TTriangles<T>::makeQuad(TPoint<T> corners[4], LINT numU, LINT numV)
{
  for (int i = 0; i < numU; i++)
  {
    T U0 = T(i) / T(numU) * 2.0 - 1.0;
    T U1 = T(i + 1) / T(numU) * 2.0 - 1.0;
    for (int j = 0; j < numV; j++)
    {
      T V0 = T(j) / T(numV) * 2.0 - 1.0;
      T V1 = T(j + 1) / T(numV) * 2.0 - 1.0;

      TPoint<T> coords[4];
      coords[0] = rectCoord(corners,U0,V0);
      coords[1] = rectCoord(corners,U1,V0);
      coords[2] = rectCoord(corners,U1,V1);
      coords[3] = rectCoord(corners,U0,V1);

      T d0 = !(coords[0] - coords[2]);
      T d1 = !(coords[1] - coords[3]);

      if (d0 < d1)
      {
        addTri(coords[0],coords[1],coords[2],0.0);
        addTri(coords[0],coords[2],coords[3],0.0);
      } else
      {
        addTri(coords[0],coords[1],coords[3],0.0);
        addTri(coords[1],coords[2],coords[3],0.0);
      }
    }
  }
}

template <class T> void TTriangles<T>::makeTransform(TTransform<T> &transform)
{
  for (LINT i = 0; i < int(coords.size()); i++)
  {
    coords[i] = transform.applyTransform(coords[i]);
  }
}

template <class T> TPoint<T> TTriangles<T>::closestPoint(LINT faceNo, 
  const TPoint<T> &point, int &closestpos) const
{
  // corners
  std::array<TPoint<T>,3> corners = threeCorners(faceNo);

#if 1

  TPoint<T> p = tcad::closestPointOnTriangle<T>(point,corners[0],corners[1],corners[2]); 

  closestpos = CLOSEST_UNKNOWN;

  return p;

#else //!!! not working well

  // unit normal
  TPoint<T> normal = faceNormal(faceNo);

  // projection on plane
  TPoint<T> p = point - normal * (normal * (point - corners[0]));

  // edges
  TPoint<T> e01 = corners[1] - corners[0];
  TPoint<T> e12 = corners[2] - corners[1];
  TPoint<T> e20 = corners[0] - corners[2];

  // project on edge 01
  T E0 = ((corners[1] - p) ^ e12) * normal;
  if (E0 < 0.0) 
  {
    closestpos = CLOSEST_EDGE01;

    TPoint<T> e12n = +e12;
    p = corners[2] - e12n * (e12n * (corners[2] - p));

    if ((corners[1] - p) * e12 > 0.0) 
    {
      return corners[1];
    } else if ((corners[2] - p) * e12 < 0.0) 
    {
      return corners[2];
    } else 
    {
      return p;
    }
  }

  // project on edge 12
  T E1 = ((corners[2] - p) ^ e20) * normal;
  if (E1 < 0.0) 
  {
    closestpos = CLOSEST_EDGE12;

    TPoint<T> e20n = +e20;
    p = corners[0] - e20n * (e20n * (corners[0] - p));

    if ((corners[2] - p) * e20 > 0.0) 
    {
      return corners[2];
    } else if ((corners[0] - p) * e20 < 0.0) 
    {
      return corners[0];
    } else 
    {
      return p;
    }
  }

  // project on edge 20
  T E2 = ((corners[0] - p) ^ e01) * normal;
  if (E2 < 0.0) 
  {
    closestpos = CLOSEST_EDGE20;

    TPoint<T> e01n = +e01;
    p = corners[1] - e01n * (e01n * (corners[1] - p));

    if ((corners[0] - p) * e01 > 0.0) 
    {
      return corners[0];
    } else if ((corners[1] - p) * e01 < 0.0) 
    {
      return corners[1];
    } else 
    {
      return p;
    }
  }

  // inside triangle
  closestpos = CLOSEST_INSIDE;

  return p;

#endif
}

template <class T> bool TTriangles<T>::pointInsideFaceXY(LINT faceNo, const TPoint<T> &point, T tolerance) const
{
  std::array<TPoint<T>,3> c = threeCorners(faceNo);

  // signed distances
  T Z0 = ((+(c[1] - c[0])) ^ (point - c[0])).Z;
  T Z1 = ((+(c[2] - c[1])) ^ (point - c[1])).Z;
  T Z2 = ((+(c[0] - c[2])) ^ (point - c[2])).Z;

  return (sign(Z0) == sign(Z1)) && (sign(Z1) == sign(Z2));
}

template <class T> bool TTriangles<T>::pointInsideXY(const TPoint<T> &point, T tolerance) const
{
  // if point is among corners, it is inside
  for (int i = 0; i < coords.size(); i++)
  {
    T dist = !(coords[i] - point);
    if (dist < tolerance)
      return true;
  }

  for (int i = 0; i < numFaces(); i++)
  {
    if (pointInsideFaceXY(i,point,tolerance))
      return true;
  }

  return false;
}

template <class T> void TTriangles<T>::addArrow(TPoint<T> p, TPoint<T> velocity)
{
  // create two tris

  TPoint<T> pend = p + velocity;
  TPoint<T> dir = +velocity;
  T len = !velocity;
  T taillen = len * 0.05;
  TPoint<T> pdir0 = +(dir ^ TPoint<T>(0,0,1));
  TPoint<T> p0 = p + pdir0 * taillen;
  TPoint<T> p1 = p - pdir0 * taillen;
  TPoint<T> pdir1 = +(dir ^ pdir0);
  TPoint<T> p2 = p + pdir1 * taillen;
  TPoint<T> p3 = p - pdir1 * taillen;

  addTri(p0,p1,pend,0.0);
  addTri(p2,p3,pend,0.0);
}

template <class T> T TTriangles<T>::signedDist(LINT faceNo, const TPoint<T> &point) const
{
  TPoint<T> normal = faceNormal(faceNo);
  TPoint<T> centre = faceCentre(faceNo);
  TPlane<T> plane(normal,centre);

  // signed
  T dist = plane.distance(point);
  return dist;
}

template <class T> bool TTriangles<T>::intersectByPlane(TPlane<T> &plane, 
  std::vector<std::vector<TPoint<T>>> &lines, T tolerance, T parmtolerance,
  std::vector<std::vector<TPoint<T>>> *boundary)
{
  // return value
  bool ok = false;

  // no lines
  lines.clear();

  // intersection pieces each of two points
  std::vector<std::vector<TPoint<T>>> pieces;

  // parametric values for intersection points, X,Y - U,V 
  std::vector<TPoint<T>> UVintrs;

  bool makeboundaries = (boundary && !UVcorners.empty());

  if (makeboundaries)
  {
    for (LINT i = 0; i < numFaces(); i++)
    {
      std::array<TPoint<T>,3> corners = threeCorners(i);

      // UVcorners must be filled in TBaseSurface::createTriangles()
      std::array<TPoint<T>,3> uvcorners = UVcorners[i];

      std::vector<TPoint<T>> intrs;
      if (cutFaceByPlane(plane,i,intrs,tolerance) == 2)
      {
        TPoint<T> coord0 = barycentricCoord(corners,intrs[0]);
        TPoint<T> coord1 = barycentricCoord(corners,intrs[1]);

        // these will contain U,V in X,Y for every intersection point
        TPoint<T> uv0,uv1;
        for (int k = 0; k < 3; k++)
        {
          uv0 += uvcorners[k] * coord0.XYZW[k];
          uv1 += uvcorners[k] * coord1.XYZW[k];
        }

        // keep U,V for every intersection
        UVintrs.push_back(TPoint<T>(uv0.X,uv0.Y));
        intrs[0].W = T(UVintrs.size() - 1);
        UVintrs.push_back(TPoint<T>(uv1.X,uv1.Y));
        intrs[1].W = T(UVintrs.size() - 1);

        pieces.push_back(intrs);
      }
    }
  } else
  {
    for (LINT i = 0; i < numFaces(); i++)
    {
      std::vector<TPoint<T>> intrs;
      if (cutFaceByPlane(plane,i,intrs,tolerance) == 2)
      {
        pieces.push_back(intrs);
      }
    }
  }

  // order a curve from two-point pieces
  ok = curvesFromPieces(pieces,lines,tolerance,false,MAXEDGE_RATIO,true);

  if (makeboundaries)
  {
    for (int i = 0; i < int(lines.size()); i++)
    {
      boundary->push_back(std::vector<TPoint<T>>());
      for (int j = 0; j < int(lines[i].size()); j++)
      {
        boundary->back().push_back(TPoint<T>(UVintrs[ROUND(lines[i][j].W)].X,UVintrs[ROUND(lines[i][j].W)].Y));
      }
    }
  }

  return ok;
}

/** Intersect tris which are in one cell cellindex. */
template <class T> void intersectCells(TTriangles<T> *tris, TTriangles<T> *other, 
  // body to the left
  int bodyleft, LINT cellindex,
  std::vector<std::vector<LINT>> *celltris, int i0, int i1,
  std::vector<std::vector<LINT>> *ocelltris, int j0, int j1,
  std::vector<TPoint<T>> *centres, std::vector<TPoint<T>> *ocentres,
  // output :
  std::vector<std::pair<LINT,LINT>> *intersected, std::vector<TPoint<T>> *UVintrs,
  std::vector<std::pair<TPoint<T>,TPoint<T>>> *edges,
  T tolerance, T parmtolerance)
{
  if (i1 < i0 || j1 < j0)
    return;

  for (int i = i0; i <= i1; i++)
  {
    LINT index0 = (*celltris)[cellindex][i];

    TPoint<T> c = (*centres)[index0];

    std::array<TPoint<T>,3> corners = tris->threeCorners(index0);

    for (int j = j0; j <= j1; j++)
    {
      LINT index1 = (*ocelltris)[cellindex][j];

      // check by sizes
      TPoint<T> oc = (*ocentres)[index1];
      T d = !(oc - c);
      if (d > oc.W + c.W)
        continue;

      std::array<TPoint<T>,3> ocorners = other->threeCorners(index1);

      std::vector<TPoint<T>> intrs;
      if (intersectTriangleByTriangle(corners,ocorners,bool(bodyleft),intrs,tolerance,parmtolerance))
      {
        if (intrs.size() == 2)
        {
          if (UVintrs)
          {
            // UVcorners must be filled in TBaseSurface::createTriangles()
            std::array<TPoint<T>,3> uvcorners = tris->UVcorners[index0];
            std::array<TPoint<T>,3> ouvcorners = other->UVcorners[index1];

            TPoint<T> coord0 = barycentricCoord(corners,intrs[0]);
            TPoint<T> coord1 = barycentricCoord(corners,intrs[1]);
            TPoint<T> ocoord0 = barycentricCoord(ocorners,intrs[0]);
            TPoint<T> ocoord1 = barycentricCoord(ocorners,intrs[1]);

            // these will contain U,V in X,Y for every intersection point
            TPoint<T> uv0,uv1,ouv0,ouv1;
            for (int k = 0; k < 3; k++)
            {
              uv0 += uvcorners[k] * coord0.XYZW[k];
              uv1 += uvcorners[k] * coord1.XYZW[k];
              ouv0 += ouvcorners[k] * ocoord0.XYZW[k];
              ouv1 += ouvcorners[k] * ocoord1.XYZW[k];
            }

            // keep U,V for every intersection on both surfaces
            UVintrs->push_back(TPoint<T>(uv0.X,uv0.Y,ouv0.X,ouv0.Y));
            intrs[0].W = T(UVintrs->size() - 1);
            UVintrs->push_back(TPoint<T>(uv1.X,uv1.Y,ouv1.X,ouv1.Y));
            intrs[1].W = T(UVintrs->size() - 1);
          }

          edges->push_back(std::pair<TPoint<T>,TPoint<T>>(intrs[0],intrs[1]));

          if (intersected)
            intersected->push_back(std::pair<LINT,LINT>(index0,index1));
        }
      }
    }
  }
}

/** Intersect range of cells. */
template <class T> void intersectMultiCells(std::vector<LINT> *activecells, LINT cell0, LINT cell1,
  TTriangles<T> *tris, TTriangles<T> *other, int bodyleft,
  std::vector<std::vector<LINT>> *celltris, std::vector<std::vector<LINT>> *ocelltris,
  std::vector<TPoint<T>> *centres, std::vector<TPoint<T>> *ocentres,
  // output :
  std::vector<std::pair<LINT,LINT>> *intersected, std::vector<TPoint<T>> *UVintrs,
  std::vector<std::pair<TPoint<T>,TPoint<T>>> *edges,
  T tolerance, T parmtolerance)
{
  for (LINT i = cell0; i <= cell1; i++)
  {
    LINT index = (*activecells)[i];
    intersectCells(tris,other,bodyleft,index,
      celltris,0,int((*celltris)[index].size()) - 1,
      ocelltris,0,int((*ocelltris)[index].size()) - 1,
      centres,ocentres,intersected,UVintrs,edges,tolerance,parmtolerance);
  }
}

#if 0
//#ifdef USE_THREADS

/** Fill cells from i0 to i1 triangles. */
template <class T> void fillCellsPrim(TTriangles<T> *tris, int i0, int i1,
  OBackground<T> *cells,
  // output :
  std::vector<std::vector<LINT>> *celltristemp)
{
  celltristemp->resize(cells->numBackgroundCells());

  for (int i = i0; i <= i1; i++)
  {
    // important, do not remove
    std::array<TPoint<T>,8> box;
    tris->faceBox(i,box);

    for (int j = 0; j < 8; j++)
    {
      LINT index = cells->findCell(box[j]);
      assert(index >= 0);

    // cmutex.lock();
      celltristemp->at(index).push_back(i);
  //    celltristemp->at(index).insert(i);
    //  cmutex.unlock();
    }
  }
}

template <class T> void TTriangles<T>::fillCells(OBackground<T> &cells, std::vector<std::vector<LINT>> &celltris)
{
  celltris.clear();

  LINT numcells = cells.numBackgroundCells();
  int nfaces = int(numFaces());

  int numthreads = NUM_THREADS;
  LIMIT(numthreads,1,nfaces);

  std::vector<int> ranges;
  getRanges<T>(nfaces,numthreads,ranges);

  std::vector<std::thread> threads;
  std::vector<std::vector<std::vector<LINT>>> celltristempprim(numthreads);

  for (int t = 0; t < numthreads; t++)
  {
    int j1 = ranges[t];
    int j2 = ranges[t + 1] - 1;

    std::thread th;
    th = std::thread(fillCellsPrim<T>,this,j1,j2,&cells,&celltristempprim[t]);

    threads.push_back(std::move(th));
  }

  for (auto &th : threads) {     
    th.join();
  }

  // convert sets into vectors to divide for threading
  for (int i = 0; i < numcells; i++)
  {
    std::set<LINT> list;
    for (int j = 0; j < int(celltristempprim.size()); j++) // numthreads
    {
      for (int k = 0; k < int(celltristempprim[j][i].size()); k++)
        list.insert(celltristempprim[j][i][k]);
    }

    std::vector<LINT> slist(list.begin(),list.end());

    celltris.push_back(slist);
  }
}

#else

template <class T> void TTriangles<T>::fillCells(OBackground<T> &cells, std::vector<std::vector<LINT>> &celltris)
{
  celltris.clear();

  LINT numcells = cells.numBackgroundCells();
  LINT nfaces = numFaces();

  // temp set to fill with unique numbers
  std::vector<std::set<LINT>> celltristemp(numcells);

  for (LINT i = 0; i < nfaces; i++)
  {
#if 0
    // cell and 3x3x3 neighbours
    TPoint<T> centre = faceCentre(i);
    LINT index = cells.findCell(centre);
    assert(index >= 0);
    IPosition pos = cells.backCellIndexToPosition(index);

    // 26 neighbours
    std::vector<IPosition> centres;
    cells.getAllSameSizeNeighbours(pos,centres);

    // register central cell
    int ind = (int) cells.positionToBackCellIndex(pos);
    celltristemp[ind].insert(i);

    for (auto p : centres)
    {
      int ind = (int) cells.positionToBackCellIndex(p);
      celltristemp[ind].insert(i);
    }
#else
    // no looks like it is ok if any of background cell size is greater
    // then max triangle length; looks like all is fine, together with calculating
    // numbers of background cells in prepareCells()
    // not correct? 
    // important, do not remove
    std::array<TPoint<T>,8> box;
    faceBox(i,box);

    for (int j = 0; j < 8; j++)
    {
      LINT index = cells.findCell(box[j]);
      assert(index >= 0);

      celltristemp[index].insert(i);
    }
#endif
  }

  // convert sets into vectors to divide for threading
  for (int i = 0; i < int(celltristemp.size()); i++)
  {
    std::vector<LINT> list(celltristemp[i].begin(),celltristemp[i].end());
    celltris.push_back(list);
  }
}

#endif

template <class T> bool TTriangles<T>::prepareCells(TTriangles<T> &other, T maxedge,
  OBackground<T> &cells, std::vector<std::vector<LINT>> &celltris, std::vector<std::vector<LINT>> &ocelltris,
  std::vector<LINT> &activecells, TPoint<T> &UVmin, TPoint<T> &UVmax, 
  TPoint<T> &oUVmin, TPoint<T> &oUVmax, T parmtolerance, T expandcoef, bool debug, LINT maxcells)
{
  celltris.clear();
  ocelltris.clear();
  activecells.clear();

  // min/max of all triangles
  std::pair<TPoint<T>,TPoint<T>> mm0 = minmax();
  std::pair<TPoint<T>,TPoint<T>> mm1 = other.minmax();
  TPoint<T> min = pointMin(mm0.first,mm1.first);
  TPoint<T> max = pointMax(mm0.second,mm1.second);

  // extend
  extendMinMax(min,max,expandcoef); 
  TPoint<T> dmm = max - min;

  T tolerance = maxedge * parmtolerance;

  // no intersection possible
  if (dmm.X < tolerance || dmm.Y < tolerance || dmm.Z < tolerance)
    return false;

  // too many cells makes the whole construction very slow
  LINT kX = (LINT) (dmm.X / maxedge);
  LINT kY = (LINT) (dmm.Y / maxedge);
  LINT kZ = (LINT) (dmm.Z / maxedge);

  LINT n = kX * kY * kZ;
  if (n > maxcells)
  {
    T coef = pow(T(maxcells) / T(n),0.3333333);
    maxedge /= coef;

    kX = (LINT) (dmm.X / maxedge);
    kY = (LINT) (dmm.Y / maxedge);
    kZ = (LINT) (dmm.Z / maxedge);
  }

  // cells big enough for spacial partitioning to identify if two triangles
  // may intersect, they can if they have a node in the same cell only
  cells.init(min,max,kX,kY,kZ,8);

  // total number of cells
  LINT numcells = cells.numBackgroundCells();

  // now distribute all tris over cells
  fillCells(cells,celltris);
  other.fillCells(cells,ocelltris);

  // now distinguish cells which are (1) not empty (2) contain triangles from
  // both this and other triangles
  for (LINT i = 0; i < numcells; i++)
  {
    if (!celltris[i].empty() && !ocelltris[i].empty())
    {
      activecells.push_back(i);
    }
  }

//debugString(std::string("numcells ") + to_string(numcells) + 
//  std::string(" numactivecells ") + to_string(activecells.size())); 

  if (activecells.empty())
    return false;

  // report min/max parameters
  if (!parmMinMax(celltris,activecells,UVmin,UVmax))
    return false;
  if (!other.parmMinMax(ocelltris,activecells,oUVmin,oUVmax))
    return false;

  // slightly increase parm ranges
  assert(expandcoef >= 1.0);
  extendMinMaxUV<T>(UVmin,UVmax,expandcoef); 
  extendMinMaxUV<T>(oUVmin,oUVmax,expandcoef); 

  if (debug)
  {
    saveSTL("this.STL","TDCAD",false);
    other.saveSTL("other.STL","TDCAD",false);

    std::vector<std::array<TPoint<T>,8>> cellboxes;

    for (int i = 0; i < int(activecells.size()); i++)
    {
      int cellindex = int(activecells[i]);

      IPosition ipos = cells.backCellIndexToPosition(cellindex);
      std::array<TPoint<T>,8> cellcorners = cells.cell8RealCoordinates(ipos);

      cellboxes.push_back(cellcorners);
    }

    saveBoxesSTL(cellboxes,"active cells.STL","TDCAD",true);
  }

  return true;
}

template <class T> bool TTriangles<T>::parmMinMax(std::vector<std::vector<LINT>> &celltris, 
  std::vector<LINT> &activecells, TPoint<T> &min, TPoint<T> &max)
{
  if (UVcorners.empty())
    return false;
  if (activecells.empty())
    return false;

  bool inited = false;
  for (auto a : activecells)
  {
    for (auto i : celltris[a])
    {
      std::array<TPoint<T>,3> uvcorners = UVcorners[i];

      for (int k = 0; k < 3; k++)
      {
        if (!inited)
        {
          min = max = uvcorners[k];
          inited = true;
        } else
        {
          min = pointMin<T>(min,uvcorners[k]);
          max = pointMax<T>(max,uvcorners[k]);
        }
      }
    }
  }

  return true;
}

template <class T> bool TTriangles<T>::intersect(TTriangles<T> &other, int bodyleft,
  std::vector<std::vector<TPoint<T>>> &lines, T parmtolerance,
  std::vector<std::vector<TPoint<T>>> *boundary0,
  std::vector<std::vector<TPoint<T>>> *boundary1,
  int numthreads, T extendcoef, T maxedgecoef)
{
  // no lines
  lines.clear();
  if (boundary0)
    boundary0->clear();
  if (boundary1)
    boundary1->clear();

  // intersection pairs of points
  std::vector<std::pair<TPoint<T>,TPoint<T>>> edges;

  // parametric values for intersection points, X,Y - U,V for first surface,
  // Z,W - U,V for second surface
  std::vector<TPoint<T>> UVintrs;

  // make parametric boundaries
  bool makeboundaries = boundary0 && boundary1 && !UVcorners.empty() && !other.UVcorners.empty();

  // for collision test
  std::vector<TPoint<T>> centres,ocentres;
  getCentresAndRadii(centres);
  other.getCentresAndRadii(ocentres);

  // max tri size for cell size
  T minedge,maxedge;
  getEdgeMinMax(minedge,maxedge);
  T ominedge,omaxedge;
  other.getEdgeMinMax(ominedge,omaxedge);

  maxedge = std::max<T>(maxedge,omaxedge) * maxedgecoef; 

  // this tolerance below is only used to remove duplicate intersection points,
  // no other purpose
  T tolerance = maxedge * parmtolerance;

  // prepare cells for space partitioning
  OBackground<T> cells; 
  std::vector<std::vector<LINT>> celltris,ocelltris;
  std::vector<LINT> activecells;
  // parameter limits in active cells (where tris intersect)
  TPoint<T> UVmin,UVmax,oUVmin,oUVmax;

//debugString(std::string("max edge ") + to_string(maxedge,12) + 
//  std::string(" tolerance ") + to_string(tolerance,12)); 

  prepareCells(other,maxedge,cells,celltris,ocelltris,activecells,UVmin,UVmax,oUVmin,oUVmax,
    parmtolerance,extendcoef,print); 

  // use octree background cells for spacial partitioning...
#ifdef USE_SPACEPARTITIONING 
  
  // # active cells (which contain triangles from both groups)
  int numactive = int(activecells.size());

  if (numactive == 0)
    return false;

  // now we've got two plain lists of triangles for every cell

#ifndef USE_THREADS
  numthreads = 0;
#endif

#ifdef DEBUG_TRIS
  debugString(
    std::string("num threads = ") + to_string(numthreads) +
    std::string(" num cells = ") + to_string(numcells) +
    std::string(" active cells = ") + to_string(numactive));
#endif

  // no threads
  if (numthreads <= 1)
  {
    std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numactive);
    std::vector<std::vector<TPoint<T>>> tUVintrs(numactive);
    std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numactive);

    for (LINT i = 0; i < numactive; i++)
    {
      LINT index = activecells[i];

      intersectCells(this,&other,bodyleft,index,
        &celltris,0,int(celltris[index].size()) - 1,
        &ocelltris,0,int(ocelltris[index].size()) - 1,
        &centres,&ocentres,
        &intersected[i],makeboundaries ? &tUVintrs[i] : nullptr,
        &tedges[i],tolerance,parmtolerance);
    }

    int count = 0;

#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

    for (int t = 0; t < numactive; t++)
    {
      for (int k = 0; k < int(tedges[t].size()); k++)
      {
        // avoid inserting same intersected tris
        auto res = intrset.insert(intersected[t][k]);

        if (res.second)
        {
          if (makeboundaries)
          {
            UVintrs.push_back(tUVintrs[t][k * 2]);
            UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
          }

          std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
          edge.first.W = T(count++);
          edge.second.W = T(count++);
          edges.push_back(edge);
        }
      }
    }
  } else // num threads > 1
  {
    if (numactive == 1)
    {
  #ifdef DEBUG_TRIS
    debugString(
      std::string(" num active 1, active cell size = ") + 
      to_string(int(celltris[activecells[0]].size())) + " " +
      to_string(int(ocelltris[activecells[0]].size())));
  #endif

      std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numthreads);
      std::vector<std::vector<TPoint<T>>> tUVintrs(numthreads);
      std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numthreads);

      // single active cell
      LINT index = activecells[0];
      int ncells0 = int(celltris[index].size());
      int ncells1 = int(ocelltris[index].size());

      int ncells = std::max<int>(ncells0,ncells1);

      if (ncells < numthreads)
        numthreads = ncells;
      LIMIT_MIN(numthreads,1);

      // distribute over threads

      if (ncells0 > ncells1)
      {
        std::vector<std::thread> threads;

#if 1
        std::vector<int> ranges;
        getRanges<T>(ncells,numthreads,ranges);

        for (int t = 0; t < numthreads; t++)
        {
          int j1 = ranges[t];
          int j2 = ranges[t + 1] - 1;
#else
        int dt = int(ncells) / numthreads;
        for (int t = 0; t < numthreads; t++)
        {
          int j1 = t * dt;
          int j2 = (t + 1) * dt - 1;

          if (t == numthreads - 1)
            j2 = int(ncells) - 1;
#endif

          std::thread th;
          th = std::thread(intersectCells<T>,this,&other,bodyleft,index,
            &celltris,j1,j2,
            &ocelltris,0,ncells1 - 1,
            &centres,&ocentres,
            &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
            &tedges[t],tolerance,parmtolerance);

          threads.push_back(std::move(th));
        }

        for (auto &th : threads) {     
          th.join();
        }
      } else
      {
        std::vector<std::thread> threads;

#if 1
        std::vector<int> ranges;
        getRanges<T>(ncells,numthreads,ranges);

        for (int t = 0; t < numthreads; t++)
        {
          int j1 = ranges[t];
          int j2 = ranges[t + 1] - 1;
#else
        int dt = int(ncells) / numthreads;
        for (int t = 0; t < numthreads; t++)
        {
          int j1 = t * dt;
          int j2 = (t + 1) * dt - 1;

          if (t == numthreads - 1)
            j2 = int(ncells) - 1;
#endif

          std::thread th;
          th = std::thread(intersectCells<T>,this,&other,bodyleft,index,
            &celltris,0,ncells0 - 1,
            &ocelltris,j1,j2,
            &centres,&ocentres,
            &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
            &tedges[t],tolerance,parmtolerance);

          threads.push_back(std::move(th));
        }

        for (auto &th : threads) {     
          th.join();
        }
      }

      int count = 0;
#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

      for (int t = 0; t < numthreads; t++)
      {
        for (int k = 0; k < int(tedges[t].size()); k++)
        {
          // avoid inserting same intersected tris
          auto res = intrset.insert(intersected[t][k]);

          if (res.second)
          {
            if (makeboundaries)
            {
              UVintrs.push_back(tUVintrs[t][k * 2]);
              UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
            }

            std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
            edge.first.W = T(count++);
            edge.second.W = T(count++);
            edges.push_back(edge);
          }
        }
      }
    } else
    {
      std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numthreads);
      std::vector<std::vector<TPoint<T>>> tUVintrs(numthreads);
      std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numthreads);

      // distribute over threads
      std::vector<std::thread> threads;

#if 1
      std::vector<int> ranges;
      getRanges<T>(numactive,numthreads,ranges);

      for (int t = 0; t < numthreads; t++)
      {
        int j1 = ranges[t];
        int j2 = ranges[t + 1] - 1;
#else

      int dt = int(numactive) / numthreads;
      for (int t = 0; t < numthreads; t++)
      {
        int j1 = t * dt;
        int j2 = (t + 1) * dt - 1;

        if (t == numthreads - 1)
          j2 = int(numactive) - 1;
#endif

        std::thread th;
        th = std::thread(intersectMultiCells<T>,&activecells,j1,j2,this,&other,bodyleft,
          &celltris,&ocelltris,&centres,&ocentres,
          &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
          &tedges[t],tolerance,parmtolerance);

        threads.push_back(std::move(th));
      }

      for (auto &th : threads) {     
        th.join();
      }

      int count = 0;

#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

      for (int t = 0; t < numthreads; t++)
      {
        for (int k = 0; k < int(tedges[t].size()); k++)
        {
          // avoid inserting same intersected tris
          auto res = intrset.insert(intersected[t][k]);

          if (res.second)
          {
            if (makeboundaries)
            {
              UVintrs.push_back(tUVintrs[t][k * 2]);
              UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
            }

            std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
            edge.first.W = T(count++);
            edge.second.W = T(count++);
            edges.push_back(edge);
          }
        }
      }
    }
  } // num threads > 1

#else
  
  if (makeboundaries)
  {
    // take every face, intersect with 3 other edges
    for (LINT i = 0; i < numFaces(); i++)
    {
      TPoint<T> c = centres[i];

      std::array<TPoint<T>,3> corners = threeCorners(i);

      // UVcorners must be filled in TBaseSurface::createTriangles()
      std::array<TPoint<T>,3> uvcorners = UVcorners[i];

      for (LINT j = 0; j < other.numFaces(); j++)
      {
        TPoint<T> oc = ocentres[j];
        T d = !(oc - c);
        if (d > oc.W + c.W)
          continue;

        std::array<TPoint<T>,3> ocorners = other.threeCorners(j);
        // UVcorners must be filled in TBaseSurface::createTriangles()
        std::array<TPoint<T>,3> ouvcorners = other.UVcorners[j];

        std::vector<TPoint<T>> intrs;
        if (intersectTriangleByTriangle(corners,ocorners,intrs,tolerance,parmtolerance))
        {
          if (intrs.size() == 2)
          {
            TPoint<T> coord0 = barycentricCoord(corners,intrs[0]);
            TPoint<T> coord1 = barycentricCoord(corners,intrs[1]);
            TPoint<T> ocoord0 = barycentricCoord(ocorners,intrs[0]);
            TPoint<T> ocoord1 = barycentricCoord(ocorners,intrs[1]);

            // these will contain U,V in X,Y for every intersection point
            TPoint<T> uv0,uv1,ouv0,ouv1;
            for (int k = 0; k < 3; k++)
            {
              uv0 += uvcorners[k] * coord0.XYZW[k];
              uv1 += uvcorners[k] * coord1.XYZW[k];
              ouv0 += ouvcorners[k] * ocoord0.XYZW[k];
              ouv1 += ouvcorners[k] * ocoord1.XYZW[k];
            }

            // keep U,V for every intersection on both surfaces
            UVintrs.push_back(TPoint<T>(uv0.X,uv0.Y,ouv0.X,ouv0.Y));
            intrs[0].W = T(UVintrs.size() - 1);
            UVintrs.push_back(TPoint<T>(uv1.X,uv1.Y,ouv1.X,ouv1.Y));
            intrs[1].W = T(UVintrs.size() - 1);

            edges.push_back(std::pair<TPoint<T>,TPoint<T>>(intrs[0],intrs[1]));
          }
        }
      }
    }
  } else
  {
    // take every face, intersect with 3 other edges
    for (LINT i = 0; i < numFaces(); i++)
    {
      TPoint<T> c = centres[i];

      std::array<TPoint<T>,3> corners = threeCorners(i);

      for (LINT j = 0; j < other.numFaces(); j++)
      {
        TPoint<T> oc = ocentres[j];
        T d = !(oc - c);
        if (d > oc.W + c.W)
          continue;

        std::array<TPoint<T>,3> ocorners = other.threeCorners(j);

        std::vector<TPoint<T>> intrs;
        if (intersectTriangleByTriangle(corners,ocorners,intrs,tolerance,parmtolerance))
        {
          if (intrs.size() == 2)
          {
            edges.push_back(std::pair<TPoint<T>,TPoint<T>>(intrs[0],intrs[1]));
          }
        }
      }
    }  
  }

#endif

  // this tolerance must be big
  T bigtolerance = maxedge * MAXEDGE_RATIO; //!!!

  // order lines from pieces
  bool ok = makeUpCurves(edges,bigtolerance,lines,tolerance,true,true); 

  if (makeboundaries)
  {
    std::vector<std::vector<TPoint<T>>> newlines;

    for (int i = 0; i < int(lines.size()); i++)
    {
      newlines.push_back(std::vector<TPoint<T>>());
      boundary0->push_back(std::vector<TPoint<T>>());
      boundary1->push_back(std::vector<TPoint<T>>());
      for (int j = 0; j < int(lines[i].size()); j++)
      {
        // avoid duplicates
        TPoint<T> p = lines[i][j];
        int pointno = ROUND(lines[i][j].W);
        TPoint<T> uv0 = TPoint<T>(UVintrs[pointno].X,UVintrs[pointno].Y);
        TPoint<T> uv1 = TPoint<T>(UVintrs[pointno].Z,UVintrs[pointno].W);

        if (j > 0)
        {
          T d0 = !(uv0 - boundary0->back().back());
          T d1 = !(uv1 - boundary1->back().back());

          if (d0 > parmtolerance && d1 > parmtolerance)
          {
            newlines.back().push_back(p);
            boundary0->back().push_back(uv0);
            boundary1->back().push_back(uv1);
          }
        } else
        {
          newlines.back().push_back(p);
          boundary0->back().push_back(uv0);
          boundary1->back().push_back(uv1);
        }
      }
    }

    lines = newlines;
  }

  return ok;
}

template <class T> bool TTriangles<T>::intersect(TTriangles<T> &other, int bodyleft,
  std::vector<std::array<TPoint<T>,8>> &boxes,
  std::vector<std::array<TPoint<T>,8>> &oboxes,
  std::vector<std::vector<TPoint<T>>> &lines, T parmtolerance,
  std::vector<std::vector<TPoint<T>>> *boundary0,
  std::vector<std::vector<TPoint<T>>> *boundary1,
  int numthreads, T extentdcoef, T maxedgecoef)
{
  // no lines
  lines.clear();
  if (boundary0)
    boundary0->clear();
  if (boundary1)
    boundary1->clear();

  // intersection pairs of points
  std::vector<std::pair<TPoint<T>,TPoint<T>>> edges;

  // parametric values for intersection points, X,Y - U,V for first surface,
  // Z,W - U,V for second surface
  std::vector<TPoint<T>> UVintrs;

  // make parametric boundaries
  bool makeboundaries = boundary0 && boundary1 && !UVcorners.empty() && !other.UVcorners.empty();

  // for collision test
  std::vector<TPoint<T>> centres,ocentres;
  getCentresAndRadii(centres);
  other.getCentresAndRadii(ocentres);

  // max tri size for cell size
  T minedge,maxedge;
  getEdgeMinMax(minedge,maxedge);
  T ominedge,omaxedge;
  other.getEdgeMinMax(ominedge,omaxedge);

  maxedge = std::max(maxedge,omaxedge) * maxedgecoef; 
  minedge = std::min(minedge,ominedge);

  // this tolerance below is only used to remove duplicate intersection points,
  // no other purpose
  T tolerance = maxedge * parmtolerance;

  // use octree background cells for spacial partitioning...
#ifdef USE_SPACEPARTITIONING 

  // min/max of all triangles
  std::pair<TPoint<T>,TPoint<T>> mm0 = minmax();
  std::pair<TPoint<T>,TPoint<T>> mm1 = other.minmax();
  TPoint<T> min = pointMin(mm0.first,mm1.first);
  TPoint<T> max = pointMax(mm0.second,mm1.second);

  // extend
  extendMinMax(min,max,MINMAX_COEF);
  TPoint<T> dmm = max - min;

  // no intersection possible
  if (dmm.X < tolerance || dmm.Y < tolerance || dmm.Z < tolerance)
    return false;

  // cells big enough for spacial partitioning to identify if two triangles
  // may intersect, they can if they have a node in the same cell only
  OBackground<T> cells(min,max,(LINT) (dmm.X / maxedge),(LINT) (dmm.Y / maxedge),(LINT) (dmm.Z / maxedge),8);

  // total number of cells
  LINT numcells = cells.numBackgroundCells();

  // now distribute all tris over cells
  std::vector<std::set<LINT>> celltristemp(numcells);
  for (LINT i = 0; i < numFaces(); i++)
  {
    // important, do not remove
    std::array<TPoint<T>,8> box = boxes[i];

    for (int j = 0; j < 8; j++)
    {
      LINT index = cells.findCell(box[j]);
      assert(index >= 0);

      celltristemp[index].insert(i);
    }
  }

  std::vector<std::set<LINT>> ocelltristemp(numcells);
  for (LINT i = 0; i < other.numFaces(); i++)
  {
    // important, do not remove
    std::array<TPoint<T>,8> box = oboxes[i];

    for (int j = 0; j < 8; j++)
    {
      LINT index = cells.findCell(box[j]);
      assert(index >= 0);

      ocelltristemp[index].insert(i);
    }
  }

  // convert sets into vectors to divide for threading
  std::vector<std::vector<LINT>> celltris;
  std::vector<std::vector<LINT>> ocelltris;

  for (int i = 0; i < int(celltristemp.size()); i++)
  {
    std::vector<LINT> list(celltristemp[i].begin(),celltristemp[i].end());
    celltris.push_back(list);
  }

  for (int i = 0; i < int(ocelltristemp.size()); i++)
  {
    std::vector<LINT> list(ocelltristemp[i].begin(),ocelltristemp[i].end());
    ocelltris.push_back(list);
  }

  // now distinguish cells which are (1) not empty (2) contain triangles from
  // this and other triangles
  std::vector<LINT> activecells;
  for (LINT i = 0; i < numcells; i++)
  {
    if (!celltris[i].empty() && !ocelltris[i].empty())
    {
      activecells.push_back(i);
    }
  }
  int numactive = int(activecells.size());

  if (numactive == 0)
    return false;

  // now we've got two plain lists of triangles for every cell

#ifndef USE_THREADS
  numthreads = 0;
#endif

#ifdef DEBUG_TRIS
  debugString(
    std::string("num threads = ") + to_string(numthreads) +
    std::string(" num cells = ") + to_string(numcells) +
    std::string(" active cells = ") + to_string(numactive));
#endif

  // no threads
  if (numthreads <= 1)
  {
    std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numactive);
    std::vector<std::vector<TPoint<T>>> tUVintrs(numactive);
    std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numactive);

    for (LINT i = 0; i < numactive; i++)
    {
      LINT index = activecells[i];

      intersectCells(this,&other,bodyleft,index,
        &celltris,0,int(celltris[index].size()) - 1,
        &ocelltris,0,int(ocelltris[index].size()) - 1,
        &centres,&ocentres,
        &intersected[i],makeboundaries ? &tUVintrs[i] : nullptr,
        &tedges[i],tolerance,parmtolerance);
    }

    int count = 0;

#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

    for (int t = 0; t < numactive; t++)
    {
      for (int k = 0; k < int(tedges[t].size()); k++)
      {
        // avoid inserting same intersected tris
        auto res = intrset.insert(intersected[t][k]);

        if (res.second)
        {
          if (makeboundaries)
          {
            UVintrs.push_back(tUVintrs[t][k * 2]);
            UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
          }

          std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
          edge.first.W = T(count++);
          edge.second.W = T(count++);
          edges.push_back(edge);
        }
      }
    }
  } else // num threads > 1
  {
    if (numactive == 1)
    {
  #ifdef DEBUG_TRIS
    debugString(
      std::string(" num active 1, active cell size = ") + 
      to_string(int(celltris[activecells[0]].size())) + " " +
      to_string(int(ocelltris[activecells[0]].size())));
  #endif

      std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numthreads);
      std::vector<std::vector<TPoint<T>>> tUVintrs(numthreads);
      std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numthreads);

      // single active cell
      LINT index = activecells[0];
      int ncells0 = int(celltris[index].size());
      int ncells1 = int(ocelltris[index].size());

      int ncells = std::max<int>(ncells0,ncells1);

      if (ncells < numthreads)
        numthreads = ncells;
      LIMIT_MIN(numthreads,1);

      // distribute over threads

      if (ncells0 > ncells1)
      {
        std::vector<std::thread> threads;

#if 1
        std::vector<int> ranges;
        getRanges<T>(ncells,numthreads,ranges);

        for (int t = 0; t < numthreads; t++)
        {
          int j1 = ranges[t];
          int j2 = ranges[t + 1] - 1;
#else

        int dt = int(ncells) / numthreads;
        for (int t = 0; t < numthreads; t++)
        {
          int j1 = t * dt;
          int j2 = (t + 1) * dt - 1;
#endif

          if (t == numthreads - 1)
            j2 = int(ncells) - 1;

          std::thread th;
          th = std::thread(intersectCells<T>,this,&other,bodyleft,index,
            &celltris,j1,j2,
            &ocelltris,0,ncells1 - 1,
            &centres,&ocentres,
            &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
            &tedges[t],tolerance,parmtolerance);

          threads.push_back(std::move(th));
        }

        for (auto &th : threads) {     
          th.join();
        }
      } else
      {
        std::vector<std::thread> threads;

#if 1
        std::vector<int> ranges;
        getRanges<T>(ncells,numthreads,ranges);

        for (int t = 0; t < numthreads; t++)
        {
          int j1 = ranges[t];
          int j2 = ranges[t + 1] - 1;
#else

        int dt = int(ncells) / numthreads;
        for (int t = 0; t < numthreads; t++)
        {
          int j1 = t * dt;
          int j2 = (t + 1) * dt - 1;

          if (t == numthreads - 1)
            j2 = int(ncells) - 1;
#endif

          std::thread th;
          th = std::thread(intersectCells<T>,this,&other,bodyleft,index,
            &celltris,0,ncells0 - 1,
            &ocelltris,j1,j2,
            &centres,&ocentres,
            &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
            &tedges[t],tolerance,parmtolerance);

          threads.push_back(std::move(th));
        }

        for (auto &th : threads) {     
          th.join();
        }
      }

      int count = 0;
#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

      for (int t = 0; t < numthreads; t++)
      {
        for (int k = 0; k < int(tedges[t].size()); k++)
        {
          // avoid inserting same intersected tris
          auto res = intrset.insert(intersected[t][k]);

          if (res.second)
          {
            if (makeboundaries)
            {
              UVintrs.push_back(tUVintrs[t][k * 2]);
              UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
            }

            std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
            edge.first.W = T(count++);
            edge.second.W = T(count++);
            edges.push_back(edge);
          }
        }
      }
    } else
    {
      std::vector<std::vector<std::pair<TPoint<T>,TPoint<T>>>> tedges(numthreads);
      std::vector<std::vector<TPoint<T>>> tUVintrs(numthreads);
      std::vector<std::vector<std::pair<LINT,LINT>>> intersected(numthreads);

      // distribute over threads
      std::vector<std::thread> threads;

#if 1
      std::vector<int> ranges;
      getRanges<T>(numactive,numthreads,ranges);

      for (int t = 0; t < numthreads; t++)
      {
        int j1 = ranges[t];
        int j2 = ranges[t + 1] - 1;
#else

      int dt = int(numactive) / numthreads;
      for (int t = 0; t < numthreads; t++)
      {
        int j1 = t * dt;
        int j2 = (t + 1) * dt - 1;

        if (t == numthreads - 1)
          j2 = int(numactive) - 1;
#endif

        std::thread th;
        th = std::thread(intersectMultiCells<T>,&activecells,j1,j2,this,&other,bodyleft,
          &celltris,&ocelltris,&centres,&ocentres,
          &intersected[t],makeboundaries ? &tUVintrs[t] : nullptr,
          &tedges[t],tolerance,parmtolerance);

        threads.push_back(std::move(th));
      }

      for (auto &th : threads) {     
        th.join();
      }

      int count = 0;

#if 1 
    std::set<std::pair<LINT,LINT>> intrset;
#else //!!!!!! bug : first,second numbers from different triangles, (6,27) and (27,6) are not the same
    std::set<std::pair<LINT,LINT>,EdgeCompare> intrset;
#endif

      for (int t = 0; t < numthreads; t++)
      {
        for (int k = 0; k < int(tedges[t].size()); k++)
        {
          // avoid inserting same intersected tris
          auto res = intrset.insert(intersected[t][k]);

          if (res.second)
          {
            if (makeboundaries)
            {
              UVintrs.push_back(tUVintrs[t][k * 2]);
              UVintrs.push_back(tUVintrs[t][k * 2 + 1]);
            }

            std::pair<TPoint<T>,TPoint<T>> edge = tedges[t][k];
            edge.first.W = T(count++);
            edge.second.W = T(count++);
            edges.push_back(edge);
          }
        }
      }
    }
  } // num threads > 1

#else
  
  if (makeboundaries)
  {
    // take every face, intersect with 3 other edges
    for (LINT i = 0; i < numFaces(); i++)
    {
      TPoint<T> c = centres[i];

      std::array<TPoint<T>,3> corners = threeCorners(i);

      // UVcorners must be filled in TBaseSurface::createTriangles()
      std::array<TPoint<T>,3> uvcorners = UVcorners[i];

      for (LINT j = 0; j < other.numFaces(); j++)
      {
        TPoint<T> oc = ocentres[j];
        T d = !(oc - c);
        if (d > oc.W + c.W)
          continue;

        std::array<TPoint<T>,3> ocorners = other.threeCorners(j);
        // UVcorners must be filled in TBaseSurface::createTriangles()
        std::array<TPoint<T>,3> ouvcorners = other.UVcorners[j];

        std::vector<TPoint<T>> intrs;
        if (intersectTriangleByTriangle(corners,ocorners,intrs,tolerance,parmtolerance))
        {
          if (intrs.size() == 2)
          {
            TPoint<T> coord0 = barycentricCoord(corners,intrs[0]);
            TPoint<T> coord1 = barycentricCoord(corners,intrs[1]);
            TPoint<T> ocoord0 = barycentricCoord(ocorners,intrs[0]);
            TPoint<T> ocoord1 = barycentricCoord(ocorners,intrs[1]);

            // these will contain U,V in X,Y for every intersection point
            TPoint<T> uv0,uv1,ouv0,ouv1;
            for (int k = 0; k < 3; k++)
            {
              uv0 += uvcorners[k] * coord0.XYZW[k];
              uv1 += uvcorners[k] * coord1.XYZW[k];
              ouv0 += ouvcorners[k] * ocoord0.XYZW[k];
              ouv1 += ouvcorners[k] * ocoord1.XYZW[k];
            }

            // keep U,V for every intersection on both surfaces
            UVintrs.push_back(TPoint<T>(uv0.X,uv0.Y,ouv0.X,ouv0.Y));
            intrs[0].W = T(UVintrs.size() - 1);
            UVintrs.push_back(TPoint<T>(uv1.X,uv1.Y,ouv1.X,ouv1.Y));
            intrs[1].W = T(UVintrs.size() - 1);

            edges.push_back(std::pair<TPoint<T>,TPoint<T>>(intrs[0],intrs[1]));
          }
        }
      }
    }
  } else
  {
    // take every face, intersect with 3 other edges
    for (LINT i = 0; i < numFaces(); i++)
    {
      TPoint<T> c = centres[i];

      std::array<TPoint<T>,3> corners = threeCorners(i);

      for (LINT j = 0; j < other.numFaces(); j++)
      {
        TPoint<T> oc = ocentres[j];
        T d = !(oc - c);
        if (d > oc.W + c.W)
          continue;

        std::array<TPoint<T>,3> ocorners = other.threeCorners(j);

        std::vector<TPoint<T>> intrs;
        if (intersectTriangleByTriangle(corners,ocorners,intrs,tolerance,parmtolerance))
        {
          if (intrs.size() == 2)
          {
            edges.push_back(std::pair<TPoint<T>,TPoint<T>>(intrs[0],intrs[1]));
          }
        }
      }
    }  
  }

#endif

  // this tolerance must be big
  T bigtolerance = maxedge * MAXEDGE_RATIO;

  // order lines from edges
  bool ok = makeUpCurves(edges,bigtolerance,lines,tolerance,true,true,false); 

#if 0 //!!!
  bool print = false; 

  if (print)
  {
    saveSTL("this.STL","TDCAD",true);
    other.saveSTL("other.STL","TDCAD",true);
  }
#endif

#if 0
  bool print = false;

  if (print)
  {
    other.saveFaceSTL(19388,"19388.STL","TDCAD",false);
    saveFaceSTL(824,"824.STL","TDCAD",false);
    saveFaceSTL(826,"826.STL","TDCAD",false);
    saveFaceSTL(827,"827.STL","TDCAD",false);
    saveFaceSTL(828,"828.STL","TDCAD",false);
    saveFaceSTL(829,"829.STL","TDCAD",false);
    saveFaceSTL(834,"834.STL","TDCAD",false);

    for (int i = 0; i < int(activecells.size()); i++)
    {
      int cellindex = int(activecells[i]);

      IPosition ipos = cells.backCellIndexToPosition(cellindex);
      std::array<TPoint<T>,8> cellcorners = cells.cell8RealCoordinates(ipos);

      saveBoxSTL(cellcorners,"cell" + to_string(cellindex) + ".STL","TDCAD",false);
    }
  }
#endif

  if (makeboundaries)
  {
    std::vector<std::vector<TPoint<T>>> newlines;

    for (int i = 0; i < int(lines.size()); i++)
    {
      newlines.push_back(std::vector<TPoint<T>>());
      boundary0->push_back(std::vector<TPoint<T>>());
      boundary1->push_back(std::vector<TPoint<T>>());
      for (int j = 0; j < int(lines[i].size()); j++)
      {
        // avoid duplicates
        TPoint<T> p = lines[i][j];
        int pointno = ROUND(lines[i][j].W);
        TPoint<T> uv0 = TPoint<T>(UVintrs[pointno].X,UVintrs[pointno].Y);
        TPoint<T> uv1 = TPoint<T>(UVintrs[pointno].Z,UVintrs[pointno].W);

        if (j > 0)
        {
          T d0 = !(uv0 - boundary0->back().back());
          T d1 = !(uv1 - boundary1->back().back());

          if (d0 > parmtolerance && d1 > parmtolerance)
          {
            newlines.back().push_back(p);
            boundary0->back().push_back(uv0);
            boundary1->back().push_back(uv1);
          }
        } else
        {
          newlines.back().push_back(p);
          boundary0->back().push_back(uv0);
          boundary1->back().push_back(uv1);
        }
      }

//!!!!!! incorrect      removeDuplicates(newlines.back(),true,parmtolerance);
    }

    lines = newlines;
  }

  return ok;
}

template <class T> TPoint<T> TTriangles<T>::getCentre() const
{
  TPoint<T> centre(0,0,0);

  if (numFaces())
  {
    for (int i = 0; i < numFaces(); i++)
    {
      centre += faceCentre(i);
    }

    centre /= T(numFaces());
  }

  return centre;
}

template <class T> T TTriangles<T>::faceArea(LINT faceNo) const
{
  std::array<TPoint<T>,3> c = threeCorners(faceNo);

  TPoint<T> v01 = c[1] - c[0];
  TPoint<T> v12 = c[2] - c[1];
                           
  T area = !(v01 ^ v12) * T(0.5);
  return area;
}

template <class T> T TTriangles<T>::area() const
{
  T value = 0.0;

  for (int i = 0; i < numFaces(); i++)
  {
    value += faceArea(i);
  }

  return value;
}

template <class T> TPoint<T> TTriangles<T>::centre() const
{
  TPoint<T> value = 0.0;
  T totalarea = 0.0;

  for (int i = 0; i < numFaces(); i++)
  {
    T area = faceArea(i);
    totalarea += area;

    value += faceCentre(i) * area;
  }

  if (totalarea > TOLERANCE(T))
  {
    value = value / totalarea;
  }

  return value;
}

template <class T> bool TTriangles<T>::getBoundaryNodes(std::vector<std::vector<LINT>> &ilines, T tolerance,
  LINT maxlinelength)
{
  // return value
  bool ok = false;

  // lines are cleared
  ilines.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance); 
  }

  // triangles around edges
  std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> edgeTris;
  getEdgeTris(edgeTris);

  // triangles around every corner
  std::vector<std::vector<LINT>> cornerTris;
  getCornerTris(cornerTris);

  // busy edges
  std::set<std::pair<LINT,LINT>,EdgeCompare> busy;

  // find starting hanging edge
  std::pair<LINT,LINT> startedge;
  if (!findFreeEdge(edgeTris,busy,startedge))
    return false;

  // make line of node numbers
  std::vector<LINT> iline;
  iline.push_back(startedge.first);
  iline.push_back(startedge.second);

  busy.insert(startedge);

  do {
    // take tris around node iline.back()
    LINT node0,node1;
    if (getBoundaryNodesAround(iline.back(),cornerTris,edgeTris,node0,node1))
    {
      if (node0 == iline[iline.size() - 2])
      {
        busy.insert(std::pair<LINT,LINT>(iline.back(),node1));
        if (iline.size() >= maxlinelength) 
        {
          ilines.push_back(iline);
          break;
        }
        iline.push_back(node1);
      } else
      {
        busy.insert(std::pair<LINT,LINT>(iline.back(),node0));
        if (iline.size() >= maxlinelength)
        {
          ilines.push_back(iline);
          break;
        }
        iline.push_back(node0); 
      }
    } else
    {
      // restart
      ilines.push_back(iline);

      if (findFreeEdge(edgeTris,busy,startedge))
      {
        iline.clear();

        iline.push_back(startedge.first);
        iline.push_back(startedge.second);
        busy.insert(startedge);
      } else
      {
        // ok not set
        break;
      }
    }

    if (iline.back() == iline.front())
    {
      ilines.push_back(iline);
      ok = true;
      break;
    }
  } while (true);

  return ok;
}

template <class T> bool TTriangles<T>::getBoundaryNodesAround(LINT node, std::vector<std::vector<LINT>> &cornerTris, 
  std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> &edgeTris, 
  LINT &node0, LINT &node1)
{
  // tris around the node
  std::vector<LINT> tris = cornerTris[node];

  node0 = node1 = -1;
  for (int i = 0; i < int(tris.size()); i++)
  {
    std::pair<LINT,LINT> edges[3];
    getFaceEdges(tris[i],edges);

    bool done = false;

    for (int j = 0; j < 3; j++)
    {
      // hanging edge
      if (edgeTris[edges[j]].size() == 1 && (edges[j].first == node || edges[j].second == node))
      {
        if (node0 < 0)
        {
          node0 = (edges[j].first == node) ? edges[j].second : edges[j].first;
        } else
        {
          node1 = (edges[j].first == node) ? edges[j].second : edges[j].first;
          if (node1 != node0)
            return true;
        }
      }
    }
  }

  return (node0 >= 0) && (node1 >= 0) && (node1 != node0);
}

template <class T> void TTriangles<T>::indexLinesToNodes(std::vector<std::vector<LINT>> &ilines,
  std::vector<std::vector<TPoint<T>>> &lines)
{
  lines.clear();

  for (int i = 0; i < int(ilines.size()); i++)
  {
    lines.push_back(std::vector<TPoint<T>>());
    for (int j = 0; j < int(ilines[i].size()); j++)
    {
      lines.back().push_back(coords[ilines[i][j]]);
    }
  }
}

template <class T> void TTriangles<T>::deleteFace(LINT faceNo)
{
  corners.erase(corners.begin() + faceNo * 3,corners.begin() + (faceNo + 1) * 3);
}

template <class T> bool TTriangles<T>::checkSliver(bool fix)
{
  // test for correct node numbering
  bool ok = true;

  std::vector<int> badtris;
  for (int i = 0; i < corners.size(); i += 3)
  {
    if (corners[i] == corners[i + 1] || corners[i] == corners[i + 2] || corners[i + 1] == corners[i + 2])
    {
      badtris.push_back(i / 3);
      ok = false;
    }
  }

  if (fix && !badtris.empty())
  {
    for (int i = int(badtris.size()) - 1; i >= 0; i--)
    {
      deleteFace(badtris[i]);
    }
  }

  return ok;
}

/** Connect two-point pieces into a closed line. */
template <class T> bool TTriangles<T>::edgesIntoCurves(std::vector<std::pair<TPoint<T>,TPoint<T>>> &edges,
  std::vector<std::vector<TPoint<T>>> &lines, T tolerance)
{
  if (edges.empty())
    return false;

  bool ok = makeUpCurves(edges,tolerance,lines,tolerance,true,true);

  return ok;
}

template <class T> bool TTriangles<T>::getBoundaryPoints(std::vector<TPoint<T>> &boundary, T tolerance)
{
  // lines are cleared
  boundary.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance); 
  }

  // triangles around edges
  std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> edgeTris;
  getEdgeTris(edgeTris);

  // free edges
  for (auto &e : edgeTris)
  {
    if (e.second.size() == 1)
    {
      TPoint<T> v0 = coords[e.first.first];
      TPoint<T> v1 = coords[e.first.second];

      boundary.push_back(v0);
      boundary.push_back(v1);
    }
  }

  return true;
}

template <class T> bool TTriangles<T>::getEdgeMinMax(T &min, T &max)
{
  if (numFaces() < 1)
    return false;

  min = std::numeric_limits<T>::max();
  max = -std::numeric_limits<T>::max();
  for (int i = 0; i < numFaces(); i++)
  {
    std::array<TPoint<T>,3> c = threeCorners(i);

    T e0 = !(c[1] - c[0]);
    T e1 = !(c[2] - c[1]);
    T e2 = !(c[0] - c[2]);

    min = std::min<T>(min,std::min<T>(e0,std::min<T>(e1,e2)));
    max = std::max<T>(max,std::max<T>(e0,std::max<T>(e1,e2)));
  }

  return true;
}

template <class T> bool TTriangles<T>::getEdgeMinMax(TPoint<T> &dmin, TPoint<T> &dmax)
{
  if (numFaces() < 1)
    return false;

  dmin.X = dmin.Y = dmin.Z = std::numeric_limits<T>::max();
  dmax.X = dmax.Y = dmax.Z = -std::numeric_limits<T>::max();
  for (int i = 0; i < numFaces(); i++)
  {
    std::array<TPoint<T>,3> c = threeCorners(i);

    TPoint<T> c01min = pointMin<T>(c[0],c[1]);
    TPoint<T> c01max = pointMax<T>(c[0],c[1]);
    TPoint<T> mmin = pointMin<T>(c01min,c[2]);
    TPoint<T> mmax = pointMax<T>(c01max,c[2]);
    TPoint<T> d = mmax - mmin;

    dmin = pointMin<T>(dmin,d);
    dmax = pointMax<T>(dmax,d);
  }

  return true;
}

template <class T> bool TTriangles<T>::getBoundary(std::vector<std::vector<TPoint<T>>> &boundary, T tolerance)
{
  // return value
  bool ok = false;

  // lines are cleared
  boundary.clear();

  // make unique node numbering
  if (!duplicatesExcluded())
  {
    buildConnectivityArray(tolerance); 
  }

  // triangles around edges
  std::map<std::pair<LINT,LINT>,std::vector<LINT>,EdgeCompare> edgeTris;
  getEdgeTris(edgeTris);

  // free edges
  std::vector<std::pair<TPoint<T>,TPoint<T>>> edges;
  for (auto &e : edgeTris)
  {
    std::vector<TPoint<T>> edge;
    TPoint<T> v0 = coords[e.first.first];
    TPoint<T> v1 = coords[e.first.second];

    if (e.second.size() == 1)
    {
      edges.push_back(std::pair<TPoint<T>,TPoint<T>>(v0,v1));
    }
  }

  ok = edgesIntoCurves(edges,boundary,tolerance);

  return ok;
}

template <class T> inline void TTriangles<T>::getFaceCorners(LINT faceNo, LINT &i0, LINT &i1, LINT &i2)
{
  i0 = corners[faceNo * 3 + 0];
  i1 = corners[faceNo * 3 + 1];
  i2 = corners[faceNo * 3 + 2];
}

template <class T> inline void TTriangles<T>::getFaceEdges(LINT faceNo, std::pair<LINT,LINT> edges[3])
{
  LINT i0,i1,i2;
  getFaceCorners(faceNo,i0,i1,i2);
  edges[0].first = i0;
  edges[0].second = i1;
  edges[1].first = i1;
  edges[1].second = i2;
  edges[2].first = i2;
  edges[2].second = i0;
}

template <class T> void TTriangles<T>::getFaceEdges(LINT faceNo, std::pair<TPoint<T>,TPoint<T>> pedges[3])
{
  std::pair<LINT,LINT> edges[3];
  getFaceEdges(faceNo,edges);

  for (int i = 0; i < 3; i++)
  {
    pedges[i].first = coords[edges[i].first];
    pedges[i].second = coords[edges[i].second];
  }
}

template <class T> int TTriangles<T>::cutFaceByPlane(TPlane<T> &plane, LINT faceNo, 
  std::vector<TPoint<T>> &intrs, T tolerance)
{
  intrs.clear();

  std::pair<TPoint<T>,TPoint<T>> pedges[3];
  getFaceEdges(faceNo,pedges);

  for (int i = 0; i < 3; i++)
  {
    TPoint<T> p0 = pedges[i].first;
    TPoint<T> p1 = pedges[i].second;

    TPoint<T> I;
    T U = 0.5;
    if (plane.segmentIntersect(p0,p1,&I,&U,tolerance)) 
    {
      intrs.push_back(I);
    }
  }

  removeDuplicates(intrs,true,tolerance); // true is correct here

  // important : set correct orientation of intersection curve : part to the right is
  // thrown off
  if (intrs.size() == 2)
  {
    TPoint<T> normal = faceNormal(faceNo);
    TPoint<T> d = intrs[1] - intrs[0];
    TPoint<T> cross = d ^ normal;

    if (!(cross > plane.normal))
    {
      std::reverse(intrs.begin(),intrs.end());
    }
  }

  return int(intrs.size());
}

template <class T> void TTriangles<T>::getCentresAndRadii(std::vector<TPoint<T>> &centres, T Rcoef)
{
  for (LINT i = 0; i < numFaces(); i++)
  {
    T R = 0.0;
    TPoint<T> centre = faceCentre(i,&R);
    centre.W = R * Rcoef;

    centres.push_back(centre);
  }
}

/** Delete triangles. */
template <class T> void deleteTriangles(std::vector<TTriangles<T> *> &triangles)
{
  for (int i = 0; i < int(triangles.size()); i++)
  {
    DELETE_CLASS(triangles[i]);
  }

  triangles.clear();
}

/** Subdivide triangle, get barycentric coordinates of small tris. */
template <class T> void subdivideTriangle(int numdivisions, std::vector<std::array<TPoint<T>,3>> &barcoords)
{
  // starting from E2 = 0 (opposite to node 2)
  // bottom to top
  for (int i = 0; i < numdivisions; i++)
  {
    T dE2 = 1.0 / T(numdivisions);
    T E2 = T(i) * dE2;

    // left to right
    for (int j = 0; j < numdivisions - i; j++)
    {
      T dE1 = 1.0 / T(numdivisions);
      T E1 = T(j) * dE1;

      array<TPoint<T>,3> corners = {barycentricE0(E1,E2),barycentricE0(E1 + dE1,E2),barycentricE0(E1,E2 + dE2)};
      barcoords.push_back(corners);

      if (j < numdivisions - i - 1)
      {
        array<TPoint<T>,3> corners = {barycentricE0(E1 + dE1,E2),barycentricE0(E1 + dE1,E2 + dE2),barycentricE0(E1,E2 + dE2)};
        barcoords.push_back(corners);
      }
    }
  }
}

/** Subdivide triangle for inner points with step. Not very good, as the number of
  points is constant along E2 == const lines. It should be something like in the 
  above subdivideTriangle(). tris and subtris are for debugging. */
template <class T> void makeTrianglePoints(std::array<TPoint<T>,3> &coords, T size, 
  std::vector<TPoint<T>> &points, TTriangles<T> *tris = nullptr, TTriangles<T> *subtris = nullptr)
{
  T len01 = !(coords[1] - coords[0]);
  T len12 = !(coords[2] - coords[1]);
  T len20 = !(coords[0] - coords[2]);

  // actual coordinates used for division
  std::array<TPoint<T>,3> c;

  // side 01 is smallest, do nothing
  if (len01 <= len12 && len01 <= len20)
  {
    c = coords;
  } else if (len12 <= len01 && len12 <= len20)
  {
    // 12 smallest, shift to make 01 smallest
    c[0] = coords[1];
    c[1] = coords[2];
    c[2] = coords[0];
  } else
  {
    // 20 smallest, shift to make 01 smallest
    c[0] = coords[2];
    c[1] = coords[0];
    c[2] = coords[1];
  }

  // now c contains side 01 as the smallest
  T lenU = !(c[1] - c[0]);
  TPoint<T> d02 = c[2] - c[0];
  TPoint<T> d12 = c[2] - c[1];
  T lenV = std::max<T>(!d02,!d12);

  // #divisions along 0-1 and from 0-1 side
  int divsU = int(lenU / size) + 1;
  int divsV = int(lenV / size) + 1;

  // leave the last point c[2]
  for (int i = 0; i < divsV; i++)
  {
    T V = T(i) / T(divsV);
    TPoint<T> p0 = c[0] + d02 * V;
    TPoint<T> p1 = c[1] + d12 * V;
    TPoint<T> dp = p1 - p0;

    for (int j = 0; j <= divsU; j++)
    {
      T U = T(j) / T(divsU);
      TPoint<T> p = p0 + dp * U;

      points.push_back(p);
    }
  }

  points.push_back(c[2]);

  if (tris)
  {
    tris->addTri(coords[0],coords[1],coords[2],0.0);
  }
  if (subtris)
  {
    int count = 0;
    for (int i = 0; i < divsV - 1; i++)
    {
      for (int j = 0; j < divsU; j++)
      {
        TPoint<T> p0 = points[count];
        TPoint<T> p1 = points[count + 1];
        TPoint<T> p2 = points[count + divsU + 2];
        TPoint<T> p3 = points[count + divsU + 1];
        subtris->addTri(p0,p1,p3,0.0);
        subtris->addTri(p1,p2,p3,0.0);
        count++;
      }
      count++;
    }

    for (int j = 0; j < divsU; j++)
    {
      TPoint<T> p0 = points[count];
      TPoint<T> p1 = points[count + 1];
      TPoint<T> p2 = points.back();
      subtris->addTri(p0,p1,p2,0.0);
      count++;
    }
    count++;
    // very last point 2
    count++;

    assert(count == int(points.size()));
  }
}

/** Divide all triangles which contain p0->p1 side. Every time this side is found, 
  this triangle is deleted and two new added. */
template <class T> void divideTriSides(std::vector<std::array<TPoint<T>,3>> &tris, 
  TPoint<T> p0, TPoint<T> p1, T tolerance = PARM_TOLERANCE)
{
  TPoint<T>::setTolerance(tolerance);

  TPoint<T> pm = (p0 + p1) * 0.5;
  for (int i = int(tris.size()) - 1; i >= 0; i--)
  {
    TPoint<T> v0 = tris[i][0];
    TPoint<T> v1 = tris[i][1];
    TPoint<T> v2 = tris[i][2];

    if (((v0 == p0) && (v1 == p1)) || ((v0 == p1) && (v1 == p0)))
    {
      tris.push_back({v0,pm,v2});
      tris.push_back({pm,v1,v2});
      tris.erase(tris.begin() + i);
    } else if (((v1 == p0) && (v2 == p1)) || ((v1 == p1) && (v2 == p0))) 
    {
      tris.push_back({v1,pm,v0});
      tris.push_back({pm,v2,v0});
      tris.erase(tris.begin() + i);
    } else if (((v2 == p0) && (v0 == p1)) || ((v2 == p1) && (v0 == p0))) 
    {
      tris.push_back({v2,pm,v1});
      tris.push_back({pm,v0,v1});
      tris.erase(tris.begin() + i);
    }
  }
}

/** Make triangles from a closed countour by ear cutting (clipping). 
  It is suppposed to work on parametric coordinates in XY plane. 
  loop is considered to be closed but the last point is NOT the same as the 
  start point (but one point before). 
  edgelen define a desirable triangle edge length, the best results are achieved
  when this length is close to the mean length of loop segments. Set edglen to 
  -1.0 to compute it as average of loop segments. */
template <class T> bool triangulate(std::vector<TPoint<T>> &loop, std::vector<std::array<TPoint<T>,3>> &triangles, 
  T edgelen = -1.0, T sliverAR = 0.1, T tolerance = PARM_TOLERANCE)
{
  // nothing to do
  if (loop.size() < 3) 
    return false;

  if (edgelen <= 0.0)
  {
    T min,max;
    segmentLenMinMax<T>(loop,min,max,nullptr,nullptr,&edgelen);
  }

  // make copy of contour
  std::vector<TPoint<T>> tempcontour = loop;

  // divide
  bool ok = true;

  do {
    int point = -1;
    TPoint<T> p0,p1,p2;
    T angle;
    if (getSharpestPoint(tempcontour,point,p0,p1,p2,angle,tolerance))
    {
      // to avoid sliver tris

      // p1 is middle point (second in trangle)
      TPoint<T> dp = p2 - p0;
      T len = !dp;

      // check number one : does 0->2 intersect existing contour?
      // if yes, make the angle sides twice smaller
      int numintrs0 = numLoopIntersectionsXY<T>(tempcontour, 
        p0,p2,-1,tolerance);

      int numintrs1 = numTriIntersectionsXY(triangles, 
        p0,p1,-tolerance); // negative tolerance : skip segment ends (triangle side ends)

      bool intersected = numintrs0 > 4 || numintrs1 > 0;

      // if more than 2, it is a problem, so insert two additional points
      // to make both sides twice smaller
      if (intersected)
      {
        tempcontour.insert(tempcontour.begin() + point + 1,(p1 + p2) * 0.5);
        tempcontour.insert(tempcontour.begin() + point,(p0 + p1) * 0.5);

        // divide in two halves those tris who has one of the two sides
        divideTriSides<T>(triangles,p1,p2,tolerance);
        divideTriSides<T>(triangles,p0,p1,tolerance);

        continue;
      }

      // # tris to add
      int numdivs = int(len / edgelen);
      LIMIT_MIN(numdivs,1); 

      // remove old point
      tempcontour.erase(tempcontour.begin() + point);
      int pre = prev<int>(int(tempcontour.size()),point);

      // triangle AR, there may be lots of them in case
      // LIMIT_MIN(numpoints,X); in flattenLoop() if X > 2. It must be normally 2.
      T len0 = !(p0 - p1);
      T len2 = !(p2 - p1);
      T AR = (len2 > len0) ? (len0 / len2) : (len2 / len0);
      if (AR < sliverAR)
        numdivs = 1;

      // pure ear cutting if not "IMPROVE"
#ifndef IMPROVE_TESSTRIS
      numdivs = 1;
#endif

      // generate all segments to check for intersections

      // these are points which make "top" triangle sides (numdivs two-point segments)
      std::vector<TPoint<T>> toppoints;

      toppoints.push_back(p0);
      for (int i = 0; i < numdivs; i++)
      {
        // two top points
        TPoint<T> pp2 = p0 + dp * T(i + 1) / T(numdivs);

#ifndef IMPROVE_TESSTRIS
        T coef2 = edgelen / !(pp2 - p1);
#else
        T coef2 = 1.0;
#endif

        if (i == numdivs - 1)
          coef2 = 1.0;

        pp2 = p1 + (pp2 - p1) * coef2;

        toppoints.push_back(pp2);
      }

      assert(int(toppoints.size()) == numdivs + 1);

      // check if new point does not protrude through other side of the current contour;
      // only segment with number point can be intersected

      // check "top" segments
      if (numdivs > 1)
      {
        for (int i = 0; i < int(toppoints.size()) - 1; i++)
        {
          TPoint<T> pp0 = toppoints[i];
          TPoint<T> pp2 = toppoints[i + 1];

          // check intersections with current contour
          int numitrs = numLoopIntersectionsXY<T>(tempcontour, 
            pp0,pp2,pre,tolerance);

          int max = (i == 0 || i == int(toppoints.size()) - 2) ? 1 : 0;

          if (numitrs > max)
          {
            numdivs = 1;
            break; 
          }

          // check intersections with all existing triangles
          int numintrs1 = numTriIntersectionsXY(triangles, 
            pp0,pp2,-tolerance); // negative tolerance : skip segment ends (triangle side ends)

          if (numintrs1 > 0)
          {
            numdivs = 1;
            break; 
          }
        }
      }

      // check "ray" segments (triangle sides)
      if (numdivs > 1)
      {
        for (int i = 0; i < int(toppoints.size()); i++)
        {
          TPoint<T> pp0 = toppoints[i];

          // check intersections with current contour
          int numitrs = numLoopIntersectionsXY<T>(tempcontour, 
            p1,pp0,pre,tolerance);

          int max = (i == 0 || i == int(toppoints.size()) - 1) ? 1 : 0;

          if (numitrs > max)
          {
            numdivs = 1;
            break; 
          }

          // check intersections with all existing triangles
          int numintrs1 = numTriIntersectionsXY(triangles, 
            p1,pp0,-tolerance); // negative tolerance : skip segment ends (triangle side ends)

          if (numintrs1 > 0)
          {
            numdivs = 1;
            break; 
          }
        }
      }

      for (int i = 0; i < numdivs; i++)
      {
        TPoint<T> pp0 = p0 + dp * T(i) / T(numdivs);
        TPoint<T> pp2 = p0 + dp * T(i + 1) / T(numdivs);

        T coef0 = edgelen / !(pp0 - p1);
        T coef2 = edgelen / !(pp2 - p1);

        if (numdivs == 1)
        {
        } else
        {
          if (i == 0)
          {
            pp2 = p1 + (pp2 - p1) * coef2;
          } else if (i == numdivs - 1)
          {
            pp0 = p1 + (pp0 - p1) * coef0;
          } else
          {
            pp0 = p1 + (pp0 - p1) * coef0;
            pp2 = p1 + (pp2 - p1) * coef2;
          }
        }

        triangles.push_back({pp0,p1,pp2});
//
//{
//TTriangles<T> trs(triangles);
//trs.saveSTL(DEBUG_DIR + "temp.stl","face",false);
//savePointsIgesD(tempcontour,DEBUG_DIR + "tempcont.iges",1,8);
//int hshshhs = 0;
//}

        if (i < numdivs - 1)
          tempcontour.insert(tempcontour.begin() + point + i,pp2);
      }

      if (tempcontour.size() == 3)
      {
//{
//TTriangles<T> trs;
//trs.addTri(tempcontour[0],tempcontour[1],tempcontour[2],tolerance);
//trs.saveSTL(DEBUG_DIR + "temp1.STL","face",false);
//int hshshhs = 0;
//}

        triangles.push_back({tempcontour[0],tempcontour[1],tempcontour[2]});
        break;
      }
    } else
    {
      //ok = false;
      break;
    }
  } while (tempcontour.size() >= 3 && ok);

  return ok;
}

template <class T> bool TTriangles<T>::triangulate(std::vector<TPoint<T>> &loop,  
  T edgelen, T sliverAR, T tolerance)
{
  std::vector<std::array<TPoint<T>,3>> tris;
  if (tcad::triangulate(loop,tris,edgelen,sliverAR,tolerance))
  {
    for (auto &t : tris)
    {
      addTri(t[0],t[1],t[2]);
    }
    return true;
  } else
  {
    return false;
  }
}

//TTriangles<T> trs(triangles);
//trs.saveSTL(DEBUG_DIR + "temp.STL","face",false);
//
//int hshshhs = 0;

//{
//TTriangles<T> trs;
//trs.addTri((p0 + p1) * 0.5,p1,(p1 + p2) * 0.5,tolerance);
//trs.saveSTL(DEBUG_DIR + "temptri.stl","face",false);
//
//savePointsIgesD(tempcontour,DEBUG_DIR + "tempcont0.iges",1,8);
//
//int hshshhs = 0;
//}

template <class T> int TTriangles<T>::segIntersectAll(const TPoint<T> &point0, const TPoint<T> &point1, 
  T &U, TPoint<T> &intersection, TPoint<T> &normal, bool &backfaced, const T parmtolerance)
{
  for (int i = 0; i < int(numFaces()); i++)
  {
    std::array<TPoint<T>,3> c = threeCorners(i);

    backfaced = false;
    bool bf = false;
    bool ok = segTriIntersectMT(point0,point1,c,U,intersection,parmtolerance,&bf);

    if (ok)
    {
      normal = +((c[1] - c[0]) ^ (c[2] - c[0]));
      backfaced = bf;
      return i;
    }
  }

  return -1;
}

template <class T> void TTriangles<T>::refine(const T fraction, TTriangles &newtris,
  T parmtolerance)
{
  for (LINT i = 0; i < numFaces(); i++)
  {
    auto corners = threeCorners(i);

    std::vector<std::array<TPoint<T>,3>> subtris;
    refineTriangle(corners[0],corners[1],corners[2],fraction,subtris,parmtolerance);

    for (auto &t : subtris)
    {
      newtris.addTri(t[0],t[1],t[2],0.0);
    }
  }
}

}

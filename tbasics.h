/**
BSD 2-Clause License

Copyright (c) 2025, Andrey Kudryavtsev (andrewkoudr@hotmail.com)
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

/*******************************************************************************

  Templated CAD
      
  Types and some basic macros are here.

*******************************************************************************/

#pragma once

#include <limits>
#include <cmath>
#include <vector>
#include <assert.h>

namespace tcad {

// undefined
#define NOT_DEFINED -1
#ifndef NOT_FOUND
#define NOT_FOUND NOT_DEFINED
#endif

// useful macros
#define LIMIT(x,xmin,xmax) if (x < xmin) x = xmin; if (x > xmax) x = xmax
#define LIMIT_MIN(x,xmin) if (x < xmin) x = xmin
#define LIMIT_MAX(x,xmax) if (x > xmax) x = xmax

// instead of std::clamp()
template <typename T> T clamp(T x, T xmin, T xmax)
{
  if (x < xmin) 
    return xmin;
  if (x > xmax) 
    return xmax;
  return x;
}

//===== Tolerances =============================================================

// tolerance
#define TOLERANCE(T) std::numeric_limits<T>::epsilon() * static_cast<T>(1000.0)

// parametric tolerance
#define PARM_TOLERANCE 0.0000001 

// round
#define ROUND(x)  (int) (floor(x + .5))
#define ROUND_LINT(x)  (LINT) (floor(x + .5))

// Bezier segment node position for a quarter of circle
#define BEZIER_CIRCLECOEF 0.551915024494

//===== PI - associated ========================================================

#ifndef M_PI
  #define M_PI    3.14159265358979323846
#endif

#ifndef PI05
  #define PI05 (M_PI * 0.5)
#endif

#ifndef PI20
  #define PI20 (M_PI * 2.0)
#endif

#ifndef PI10
  #define PI10 M_PI
#endif

// radians to degrees
#ifndef PCI
  #define PCI (180.0 / M_PI)
#endif

// degrees to radians
#ifndef CPI
  #define CPI (M_PI / 180.0)
#endif

// swap
#define SWAP(T,x1,x2) { T temp = x1; x1 = x2; x2 = temp; }

// LINT is always 64-bit
#define LINT long long int

// spline : do not try interpolation if a number of points is greater
// (slow and very probably bad solution - checked by residuals)
#define MAX_SPLINEINTERPOLATIONPOINTS 1500

// delete an instance of class
#define DELETE_CLASS(class_inst) if (class_inst) { delete class_inst; class_inst = nullptr; }

// deallocate
#define FREE(mem) if (mem) { free(mem); mem = nullptr; }; 

// default b-spline
#define SPLINE_DEGREE 3

// in some places, parmtolerance is divided by number of segments
//#define DYNAMIC_PARMTOLERANCE

// tolerance is taken as total segment (cut) length times abs value of this coefficient
// if negative in parameters passed
#define DYNAMIC_TOLERANCE
// 0.001 and 0.0001 work, this is average
#define DYNAMIC_TOLERANCECOEF -0.00055

// Important : place to output debug files
#define DEBUG_DIR std::string("C:/AndrewK/MyProjects2/temp/")

// default number of points used for output, linearisation etc.
#define MANY_POINTS 501

// default number of points for surface intersections etc.
#define MANY_POINTS2D 101 

// default number of points for volumes
#define MANY_POINTS3D 51 

// Max number of points for a piece of boundary
#define MAX_BOUNDPOINTS 201

// Default divisions for one piece (of 4) of boundary. 1000 or 400 create display problems in Rhino.
#define NUM_BOUNDARYDIVS (MAX_BOUNDPOINTS - 1) 

// use space partitioning for speed
#define USE_SPACEPARTITIONING

// use threading for speed
#define USE_THREADS

// default number of threads
#define NUM_THREADS 8

// partition is part of threading
#ifdef USE_THREADS
  #ifndef USE_SPACEPARTITIONING
    #define USE_SPACEPARTITIONING
  #endif
#endif

// use SIMD
//#define USE_SIMD

// Min number of points for an export curve
#define EXPORT_MINPOINTS 8

// Coefficient for min/max expansion
#define MINMAX_COEF 1.01

// Coefficient for cell expansion in space partitioning
#define MAXEDGE_COEF 1.1

// Big "closest to" bigtolerance in fractions of edge size
#define MAXEDGE_RATIO 0.1

// Max number of cells for space partitioning; more cells increase memory consumtion
// and decrease CPU load and vice versa
#define MAX_CELLS 10000

// Number of cycles to refine and decrease number of triangles for surface intersection
#define PREINTR_CYCLES 6

// Number of cycles to refine triangles for surface intersection
#define INTR_CYCLES 8

// "Big" tolerance (gaps between intersection lines) to control triangle mesh refinement.
// This defines the accuracy of linearisation in intersection process
#define BIGTOLERANCE_COEF 100.0

// Max number of triangle subdivisions during intersections
#define MAX_TRISUBDIVS 3

// Max number of triangles during intersections (not to refine any further)
#define MAX_TRIS 100000

// Replace 4-corner boundary cutout by replacing this face by the coutout piece and setting
// full boundary for such a face. 
//!!! Does not work for all cases.
//#define REPLACE_TRIMBYFACES

// Make brep coutouts over outer loops cutout from other faces
#define CUTOUT_WITHLOOPS

// Improve triangle shapes during ear clipping tesselations
#define IMPROVE_TESSTRIS

// Use Möller–Trumbore segment-triangle intersection algorithm (total code ~20% faster)
#define USE_MOLLERTRUMBORE

// DO NOT SET. Check Möller–Trumbore segment-triangle intersection code
//#define CHECK_MOLLERTRUMBORE

}


# This is the top level CMake file for the SCOREC build
cmake_minimum_required(VERSION 3.10)
project(simLandIceMeshGen VERSION 0.0.1 LANGUAGES CXX C)

enable_testing()
include(GNUInstallDirs)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

option(USE_SIMMODSUITE "Enable SimModSuite support" ON)

if(USE_SIMMODSUITE)
  find_package(SimModSuite MODULE REQUIRED)
  message(STATUS "Building with SimModSuite support")
else()
  message(STATUS "Building without SimModSuite support")
endif()

find_package(BLAS REQUIRED)

find_package(Omega_h REQUIRED)

find_package(Kokkos REQUIRED)

if(USE_SIMMODSUITE)
  find_package(netCDF CONFIG REQUIRED)
endif()

add_library(splineInterp splineInterpolation.cc BSpline.cc BSpline2d.cc Expression.cc PolyNomial.cc)
target_link_libraries(splineInterp PRIVATE BLAS::BLAS Omega_h::omega_h)

add_library(modelGen2d modelGen2d.cc geomReaders.cc)
target_include_directories(modelGen2d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(modelGen2d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/Quadtree/include)
target_link_libraries(modelGen2d PRIVATE splineInterp Omega_h::omega_h)

add_library(splineKokkos2D INTERFACE)
target_link_libraries(splineKokkos2D INTERFACE Kokkos::kokkos)


set(testDataDir ${CMAKE_CURRENT_SOURCE_DIR}/contour_test_data)

if(USE_SIMMODSUITE)
  add_library(simModelGen2d simModelGen2d.cc netcdfWriter.cc)
  target_include_directories(simModelGen2d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
  target_include_directories(simModelGen2d PUBLIC ${SIMMODSUITE_INCLUDE_DIR})
  target_link_libraries(simModelGen2d PRIVATE ${SIMMODSUITE_LIBS})
  target_link_libraries(simModelGen2d PRIVATE splineInterp modelGen2d)
  target_link_libraries(simModelGen2d PRIVATE netCDF::netcdf)
  target_compile_definitions(simModelGen2d PRIVATE USE_SIMMODSUITE)

  function(addExe name)
    add_executable(${name} ${name}.cc)
    target_link_libraries(${name} PRIVATE simModelGen2d Omega_h::omega_h)
  endfunction()

  addExe(generate2dModel)
  addExe(generate2dModelFromMesh)
  install(TARGETS generate2dModel generate2dModelFromMesh
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

  add_test(NAME simModelGen2dFromMesh_thwaites
    COMMAND ./generate2dModelFromMesh ${testDataDir}/thwaites_basal_effectiveStrain.osh thwaites 1 100 100 "km")
  set_tests_properties(simModelGen2dFromMesh_thwaites PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 27")
  add_test(NAME simModelGen2d_gis
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/gis_inner.msh,order=0,units=m
      --contour file=${testDataDir}/gis_outer.msh,order=1,units=m
      gis 1 100 100 1)
  set_tests_properties(simModelGen2d_gis PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 1043(.|\n)*mesh faces in surface: 293696"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_ais
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/ais_inner.vtk,order=0,units=m
      --contour file=${testDataDir}/ais_outer.vtk,order=1,units=m
      ais 1 100 100 1)
  set_tests_properties(simModelGen2d_ais PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 571(.|\n)*mesh faces in surface: 216199"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_gis_failIfCleaned
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/gis_inner.msh,order=0,units=m,fail-if-cleaned
      --contour file=${testDataDir}/gis_outer.msh,order=1,units=m,fail-if-cleaned
      gis_failIfCleaned 1 100 100 1)
  set_tests_properties(simModelGen2d_gis_failIfCleaned PROPERTIES
    WILL_FAIL TRUE)

  add_test(NAME simModelGen2d_gis_domainBoundary
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/gis_domain_boundary.vtk,order=0,units=m,fail-if-cleaned
      gis_domain_boundary 1 100 100 0)
  set_tests_properties(simModelGen2d_gis_domainBoundary PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 125")

  add_test(NAME simModelGen2d_gis_noBbox
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/gis_noBbox.vtk,order=0,units=m
      gis_noBbox 1 100 100 1)
  set_tests_properties(simModelGen2d_gis_noBbox PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 310(.|\n)*mesh faces in surface: 118736"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_gis_boundaryTriangles
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/gis_inner.vtk,order=0,units=m
      --contour file=${testDataDir}/gis_boundary_triangles.vtk,order=1,units=m,boundary-triangles
      gis_boundaryTriangles 1 100 100 1)

  add_test(NAME simModelGen2d_oneSquare_jig
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/oneSquare.msh,order=0,units=km
      one_jig 1e-6 100 100 1)
  set_tests_properties(simModelGen2d_oneSquare_jig PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 4(.|\n)*mesh faces in surface: 280"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_twoSquares_jig
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/twoSquares_inner.msh,order=0,units=km
      --contour file=${testDataDir}/twoSquares_outer.msh,order=1,units=km
      two_jig 1e-6 100 100 1)
  set_tests_properties(simModelGen2d_twoSquares_jig PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 8(.|\n)*mesh faces in surface: 268"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_oneSquare_vtk
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/oneSquare.vtk,order=0,units=km
      one_vtk 1e-6 120 30 1)
  set_tests_properties(simModelGen2d_oneSquare_vtk PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 4(.|\n)*mesh faces in surface: 280"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_twoSquares_vtk
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/twoSquares_inner.vtk,order=0,units=km
      --contour file=${testDataDir}/twoSquares_outer.vtk,order=1,units=km
      two_vtk 1e-6 120 30 1)
  set_tests_properties(simModelGen2d_twoSquares_vtk PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 8(.|\n)*mesh faces in surface: 268"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME simModelGen2d_oval_vtk
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/oval_inner.vtk,order=0,units=km
      --contour file=${testDataDir}/oval_outer.vtk,order=1,units=km
      oval 1e-8 120 120 1)
  set_tests_properties(simModelGen2d_oval_vtk PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 6")

  # an open arc embedded in the face bounded by a square: 4 square + 3 arc
  # model vertices, 4 square + 2 arc model edges, one face
  add_test(NAME simModelGen2d_squareWithArc_vtk
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/squareWithArc_arc.vtk,order=0,units=km,open
      --contour file=${testDataDir}/squareWithArc_outer.vtk,order=1,units=km
      squareWithArc 1e-6 120 30 1)
  set_tests_properties(simModelGen2d_squareWithArc_vtk PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 7(.|\n)*Number of edges in model: 6(.|\n)*Number of faces in model: 1(.|\n)*mesh faces in surface"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  # the 'open' flag must match the file's connectivity
  add_test(NAME simModelGen2d_squareWithArc_missingOpenFlag
    COMMAND ./generate2dModel
      --contour file=${testDataDir}/squareWithArc_arc.vtk,order=0,units=km
      --contour file=${testDataDir}/squareWithArc_outer.vtk,order=1,units=km
      squareWithArc_missingOpenFlag 1e-6 120 30 0)
  set_tests_properties(simModelGen2d_squareWithArc_missingOpenFlag PROPERTIES
    WILL_FAIL TRUE)
endif()

add_library(curveReader curveReader.cc)
target_include_directories(curveReader PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
if(USE_SIMMODSUITE)
  addExe(testCreateEdges)
  target_link_libraries(testCreateEdges PRIVATE curveReader)

  add_test(NAME curve4277
    COMMAND ./testCreateEdges ${testDataDir}/testCurve4277.csv curve4277)
  set_tests_properties(curve4277 PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 3(.|\n)*Number of edges in model: 3"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME curve1293
    COMMAND ./testCreateEdges ${testDataDir}/testCurve1293.csv curve1293)
  set_tests_properties(curve1293 PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 2(.|\n)*Number of edges in model: 2"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME curve1655
    COMMAND ./testCreateEdges ${testDataDir}/testCurve1655.csv curve1655)
  set_tests_properties(curve1655 PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 2(.|\n)*Number of edges in model: 2"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME intersection2339_2344
    COMMAND ./testCreateEdges
    ${testDataDir}/testIntersectionEdge2339Edge2344.csv
    intersection2339_2344)

  add_test(NAME edge522
    COMMAND ./testCreateEdges ${testDataDir}/testEdge522.csv edge522)
  set_tests_properties(edge522 PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 4(.|\n)*Number of edges in model: 4"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME dblMdlVtx
    COMMAND ./testCreateEdges ${testDataDir}/testDoubleMdlVtx.csv dblMdlVtx)
  set_tests_properties(dblMdlVtx PROPERTIES
    PASS_REGULAR_EXPRESSION "Number of vertices in model: 3(.|\n)*Number of edges in model: 3"
    FAIL_REGULAR_EXPRESSION "SimModSuite error caught")

  add_test(NAME fjord
    COMMAND ./testCreateEdges ${testDataDir}/fjord.csv fjord)

  addExe(testSplineFitting)
  target_link_libraries(testSplineFitting PRIVATE curveReader splineInterp)
  
  add_test(NAME testSplineFitting_straight_edge
           COMMAND ./testSplineFitting ${testDataDir}/testCurveStraightLine.csv 9)
  add_test(NAME testSplineFitting_edge_2pts
           COMMAND ./testSplineFitting ${testDataDir}/testCurve2pts.csv 1)
  add_test(NAME testSplineFitting_single_edge
           COMMAND ./testSplineFitting ${testDataDir}/testCurveSplineFitting.csv 12.2685)
  add_test(NAME testSplineFitting_sine_edge
           COMMAND ./testSplineFitting ${testDataDir}/testCurveSineSegment.csv 10.24227846)
  add_test(NAME testSplineFitting_gisCurve1_edge
           COMMAND ./testSplineFitting ${testDataDir}/gisCurve1.csv 22.8891)
  add_test(NAME testSplineFitting_gisCurve3_edge
           COMMAND ./testSplineFitting ${testDataDir}/gisCurve3.csv 20.669088)
endif()

# Create function for executables that only use curveReader and modelGen2d (no SimModSuite)
function(addCurveExe name)
  add_executable(${name} ${name}.cc)
  target_link_libraries(${name} PRIVATE curveReader modelGen2d)
endfunction()

# Build curve-only executables when SimModSuite is disabled
addCurveExe(testOnCurve)
add_test(NAME onCurve_edge522
  COMMAND ./testOnCurve ${testDataDir}/testEdge522.csv 4 0 150)

addCurveExe(testDiscoverTopo)
add_test(NAME testDiscoverTopo_dblMdlVtx
  COMMAND ./testDiscoverTopo ${testDataDir}/testDoubleMdlVtxWBbox.csv)
add_test(NAME testDiscoverTopo_L11pts
  COMMAND ./testDiscoverTopo ${testDataDir}/L_11pts.csv)
set_tests_properties(testDiscoverTopo_L11pts PROPERTIES
  PASS_REGULAR_EXPRESSION "number of model vertices: 3")
# open arc: both ends and the corner are model vertices
add_test(NAME testDiscoverTopo_openArc
  COMMAND ./testDiscoverTopo ${testDataDir}/squareWithArc.csv open)
set_tests_properties(testDiscoverTopo_openArc PROPERTIES
  PASS_REGULAR_EXPRESSION "number of model vertices: 3")

#TEST FOR BSPLINEKOKKOS2D CONSTRUCTOR
add_executable(testSplineKokkos2DBase testSplineKokkos2DBase.cpp)
target_link_libraries(testSplineKokkos2DBase PRIVATE splineInterp curveReader modelGen2d splineKokkos2D Kokkos::kokkos)
add_test(NAME testSplineKokkos2DStraightEdge
  COMMAND ./testSplineKokkos2DBase ${testDataDir}/testCurveStraightLine.csv 9)
add_test(NAME testSplineKokkos2D2Pts
  COMMAND ./testSplineKokkos2DBase ${testDataDir}/testCurve2pts.csv 1)
add_test(NAME testSplineKokkos2DSingleEdge
  COMMAND ./testSplineKokkos2DBase ${testDataDir}/testCurveSplineFitting.csv 12.2685)

#TEST FOR BSPLINEKOKKOS2D 1ST DERIVATIVE
add_executable(testKokkos2D1stDeriv testKokkos2D1stDeriv.cpp)
target_link_libraries(testKokkos2D1stDeriv PRIVATE splineInterp curveReader modelGen2d splineKokkos2D Kokkos::kokkos)
add_test(NAME testDeriv2DStraightEdge
  COMMAND ./testKokkos2D1stDeriv ${testDataDir}/testCurveStraightLine.csv 9)
add_test(NAME testDeriv2D2Pts
  COMMAND ./testKokkos2D1stDeriv ${testDataDir}/testCurve2pts.csv 1)
add_test(NAME testDeriv2DSingleEdge
  COMMAND ./testKokkos2D1stDeriv ${testDataDir}/testCurveSplineFitting.csv 12.2685)

#TEST FOR BSPLINEKOKKOS2D 2ND DERIVATIVE
add_executable(testKokkos2D2ndDeriv testKokkos2D2ndDeriv.cpp)
target_link_libraries(testKokkos2D2ndDeriv PRIVATE splineInterp curveReader modelGen2d splineKokkos2D Kokkos::kokkos)
add_test(NAME test2NDDeriv2DStraightEdge
  COMMAND ./testKokkos2D2ndDeriv ${testDataDir}/testCurveStraightLine.csv 9)
add_test(NAME test2NDDeriv2D2Pts
  COMMAND ./testKokkos2D2ndDeriv ${testDataDir}/testCurve2pts.csv 1)
add_test(NAME test2NDDerive2DSingleEdge
  COMMAND ./testKokkos2D2ndDeriv ${testDataDir}/testCurveSplineFitting.csv 12.2685)


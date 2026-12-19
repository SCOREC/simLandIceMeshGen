#include "BSplineKokkos2D.h"
#include "makeScalingTestData.h"
#include <Kokkos_Core.hpp>
#include <Kokkos_Random.hpp>
#include <vector>

#include "curveReader.h"
#include <cassert>
#include <fstream>
#include <iostream>
#include <math.h>
#include <numeric>
#include <string>

using ExecutionSpace = Kokkos::DefaultExecutionSpace;
using MemSpace = ExecutionSpace::memory_space;

int main(int argc, char *argv[]) {
  int retVal = 0;
  if (argc != 7) {
    std::cerr
        << "Input arguments: <number of splines> <average number of points per "
           "spline> <number of para coords to evaluate> <uniform distribution "
           "or gaussian distribution> <output file name(file type must be "
           ".csv)> <disable serial: yes or no>"
        << std::endl;
    retVal = 1;
    return retVal;
  }
  Kokkos::initialize(argc, argv);
  {
    const double EPSILON = 1e-11;
    // Creating Scaling Data
    // Using Kokkos timer to keep track of time elapsed
    Kokkos::Timer timer;
    const int numSplines = std::atoi(argv[1]);
    const int ptsPerSpline = std::atoi(argv[2]);
    //Each spline must have at least 2 points
    if (ptsPerSpline < 2) {
      std::cerr << "Each spline should have at least 2 points" << std::endl;
      retVal = 1;
      return retVal;
    }
    std::string mode = argv[4];
    const std::string outFile = argv[5];
    std::string disableSerial = argv[6];
    //Check for correct file format
    if (outFile.substr(outFile.size() - 4, outFile.size()) != ".csv") {
      std::cerr << "Output file provided is not a csv" << std::endl;
      return 1;
    }
    //Keep track of the individual spline size if in Gaussian mode
    std::vector<int> gaussianSplineSize(numSplines);
    Kokkos::View<int *, MemSpace> gaussianSplines("gaussian spline sizes",
                                                  numSplines);
    int numpts = 0;
    if (mode == "gaussian") {
      // Create a gaussian distribution based on the number of splines specified
      // Stddev should exclude creating splines with just 2 pts if possible
      // Currently, the stddev is set based on the 65-95-99.7 rule
      // Should we allow user defined stddev?
      Kokkos::Random_XorShift64_Pool<> randPool(13717);
      double mean = ptsPerSpline * 1.0;
      double stddev = (ptsPerSpline > 3) ? (ptsPerSpline - 3.0) / 3 : (1.0) / 3;
      Kokkos::parallel_for(
          "sampling gaussian distr", numSplines, KOKKOS_LAMBDA(const int i) {
            auto gen = randPool.get_state();
            int res = gen.normal(mean, stddev);
            //Check if we have at least 2 pts per spline
            gaussianSplines(i) = (res < 2) ? 2 : res;
            randPool.free_state(gen);
          });
      // Copy to host
      auto gsMirror = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),
                                                          gaussianSplines);
      for (int i = 0; i < gsMirror.extent(0); i++) {
        gaussianSplineSize[i] = gsMirror(i);
        numpts += gaussianSplineSize[i];
      }
    } else {
      // Uniform number of points per spline
      numpts = numSplines * ptsPerSpline;
      // Since it is not Gaussian mode, deallocate the gaussianSplines view
      gaussianSplines = Kokkos::View<int *, MemSpace>();
    }
    Kokkos::View<double*[2], MemSpace> pts = makeCircle(1000.0, 2000.0, 5000000.0, numpts);
    double dataGenTime = timer.seconds();

    // Copy the result to vectors for serial initialization
    auto ptsMirror =
        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pts);
    //Kokkos::deep_copy(ptsMirror, pts);
    std::vector<double> ptsX(ptsMirror.extent(0)),
        ptsY(ptsMirror.extent(0));
    for (int i = 0; i < ptsMirror.extent(0); i++) {
      ptsX[i] = ptsMirror(i, 0);
      ptsY[i] = ptsMirror(i, 1);
    }
    double dataCopyTime = timer.seconds();
    timer.reset();
    //Deallocate the circle points, they will not be used for the rest of the experiment
    pts = Kokkos::View<double*[2], MemSpace>();

    // Initializing Serial BSpline, divide the given points into correct number
    // of splines to initialize A vector that holds all the BSpline2d created
    // Uniform distribution mode
    std::vector<SplineInterp::BSpline2d> allSerial(numSplines);
    if (mode == "uniform") {
      std::vector<double> subPtsX(ptsPerSpline), subPtsY(ptsPerSpline);
      for (int i = 0; i < numSplines; i++) {
        int start = i * ptsPerSpline;
        //std::cout << "ptsPerSpline: " << ptsPerSpline << std::endl;
        for (int j = start; j < start + ptsPerSpline; j++) {
          subPtsX[j - start] = ptsX[j];
          subPtsY[j - start] = ptsY[j];
        }
        if (ptsPerSpline == 2) {
          allSerial[i] =
              SplineInterp::attach_piecewise_linear_curve(subPtsX, subPtsY);
          
        } else {
          allSerial[i] = SplineInterp::fitCubicSplineToPoints(subPtsX, subPtsY);
          int order;
          std::vector<double> ctrlx, knots, weight;
          allSerial[i].x.getpara(order, ctrlx, knots, weight);
          //std::cout << "Uniform spline order: " << order << std::endl;
        }
      }
    } else {
      // Make variable sized splines based on the gaussian sampling result
      int start = 0;
      for (int i = 0; i < numSplines; i++) {
        std::vector<double> subPtsX(gaussianSplineSize[i]),
            subPtsY(gaussianSplineSize[i]);
        //std::cout << "Gaussian ptsPerSpline: " << gaussianSplineSize[i] << std::endl;
        for (int j = start; j < start + gaussianSplineSize[i]; j++) {
          subPtsX[j - start] = ptsX[j];
          subPtsY[j - start] = ptsY[j];
        }
        start += gaussianSplineSize[i];
        int order;
        std::vector<double> ctrlx, knots, weight;
        if (gaussianSplineSize[i] == 2) {
          allSerial[i] =
              SplineInterp::attach_piecewise_linear_curve(subPtsX, subPtsY);
          allSerial[i].x.getpara(order, ctrlx, knots, weight);
          
        } else {
          allSerial[i] = SplineInterp::fitCubicSplineToPoints(subPtsX, subPtsY);
          allSerial[i].x.getpara(order, ctrlx, knots, weight);
        }
        //std::cout << "Gaussian spline order: " << order << std::endl;
      }
    }
    double serialSplineCreationTime = timer.seconds();

    // BSplineKokkos2D object initialization based on serial spline
    timer.reset();
    BSplineKokkos2D<ExecutionSpace> kokkosBSP(allSerial);
    double kokkosSplineCreationTime = timer.seconds();

    /*-------- Starting 1st derivative test --------*/
    // Creating parametric coordinates to evaluate at
    int paraCoords = std::atoi(argv[3]);
    double incr = 1.0 / paraCoords;
    double val = 0.0;
    std::vector<double> evalAt(paraCoords);
    for (int i = 0; i < paraCoords; i++) {
      evalAt[i] = val;
      val += incr;
    }

    std::vector<double> serialResX(evalAt.size() * numSplines);
    std::vector<double> serialResY(evalAt.size() * numSplines);
    // Serial evaluation of 1st derivative
    // Each of the splines will evaluate at all the para coords
    timer.reset();
    if (disableSerial == "no") {
      int idx = 0;
      for (int i = 0; i < numSplines; i++) {
        for (int j = 0; j < evalAt.size(); j++) {
          serialResX[idx + j] = allSerial[i].x.evalFirstDeriv(evalAt[j]);
          serialResY[idx + j] = allSerial[i].y.evalFirstDeriv(evalAt[j]);
        }
        idx += paraCoords;
      }
    }
    double serial1stDerivTime = timer.seconds();

    // Kokkos evaluation of 1st derivative
    const size_t paraSize = evalAt.size();

    timer.reset(); // Recording the time needed for CSR initialization
    BSplineKokkos2D<ExecutionSpace>::CSR kokkosBSPCSR(allSerial.size(),
                                                      paraSize);

    auto valsMirror = Kokkos::create_mirror_view(kokkosBSPCSR.paraCoor);
    for (int i = 0; i < evalAt.size(); i++) {
      valsMirror(i) = evalAt[i];
    }
    auto splineIdxMirror = Kokkos::create_mirror_view(kokkosBSPCSR.splineIdx);
    for (int i = 0; i < allSerial.size(); i++) {
      splineIdxMirror(i) = i;
    }
    auto offsetMirror = Kokkos::create_mirror_view(kokkosBSPCSR.offset);
    int curOffset = 0;
    for (int i = 0; i < allSerial.size(); i++) {
      offsetMirror(i) = curOffset;
      curOffset += paraCoords;
    }
    offsetMirror(offsetMirror.extent(0) - 1) = curOffset;
    Kokkos::deep_copy(kokkosBSPCSR.splineIdx, splineIdxMirror);
    Kokkos::deep_copy(kokkosBSPCSR.offset, offsetMirror);
    Kokkos::deep_copy(kokkosBSPCSR.paraCoor, valsMirror);
    double csrInitTime = timer.seconds();
    // Calling batch 1st derivative function
    timer.reset();
    Kokkos::View<double *[2], MemSpace> res = kokkosBSP.eval1stDeriv(kokkosBSPCSR);
    Kokkos::fence();
    double kokkos1stDerivTime = timer.seconds();
    for (int i = 0; i < 100; i++) {
      res = Kokkos::View<double * [2], MemSpace>();
      timer.reset();
      res = kokkosBSP.eval1stDeriv(kokkosBSPCSR);
      Kokkos::fence();
      kokkos1stDerivTime = timer.seconds();
      std::cout << "Iteration " << i << ", first derivative duration: " << kokkos1stDerivTime << std::endl;
    }
    auto resMirror =
        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), res);

    // Compare the serial and kokkos result
    timer.reset();
    if (disableSerial == "no") {
      for (int i = 0; i < evalAt.size() * numSplines; i++) {
        double xDiff = std::fabs(resMirror(i, 0) - serialResX[i]);
        double yDiff = std::fabs(resMirror(i, 1) - serialResY[i]);
        if (xDiff > EPSILON || yDiff > EPSILON || std::isnan(resMirror(i, 0)) || std::isnan(resMirror(i, 1))) {
          std::cout << "1st Deriv Test " << i + 1
                  << " failed, eval at: " << evalAt[i] << std::endl;
          std::cout << "Difference: x = " << xDiff << " y = " << yDiff
                  << std::endl;
          std::cout << "SERIAL 1st deriv: x = " << serialResX[i]
                  << " y = " << serialResY[i] << std::endl;
          std::cout << "KOKKOS 1st deriv: x = " << resMirror(i, 0)
                  << " y = " << resMirror(i, 1) << std::endl;
          retVal = 1;
        }
      }
    }
    double verifyTime1stDeriv = timer.seconds();
    /*-------- End of 1st Deriv Test --------*/
    /*-------- Start of 2nd Deriv Test --------*/
    // Serial evaluation
    timer.reset();
    if (disableSerial == "no") {
      int idx = 0;
      for (int i = 0; i < numSplines; i++) {
        for (int j = 0; j < evalAt.size(); j++) {
          serialResX[idx + j] = allSerial[i].x.evalSecondDeriv(evalAt[j]);
          serialResY[idx + j] = allSerial[i].y.evalSecondDeriv(evalAt[j]);
        }
        idx += paraCoords;
      }
    }
    double serial2ndDerivTime = timer.seconds();
    // Kokkos 2nd derivative function, using the existing csr
    // Deallocate res, it held the 1st derivative results
    res = Kokkos::View<double * [2], MemSpace>();
    timer.reset();
    res = kokkosBSP.eval2ndDeriv(kokkosBSPCSR);
    Kokkos::fence();
    double kokkos2ndDerivTime = timer.seconds();
    Kokkos::deep_copy(resMirror, res);
    // Compare serial and kokkos result
    timer.reset();
    if (disableSerial == "no") {
      for (int i = 0; i < evalAt.size() * numSplines; i++) {
        double xDiff = std::fabs(resMirror(i, 0) - serialResX[i]);
        double yDiff = std::fabs(resMirror(i, 1) - serialResY[i]);
        if (xDiff > EPSILON || yDiff > EPSILON || std::isnan(resMirror(i, 0)) || std::isnan(resMirror(i, 1))) {
          std::cout << "2nd Deriv Test " << i + 1
                  << "  failed, eval at: " << evalAt[i] << std::endl;
          std::cout << "Difference: x = " << xDiff << " y = " << yDiff
                  << std::endl;
          std::cout << "SERIAL 2nd deriv: x = " << serialResX[i]
                  << " y = " << serialResY[i] << std::endl;
          std::cout << "KOKKOS 2nd deriv: x = " << resMirror(i, 0)
                  << " y = " << resMirror(i, 1) << std::endl;
          retVal = 1;
        }
      }
    }
    double verifyTime2ndDeriv = timer.seconds();
    /*-------- End of 2nd Deriv Test --------*/
    // Outputting some of the data for plotting
    // Data here will be appended and not overwrote
    std::ofstream output(outFile, std::ios::app);
    output << mode << ", " << numSplines << ", " << paraCoords << ", "
           << kokkos1stDerivTime << ", " << kokkos2ndDerivTime << std::endl;
    output.close();

    // Outputting the metrics
    std::cout << "Scaling test mode: " << mode << std::endl;
    std::cout << "number of splines: " << numSplines << std::endl;
    std::cout << "total number of initial points: " << numpts << std::endl;
    std::cout << "number of para coords: " << paraCoords << std::endl;
    std::cout << "-------- Duration Measured --------" << std::endl;
    std::cout << "Large scale data generation time: " << dataGenTime
              << std::endl;
    std::cout << "Data copy time: " << dataCopyTime << std::endl;
    std::cout << "Serial spline initialization time: "
              << serialSplineCreationTime << std::endl;
    std::cout << "Kokkos spline initialization time: "
              << kokkosSplineCreationTime << std::endl;
    std::cout << "Kokkos csr initialization time: " << csrInitTime << std::endl;
    if (disableSerial == "no") {
      std::cout << "Serial 1st derivative time: " << serial1stDerivTime
              << std::endl;
    }
    std::cout << "Kokkos 1st derivative time: " << kokkos1stDerivTime
              << std::endl;
    if (disableSerial == "no") {
      std::cout << "1st deriv verify time: " << verifyTime1stDeriv << std::endl;
      std::cout << "Serial 2nd derivative time: " << serial2ndDerivTime
              << std::endl;
    }
    std::cout << "Kokkos 2nd derivative time: " << kokkos2ndDerivTime
              << std::endl;
    if (disableSerial == "no") {
      std::cout << "2nd deriv verify time: " << verifyTime2ndDeriv << std::endl;
    }
  }
  Kokkos::finalize();
  return retVal;
}

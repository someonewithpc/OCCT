// Copyright (c) 2025 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomFill_CorrectedFrenet.hxx>
#include <GeomFill_Frenet.hxx>
#include <GeomFill_Pipe.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Curve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <GC_MakeSegment.hxx>
#include <ShapeExtend_WireData.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Pnt.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_HArray1.hxx>
#include <Precision.hxx>
#include <gp_Ax2.hxx>
#include <Standard_Integer.hxx>
#include <Standard_Real.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>

namespace
{
occ::handle<Geom_BSplineCurve> interpolated(const std::initializer_list<gp_Pnt>& thePoints,
                                            const bool theIsClosed = false)
{
  occ::handle<NCollection_HArray1<gp_Pnt>> aPoints =
    new NCollection_HArray1<gp_Pnt>(1, static_cast<int>(thePoints.size()));
  std::copy(thePoints.begin(), thePoints.end(), aPoints->begin());
  GeomAPI_Interpolate anInterpolate(aPoints, theIsClosed, Precision::Confusion());
  anInterpolate.Perform();
  return anInterpolate.Curve();
}

// The curvature is 0.0017 near the seventh point, and the Frenet normal turns by 120 degrees there
occ::handle<Geom_BSplineCurve> nearlyStraightSpline()
{
  return interpolated({{20, 0, 0},
                       {15, 10, 8},
                       {3, 17, 16},
                       {-10, 20, 24},
                       {-19, 18, 32},
                       {-19, 12, 40},
                       {-10, 3, 48},
                       {4, -7, 56},
                       {16, -15, 64},
                       {20, -20, 72}});
}

// Angle in radians the frame turns around its tangent between two near parameters
double turn(GeomFill_TrihedronLaw& theLaw, const double theParam1, const double theParam2)
{
  gp_Vec aT1, aN1, aB1, aT2, aN2, aB2;
  theLaw.D0(theParam1, aT1, aN1, aB1);
  theLaw.D0(theParam2, aT2, aN2, aB2);
  return 0.5 * (aN2.Dot(aB1) - aB2.Dot(aN1));
}

// Greatest angle the frame is away from its start, summed up over small steps
double greatestTurn(GeomFill_TrihedronLaw& theLaw, const double theFirst, const double theLast)
{
  constexpr int aNbSteps = 5000;
  const double  aStep    = (theLast - theFirst) / aNbSteps;
  double        aSum = 0., aMax = 0.;
  for (int i = 0; i < aNbSteps; ++i)
  {
    aSum += turn(theLaw, theFirst + i * aStep, theFirst + (i + 1) * aStep);
    aMax = std::max(aMax, std::abs(aSum));
  }
  return aMax;
}
} // namespace

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, EndlessLoopPrevention)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 4);
  aPoles(1) = gp_Pnt(0.0, 0.0, 0.0);
  aPoles(2) = gp_Pnt(1.0, 0.0, 0.0);
  aPoles(3) = gp_Pnt(1.0, 1.0, 0.0);
  aPoles(4) = gp_Pnt(0.0, 1.0, 0.0);

  NCollection_Array1<double> aKnots(1, 2);
  aKnots(1) = 0.0;
  aKnots(2) = 1.0;

  NCollection_Array1<int> aMults(1, 2);
  aMults(1) = 4;
  aMults(2) = 4;

  occ::handle<Geom_BSplineCurve> aCurve    = new Geom_BSplineCurve(aPoles, aKnots, aMults, 3);
  occ::handle<GeomAdaptor_Curve> anAdaptor = new GeomAdaptor_Curve(aCurve);

  GeomFill_CorrectedFrenet aCorrectedFrenet(false);
  aCorrectedFrenet.SetCurve(anAdaptor);

  double aParam1 = 0.0;
  double aParam2 = 1.0;

  gp_Vec aTangent1, aNormal1, aBinormal1;
  gp_Vec aTangent2, aNormal2, aBinormal2;

  EXPECT_NO_THROW({
    aCorrectedFrenet.D0(aParam1, aTangent1, aNormal1, aBinormal1);
    aCorrectedFrenet.D0(aParam2, aTangent2, aNormal2, aBinormal2);
  });

  EXPECT_GT(aTangent1.Magnitude(), 1e-10);
  EXPECT_GT(aNormal1.Magnitude(), 1e-10);
  EXPECT_GT(aBinormal1.Magnitude(), 1e-10);

  EXPECT_GT(aTangent2.Magnitude(), 1e-10);
  EXPECT_GT(aNormal2.Magnitude(), 1e-10);
  EXPECT_GT(aBinormal2.Magnitude(), 1e-10);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, SmallStepHandling)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 2);
  aPoles(1) = gp_Pnt(0.0, 0.0, 0.0);
  aPoles(2) = gp_Pnt(1e-10, 0.0, 0.0);

  NCollection_Array1<double> aKnots(1, 2);
  aKnots(1) = 0.0;
  aKnots(2) = 1.0;

  NCollection_Array1<int> aMults(1, 2);
  aMults(1) = 2;
  aMults(2) = 2;

  occ::handle<Geom_BSplineCurve> aCurve    = new Geom_BSplineCurve(aPoles, aKnots, aMults, 1);
  occ::handle<GeomAdaptor_Curve> anAdaptor = new GeomAdaptor_Curve(aCurve);

  GeomFill_CorrectedFrenet aCorrectedFrenet(false);
  aCorrectedFrenet.SetCurve(anAdaptor);

  gp_Vec aTangent, aNormal, aBinormal;

  EXPECT_NO_THROW({ aCorrectedFrenet.D0(0.5, aTangent, aNormal, aBinormal); });
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, ParameterProgressionGuarantee)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 3);
  aPoles(1) = gp_Pnt(0.0, 0.0, 0.0);
  aPoles(2) = gp_Pnt(0.5, 0.5, 0.0);
  aPoles(3) = gp_Pnt(1.0, 0.0, 0.0);

  NCollection_Array1<double> aKnots(1, 2);
  aKnots(1) = 0.0;
  aKnots(2) = 1.0;

  NCollection_Array1<int> aMults(1, 2);
  aMults(1) = 3;
  aMults(2) = 3;

  occ::handle<Geom_BSplineCurve> aCurve    = new Geom_BSplineCurve(aPoles, aKnots, aMults, 2);
  occ::handle<GeomAdaptor_Curve> anAdaptor = new GeomAdaptor_Curve(aCurve);

  GeomFill_CorrectedFrenet aCorrectedFrenet(false);
  aCorrectedFrenet.SetCurve(anAdaptor);

  for (double aParam = 0.1; aParam <= 0.9; aParam += 0.1)
  {
    gp_Vec aTangent, aNormal, aBinormal;

    EXPECT_NO_THROW({ aCorrectedFrenet.D0(aParam, aTangent, aNormal, aBinormal); });

    EXPECT_GT(aTangent.Magnitude(), 1e-12);
    EXPECT_GT(aNormal.Magnitude(), 1e-12);
    EXPECT_GT(aBinormal.Magnitude(), 1e-12);
  }
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, ActualReproducerCase)
{
  NCollection_Array1<gp_Pnt> aPoints(1, 4);
  aPoints(1) = gp_Pnt(-1, -1, 0);
  aPoints(2) = gp_Pnt(0, -2, 0);
  aPoints(3) = gp_Pnt(0, -2, -1);
  aPoints(4) = gp_Pnt(0, -1, -1);

  ShapeExtend_WireData anExtend;
  for (int i = 2; i <= aPoints.Length(); i++)
  {
    occ::handle<Geom_TrimmedCurve> aCurve = GC_MakeSegment(aPoints(i - 1), aPoints(i)).Value();
    TopoDS_Edge                    anEdge = BRepBuilderAPI_MakeEdge(aCurve).Edge();
    anExtend.Add(anEdge);
  }

  BRepAdaptor_CompCurve anAdaptor(anExtend.WireAPIMake());

  GeomFill_CorrectedFrenet aCorrectedFrenet(false);

  // This SetCurve call should not hang (was causing infinite loops)
  EXPECT_NO_THROW({ aCorrectedFrenet.SetCurve(anAdaptor.ShallowCopy()); });

  // Verify we can evaluate the trihedron at various parameters
  gp_Vec aTangent, aNormal, aBinormal;

  EXPECT_NO_THROW({ aCorrectedFrenet.D0(0.0, aTangent, aNormal, aBinormal); });

  EXPECT_NO_THROW({ aCorrectedFrenet.D0(0.5, aTangent, aNormal, aBinormal); });

  EXPECT_NO_THROW({ aCorrectedFrenet.D0(1.0, aTangent, aNormal, aBinormal); });
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, NearlyStraightSpline_DoesNotTurnAroundTangent)
{
  const occ::handle<Geom_BSplineCurve> aCurve = nearlyStraightSpline();
  GeomFill_CorrectedFrenet             aLaw;
  EXPECT_TRUE(aLaw.SetCurve(new GeomAdaptor_Curve(aCurve)));
  EXPECT_LT(greatestTurn(aLaw, aCurve->FirstParameter(), aCurve->LastParameter()), 1.e-5);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, ClosedSpline_DoesNotTurnAroundTangent)
{
  const occ::handle<Geom_BSplineCurve> aCurve = interpolated(
    {{40, 0, 9}, {20, 35, -8}, {-22, 33, 2}, {-41, 2, 11}, {-18, -36, -6}, {23, -30, 4}},
    true);
  GeomFill_CorrectedFrenet aLaw;
  aLaw.SetCurve(new GeomAdaptor_Curve(aCurve));
  EXPECT_LT(greatestTurn(aLaw, aCurve->FirstParameter(), aCurve->LastParameter()), 1.e-5);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, C2Spline_FrameIsC1)
{
  const occ::handle<Geom_BSplineCurve> aCurve = nearlyStraightSpline();
  GeomFill_CorrectedFrenet             aLaw;
  aLaw.SetCurve(new GeomAdaptor_Curve(aCurve));
  EXPECT_EQ(aLaw.NbIntervals(GeomAbs_C0), 1);
  EXPECT_EQ(aLaw.NbIntervals(GeomAbs_C1), 1);

  constexpr double aStep = 1.e-4;
  for (int i = 2; i < aCurve->NbKnots(); ++i)
  {
    const double aKnot = aCurve->Knot(i);
    const double aJump = turn(aLaw, aKnot, aKnot + aStep) - turn(aLaw, aKnot - aStep, aKnot);
    EXPECT_NEAR(aJump / aStep, 0., 1.e-5) << "knot " << i;
  }
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, Derivatives_MatchFiniteDifferences)
{
  // The second curve has an inflection at a knot
  for (const occ::handle<Geom_BSplineCurve>& aCurve :
       {nearlyStraightSpline(),
        interpolated({{-20, 9, -4}, {-10, 11, 3}, {0, 0, 0}, {10, -11, -3}, {20, -9, 4}})})
  {
    GeomFill_CorrectedFrenet aLaw;
    aLaw.SetCurve(new GeomAdaptor_Curve(aCurve));

    constexpr double aStep  = 1.e-4;
    const double     aFirst = aCurve->FirstParameter(), aLast = aCurve->LastParameter();
    for (int i = 1; i < 60; ++i)
    {
      const double aParam = aFirst + (aLast - aFirst) * i / 60.;
      gp_Vec       aT, aDT, aD2T, aN, aDN, aD2N, aB, aDB, aD2B;
      gp_Vec       aT1, aDT1, aN1, aDN1, aB1, aDB1, aT2, aDT2, aN2, aDN2, aB2, aDB2;
      aLaw.D2(aParam, aT, aDT, aD2T, aN, aDN, aD2N, aB, aDB, aD2B);
      aLaw.D1(aParam - aStep, aT1, aDT1, aN1, aDN1, aB1, aDB1);
      aLaw.D1(aParam + aStep, aT2, aDT2, aN2, aDN2, aB2, aDB2);

      EXPECT_LT((aDN - (aN2 - aN1) / (2. * aStep)).Magnitude(), 1.e-6) << "parameter " << aParam;
      EXPECT_LT((aDB - (aB2 - aB1) / (2. * aStep)).Magnitude(), 1.e-6) << "parameter " << aParam;
      // The second derivative of a C2 cubic jumps at its knots
      bool isNearKnot = false;
      for (int k = 1; k <= aCurve->NbKnots(); ++k)
      {
        isNearKnot = isNearKnot || std::abs(aParam - aCurve->Knot(k)) < 2. * aStep;
      }
      if (!isNearKnot)
      {
        EXPECT_LT((aD2N - (aDN2 - aDN1) / (2. * aStep)).Magnitude(), 1.e-6) << "at " << aParam;
        EXPECT_LT((aD2B - (aDB2 - aDB1) / (2. * aStep)).Magnitude(), 1.e-6) << "at " << aParam;
      }
    }
  }
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, PlanarSpline_BiNormalIsConstant)
{
  const occ::handle<Geom_BSplineCurve> aCurve =
    interpolated({{0, 0, 5}, {10, 8, 5}, {20, -7, 5}, {30, 9, 5}, {40, 0, 5}});
  GeomFill_CorrectedFrenet aLaw;
  aLaw.SetCurve(new GeomAdaptor_Curve(aCurve));

  gp_Vec       aT, aN, aB0, aB;
  const double aFirst = aCurve->FirstParameter(), aLast = aCurve->LastParameter();
  aLaw.D0(aFirst, aT, aN, aB0);
  EXPECT_NEAR(std::abs(aB0.Z()), 1., 1.e-12);
  for (int i = 1; i <= 100; ++i)
  {
    aLaw.D0(aFirst + (aLast - aFirst) * i / 100., aT, aN, aB);
    EXPECT_LT((aB - aB0).Magnitude(), 1.e-10);
  }
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, Circle_IsFrenet)
{
  const occ::handle<GeomAdaptor_Curve> aCircle =
    new GeomAdaptor_Curve(new Geom_Circle(gp_Ax2(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 1)), 7.));
  GeomFill_CorrectedFrenet aLaw;
  GeomFill_Frenet          aFrenet;
  aLaw.SetCurve(aCircle);
  aFrenet.SetCurve(aCircle);
  for (double aParam = 0.; aParam < 6.; aParam += 0.7)
  {
    gp_Vec aT1, aN1, aB1, aT2, aN2, aB2;
    aLaw.D0(aParam, aT1, aN1, aB1);
    aFrenet.D0(aParam, aT2, aN2, aB2);
    EXPECT_EQ((aN1 - aN2).Magnitude(), 0.);
    EXPECT_EQ((aB1 - aB2).Magnitude(), 0.);
  }
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, Corner_TakesShortestRotation)
{
  // Along X, then along Y, then along Z
  ShapeExtend_WireData anExtend;
  const gp_Pnt         aPoints[] = {{0, 0, 0}, {5, 0, 0}, {5, 5, 0}, {5, 5, 5}};
  for (int i = 1; i < 4; ++i)
  {
    const occ::handle<Geom_TrimmedCurve> aCurve =
      GC_MakeSegment(aPoints[i - 1], aPoints[i]).Value();
    anExtend.Add(BRepBuilderAPI_MakeEdge(aCurve).Edge());
  }
  BRepAdaptor_CompCurve    anAdaptor(anExtend.WireAPIMake());
  GeomFill_CorrectedFrenet aLaw;
  aLaw.SetCurve(anAdaptor.ShallowCopy());

  const double aFirst = anAdaptor.FirstParameter(), aLast = anAdaptor.LastParameter();
  gp_Vec       aT, aN1, aN2, aN3, aB;
  aLaw.D0(aFirst + (aLast - aFirst) / 6., aT, aN1, aB);
  aLaw.D0(aFirst + (aLast - aFirst) / 2., aT, aN2, aB);
  aLaw.D0(aFirst + (aLast - aFirst) * 5. / 6., aT, aN3, aB);
  aN1.Rotate(gp::OZ(), M_PI / 2.);
  EXPECT_LT((aN2 - aN1).Magnitude(), 1.e-10);
  aN1.Rotate(gp::OX(), M_PI / 2.);
  EXPECT_LT((aN3 - aN1).Magnitude(), 1.e-10);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, HelixInOneSpan_DoesNotTurnAroundTangent)
{
  // 20 turns on a cylinder, a whole number of turns in each quarter of the path
  const occ::handle<Geom2dAdaptor_Curve> aLine =
    new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(0., 0.), gp_Dir2d(2. * M_PI, 5.)),
                            0.,
                            20. * std::hypot(2. * M_PI, 5.));
  const occ::handle<GeomAdaptor_Surface> aCylinder =
    new GeomAdaptor_Surface(new Geom_CylindricalSurface(gp_Ax3(), 10.));
  const occ::handle<Adaptor3d_CurveOnSurface> aHelix =
    new Adaptor3d_CurveOnSurface(aLine, aCylinder);

  GeomFill_CorrectedFrenet aLaw;
  aLaw.SetCurve(aHelix);
  EXPECT_LT(greatestTurn(aLaw, aHelix->FirstParameter(), aHelix->LastParameter()), 1.e-2);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, EvaluateBestMode_WithoutCurve)
{
  GeomFill_CorrectedFrenet aLaw(true);
  EXPECT_EQ(aLaw.EvaluateBestMode(), GeomFill_IsFrenet);
}

//=================================================================================================

TEST(GeomFill_CorrectedFrenet, PipeWithTwoSections_TakesOnlyFrenetPaths)
{
  const auto isBuilt = [](const occ::handle<Geom_Curve>& thePath) {
    gp_Pnt aStart;
    gp_Vec aTangent;
    thePath->D1(thePath->FirstParameter(), aStart, aTangent);
    const gp_Ax2  anAxes(aStart, aTangent);
    GeomFill_Pipe aPipe(thePath, new Geom_Circle(anAxes, 2.), new Geom_Circle(anAxes, 3.));
    aPipe.Perform(1.e-4, false, GeomAbs_C2);
    return aPipe.IsDone();
  };
  EXPECT_TRUE(isBuilt(interpolated({{0, 0, 5}, {20, 3, 5}, {40, 12, 5}, {60, 27, 5}})));
  // An inflection, and a path in space
  EXPECT_FALSE(isBuilt(interpolated({{0, 0, 5}, {10, 8, 5}, {20, -7, 5}, {30, 9, 5}})));
  EXPECT_FALSE(isBuilt(nearlyStraightSpline()));
}

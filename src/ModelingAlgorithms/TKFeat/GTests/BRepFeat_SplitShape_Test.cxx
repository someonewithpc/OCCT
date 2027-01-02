// Copyright (c) 2026 OPEN CASCADE SAS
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

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFeat_SplitShape.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_Line.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Pln.hxx>
#include <gp_Vec.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <vector>

namespace
{
constexpr int    THE_NB_ROWS = 4;
constexpr int    THE_NB      = THE_NB_ROWS * THE_NB_ROWS;
constexpr double THE_STEP    = 10.0;
constexpr double THE_SIZE    = THE_NB_ROWS * THE_STEP;
constexpr double THE_HEIGHT  = 5.0;

TopoDS_Wire makeRectangle(const double theX0,
                          const double theY0,
                          const double theX1,
                          const double theY1,
                          const double theZ,
                          const bool   theIsReversed = false)
{
  BRepBuilderAPI_MakePolygon aWire;
  aWire.Add(gp_Pnt(theX0, theY0, theZ));
  aWire.Add(theIsReversed ? gp_Pnt(theX0, theY1, theZ) : gp_Pnt(theX1, theY0, theZ));
  aWire.Add(gp_Pnt(theX1, theY1, theZ));
  aWire.Add(theIsReversed ? gp_Pnt(theX1, theY0, theZ) : gp_Pnt(theX0, theY1, theZ));
  aWire.Close();
  return aWire.Wire();
}

// Square around the center of a cell of the plate.
TopoDS_Wire makeSquare(const int    theCell,
                       const double theHalfSize,
                       const double theZ,
                       const bool   theIsReversed = false)
{
  const double aX = THE_STEP * (theCell % THE_NB_ROWS) + THE_STEP / 2;
  const double aY = THE_STEP * (theCell / THE_NB_ROWS) + THE_STEP / 2;
  return makeRectangle(aX - theHalfSize,
                       aY - theHalfSize,
                       aX + theHalfSize,
                       aY + theHalfSize,
                       theZ,
                       theIsReversed);
}

// Plate with a square hole of size 2 in each cell.
TopoDS_Shape makePlate()
{
  BRepBuilderAPI_MakeFace aFace(gp_Pln(), makeRectangle(0, 0, THE_SIZE, THE_SIZE, 0));
  for (int aCell = 0; aCell < THE_NB; ++aCell)
  {
    aFace.Add(makeSquare(aCell, 1.0, 0, true));
  }
  return BRepPrimAPI_MakePrism(aFace.Face(), gp_Vec(0, 0, THE_HEIGHT)).Shape();
}

double area(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(theShape, aProps);
  return aProps.Mass();
}

TopoDS_Face topFace(const TopoDS_Shape& theShape)
{
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    if (aProps.CentreOfMass().Z() > THE_HEIGHT - 1e-7)
    {
      return TopoDS::Face(anExp.Current());
    }
  }
  return TopoDS_Face();
}

void expectAreas(const NCollection_List<TopoDS_Shape>& theFaces,
                 const std::vector<double>&            theExpected)
{
  std::vector<double> anAreas;
  for (const TopoDS_Shape& aFace : theFaces)
  {
    anAreas.push_back(area(aFace));
  }
  std::sort(anAreas.begin(), anAreas.end());
  ASSERT_EQ(anAreas.size(), theExpected.size());
  for (size_t i = 0; i < anAreas.size(); ++i)
  {
    EXPECT_NEAR(anAreas[i], theExpected[i], 1e-6) << i;
  }
}
} // namespace

// One wire around each hole and one inside the rim, as in issue #1963.
TEST(BRepFeat_SplitShape, WireAroundEachHole_OneFaceForEachWire)
{
  const TopoDS_Shape  aPlate = makePlate();
  const TopoDS_Face   aTop   = topFace(aPlate);
  BRepFeat_SplitShape aSplit(aPlate);
  for (int aCell = 0; aCell < THE_NB; ++aCell)
  {
    aSplit.Add(makeSquare(aCell, 2.0, THE_HEIGHT), aTop);
  }
  aSplit.Add(makeRectangle(0.5, 0.5, THE_SIZE - 0.5, THE_SIZE - 0.5, THE_HEIGHT), aTop);
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aSplit.Shape()).IsValid());
  EXPECT_NEAR(area(aSplit.Shape()), area(aPlate), 1e-6);

  std::vector<double> anExpected(THE_NB, 16.0 - 4.0);
  anExpected.push_back(THE_SIZE * THE_SIZE - 39.0 * 39.0);
  anExpected.push_back(39.0 * 39.0 - THE_NB * 16.0);
  expectAreas(aSplit.Modified(aTop), anExpected);
}

TEST(BRepFeat_SplitShape, NestedWiresOfBothDirections_SameFaces)
{
  const TopoDS_Shape  aPlate = makePlate();
  const TopoDS_Face   aTop   = topFace(aPlate);
  BRepFeat_SplitShape aSplit(aPlate);
  for (int aCell = 0; aCell < THE_NB; ++aCell)
  {
    const bool isOuterFirst = aCell % 2 == 0;
    aSplit.Add(makeSquare(aCell, isOuterFirst ? 3.0 : 2.0, THE_HEIGHT, aCell % 3 == 0), aTop);
    aSplit.Add(makeSquare(aCell, isOuterFirst ? 2.0 : 3.0, THE_HEIGHT, aCell % 5 == 0), aTop);
  }
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aSplit.Shape()).IsValid());

  std::vector<double> anExpected(THE_NB, 16.0 - 4.0);
  anExpected.insert(anExpected.end(), THE_NB, 36.0 - 16.0);
  anExpected.push_back(THE_SIZE * THE_SIZE - THE_NB * 36.0);
  expectAreas(aSplit.Modified(aTop), anExpected);
}

TEST(BRepFeat_SplitShape, Left_FacesInsideTheWires)
{
  const TopoDS_Shape  aPlate = makePlate();
  const TopoDS_Face   aTop   = topFace(aPlate);
  BRepFeat_SplitShape aSplit(aPlate);
  // These squares hold no hole, so the left side cannot grow through one
  for (int i = 1; i < THE_NB_ROWS; ++i)
  {
    const double aPos = THE_STEP * i;
    aSplit.Add(makeRectangle(aPos - 1, aPos - 1, aPos + 1, aPos + 1, THE_HEIGHT), aTop);
  }
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  const std::vector<double> anExpected(THE_NB_ROWS - 1, 4.0);
  expectAreas(aSplit.DirectLeft(), anExpected);
  expectAreas(aSplit.Left(), anExpected);
}

TEST(BRepFeat_SplitShape, LinesThroughHoles_PlateInStrips)
{
  const TopoDS_Shape                 aPlate = makePlate();
  const TopoDS_Face                  aTop   = topFace(aPlate);
  NCollection_Sequence<TopoDS_Shape> aLines;
  for (int aRow = 0; aRow < THE_NB_ROWS; ++aRow)
  {
    const double aY = THE_STEP * aRow + THE_STEP / 2;
    aLines.Append(
      BRepBuilderAPI_MakeEdge(gp_Pnt(0, aY, THE_HEIGHT), gp_Pnt(THE_SIZE, aY, THE_HEIGHT)).Edge());
  }
  BRepFeat_SplitShape aSplit(aPlate);
  ASSERT_TRUE(aSplit.Add(aLines));
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aSplit.Shape()).IsValid());

  const double        aHalfHoles = THE_NB_ROWS * 2.0;
  std::vector<double> anExpected(2, THE_SIZE * THE_STEP / 2 - aHalfHoles);
  anExpected.insert(anExpected.end(), THE_NB_ROWS - 1, THE_SIZE * THE_STEP - 2 * aHalfHoles);
  expectAreas(aSplit.Modified(aTop), anExpected);
}

TEST(BRepFeat_SplitShape, WiresOnCylinder_OneFaceForEachWire)
{
  constexpr double   aRadius   = 10.0;
  constexpr int      aNb       = 6;
  const TopoDS_Shape aCylinder = BRepPrimAPI_MakeCylinder(aRadius, THE_STEP * aNb).Shape();
  TopoDS_Face        aSide;
  for (TopExp_Explorer anExp(aCylinder, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType() == GeomAbs_Cylinder)
    {
      aSide = TopoDS::Face(anExp.Current());
    }
  }
  ASSERT_FALSE(aSide.IsNull());

  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(aSide);
  const auto makeEdge = [&aSurface](const gp_Pnt2d& theFirst, const gp_Pnt2d& theLast) {
    const occ::handle<Geom2d_Line> aLine = new Geom2d_Line(theFirst, gp_Vec2d(theFirst, theLast));
    const TopoDS_Edge              anEdge =
      BRepBuilderAPI_MakeEdge(aLine, aSurface, 0.0, theFirst.Distance(theLast)).Edge();
    BRepLib::BuildCurves3d(anEdge);
    return anEdge;
  };
  BRepFeat_SplitShape aSplit(aCylinder);
  for (int i = 0; i < aNb; ++i)
  {
    const double            aU          = i % 2 == 0 ? 1.0 : 3.0;
    const double            aV          = THE_STEP * i + 2.0;
    const gp_Pnt2d          aCorners[4] = {gp_Pnt2d(aU, aV),
                                           gp_Pnt2d(aU + 1, aV),
                                           gp_Pnt2d(aU + 1, aV + 6),
                                           gp_Pnt2d(aU, aV + 6)};
    BRepBuilderAPI_MakeWire aWire;
    for (int j = 0; j < 4; ++j)
    {
      aWire.Add(makeEdge(aCorners[j], aCorners[(j + 1) % 4]));
    }
    aSplit.Add(aWire.Wire(), aSide);
  }
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aSplit.Shape()).IsValid());

  std::vector<double> anExpected(aNb, 6.0 * aRadius);
  anExpected.push_back(area(aSide) - aNb * 6.0 * aRadius);
  expectAreas(aSplit.Modified(aSide), anExpected);
}

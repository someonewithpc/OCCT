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

#include <BRep_Builder.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <GProp_GProps.hxx>
#include <gp.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRBRep_Algo.hxx>
#include <HLRBRep_Data.hxx>
#include <HLRBRep_HLRToShape.hxx>
#include <HLRBRep_TypeOfResultingEdge.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <utility>
#include <vector>

namespace
{
struct HLRResultCounts
{
  int VisibleEdges = 0;
  int HiddenEdges  = 0;
};

TopoDS_Face makeRectangularFace(const double theZ,
                                const double theUMin,
                                const double theUMax,
                                const double theVMin,
                                const double theVMax)
{
  return BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0.0, 0.0, theZ), gp::DZ()),
                                 theUMin,
                                 theUMax,
                                 theVMin,
                                 theVMax)
    .Face();
}

int countResultEdges(const occ::handle<HLRBRep_Algo>& theAlgorithm, const bool theVisible)
{
  HLRBRep_HLRToShape aResultBuilder(theAlgorithm);
  int                aNbEdges = 0;
  for (int aType = HLRBRep_IsoLine; aType <= HLRBRep_Sharp; ++aType)
  {
    const TopoDS_Shape aResult =
      aResultBuilder.CompoundOfEdges(static_cast<HLRBRep_TypeOfResultingEdge>(aType),
                                     theVisible,
                                     false);
    for (TopExp_Explorer anEdges(aResult, TopAbs_EDGE); anEdges.More(); anEdges.Next())
    {
      ++aNbEdges;
    }
  }
  return aNbEdges;
}

occ::handle<HLRBRep_Algo> performExactHLR(const TopoDS_Shape& theShape)
{
  occ::handle<HLRBRep_Algo> anAlgorithm = new HLRBRep_Algo();
  anAlgorithm->Projector(HLRAlgo_Projector(gp_Ax2(gp::Origin(), gp::DZ())));
  anAlgorithm->Add(theShape);
  anAlgorithm->Update();
  anAlgorithm->Hide();
  return anAlgorithm;
}

HLRResultCounts performExactHLR(const TopoDS_Face& theFirstFace, const TopoDS_Face& theSecondFace)
{
  TopoDS_Compound aCompound;
  BRep_Builder    aBuilder;
  aBuilder.MakeCompound(aCompound);
  aBuilder.Add(aCompound, theFirstFace);
  aBuilder.Add(aCompound, theSecondFace);

  const occ::handle<HLRBRep_Algo> anAlgorithm = performExactHLR(aCompound);

  return {countResultEdges(anAlgorithm, true), countResultEdges(anAlgorithm, false)};
}

double sharpEdgesLength(const occ::handle<HLRBRep_Algo>& theAlgorithm, const bool theVisible)
{
  HLRBRep_HLRToShape aResultBuilder(theAlgorithm);
  const TopoDS_Shape aResult = theVisible ? aResultBuilder.VCompound() : aResultBuilder.HCompound();
  if (aResult.IsNull())
  {
    return 0.0;
  }
  BRepLib::BuildCurves3d(aResult);
  GProp_GProps aProps;
  BRepGProp::LinearProperties(aResult, aProps);
  return aProps.Mass();
}

struct AxisRectangle
{
  double XMin, XMax, YMin, YMax;
};

//! Length of the axis-parallel segment from (theX0, theY0) to (theX1, theY1), theX0 <= theX1 and
//! theY0 <= theY1, that lies inside the union of theRectangles.
double coveredLength(const double                      theX0,
                     const double                      theY0,
                     const double                      theX1,
                     const double                      theY1,
                     const std::vector<AxisRectangle>& theRectangles)
{
  const bool                             isAlongX = theY0 == theY1;
  std::vector<std::pair<double, double>> aRanges;
  for (const AxisRectangle& aRect : theRectangles)
  {
    if (isAlongX ? (theY0 <= aRect.YMin || theY0 >= aRect.YMax)
                 : (theX0 <= aRect.XMin || theX0 >= aRect.XMax))
    {
      continue;
    }
    const double aFirst = isAlongX ? std::max(theX0, aRect.XMin) : std::max(theY0, aRect.YMin);
    const double aLast  = isAlongX ? std::min(theX1, aRect.XMax) : std::min(theY1, aRect.YMax);
    if (aFirst < aLast)
    {
      aRanges.emplace_back(aFirst, aLast);
    }
  }
  std::sort(aRanges.begin(), aRanges.end());
  double aLength = 0.0;
  double anEnd   = -1.0e100;
  for (const std::pair<double, double>& aRange : aRanges)
  {
    const double aStart = std::max(aRange.first, anEnd);
    if (aRange.second > aStart)
    {
      aLength += aRange.second - aStart;
      anEnd = aRange.second;
    }
  }
  return aLength;
}

//! Hidden length of the boundary of theRect under theCovers.
double hiddenBoundaryLength(const AxisRectangle&              theRect,
                            const std::vector<AxisRectangle>& theCovers)
{
  return coveredLength(theRect.XMin, theRect.YMin, theRect.XMax, theRect.YMin, theCovers)
         + coveredLength(theRect.XMin, theRect.YMax, theRect.XMax, theRect.YMax, theCovers)
         + coveredLength(theRect.XMin, theRect.YMin, theRect.XMin, theRect.YMax, theCovers)
         + coveredLength(theRect.XMax, theRect.YMin, theRect.XMax, theRect.YMax, theCovers);
}

double perimeter(const AxisRectangle& theRect)
{
  return 2.0 * ((theRect.XMax - theRect.XMin) + (theRect.YMax - theRect.YMin));
}
} // namespace

TEST(HLRBRep_DataTest, ZeroSizedStorageCanBeDestroyedRepeatedly)
{
  occ::handle<HLRBRep_Data> aData = new HLRBRep_Data(0, 0, 0);
  EXPECT_EQ(aData->NbVertices(), 0);
  EXPECT_EQ(aData->NbEdges(), 0);
  EXPECT_EQ(aData->NbFaces(), 0);

  aData->Destroy();
  aData->Destroy();
}

TEST(HLRBRep_DataTest, IntersectionCacheIsStableAcrossEdgeOrdering)
{
  const TopoDS_Face aFrontFace = makeRectangularFace(2.0, -4.0, 4.0, -3.0, 3.0);
  const TopoDS_Face aBackFace  = makeRectangularFace(0.0, -1.0, 7.0, -5.0, 1.0);

  const HLRResultCounts aForwardOrder = performExactHLR(aFrontFace, aBackFace);
  const HLRResultCounts aReverseOrder = performExactHLR(aBackFace, aFrontFace);

  EXPECT_EQ(aForwardOrder.VisibleEdges, 8);
  EXPECT_EQ(aForwardOrder.HiddenEdges, 2);
  EXPECT_EQ(aReverseOrder.VisibleEdges, aForwardOrder.VisibleEdges);
  EXPECT_EQ(aReverseOrder.HiddenEdges, aForwardOrder.HiddenEdges);
}

TEST(HLRBRep_DataTest, RejectionBitsCrossWordBoundary)
{
  std::array<TopoDS_Face, 9> aFaces;
  TopoDS_Compound            aForwardCompound;
  TopoDS_Compound            aReverseCompound;
  BRep_Builder               aBuilder;
  aBuilder.MakeCompound(aForwardCompound);
  aBuilder.MakeCompound(aReverseCompound);

  for (size_t anIndex = 0; anIndex < aFaces.size(); ++anIndex)
  {
    const double anOffset = static_cast<double>(anIndex) * 0.25;
    aFaces[anIndex]       = makeRectangularFace(static_cast<double>(anIndex),
                                          -4.0 + anOffset,
                                          4.0 + anOffset,
                                          -3.0 + anOffset,
                                          3.0 + anOffset);
    aBuilder.Add(aForwardCompound, aFaces[anIndex]);
  }
  for (size_t anIndex = aFaces.size(); anIndex > 0; --anIndex)
  {
    aBuilder.Add(aReverseCompound, aFaces[anIndex - 1]);
  }

  const occ::handle<HLRBRep_Algo> aForwardAlgorithm = performExactHLR(aForwardCompound);
  const occ::handle<HLRBRep_Algo> aReverseAlgorithm = performExactHLR(aReverseCompound);
  ASSERT_FALSE(aForwardAlgorithm->DataStructure().IsNull());
  ASSERT_FALSE(aReverseAlgorithm->DataStructure().IsNull());
  EXPECT_EQ(aForwardAlgorithm->DataStructure()->NbEdges(), 36);
  EXPECT_EQ(aReverseAlgorithm->DataStructure()->NbEdges(), 36);
  const HLRResultCounts aForwardCounts = {countResultEdges(aForwardAlgorithm, true),
                                          countResultEdges(aForwardAlgorithm, false)};
  const HLRResultCounts aReverseCounts = {countResultEdges(aReverseAlgorithm, true),
                                          countResultEdges(aReverseAlgorithm, false)};
  EXPECT_EQ(aForwardCounts.VisibleEdges, 36);
  EXPECT_EQ(aForwardCounts.HiddenEdges, 16);
  EXPECT_EQ(aReverseCounts.VisibleEdges, aForwardCounts.VisibleEdges);
  EXPECT_EQ(aReverseCounts.HiddenEdges, aForwardCounts.HiddenEdges);
}

// Enough edges for the edge grid of HLRBRep_Data: hiding faces of every size, from tiles that see
// a few neighbours to a strip whose edges span the whole grid, must still hide every edge they
// cover.
TEST(HLRBRep_DataTest, ManyTilesAreHiddenByCoverAndStrip)
{
  constexpr int       THE_NB_TILES = 24;
  constexpr double    THE_PITCH    = 1.5;
  const AxisRectangle aCover       = {3.3, 17.2, 5.1, 20.4};
  const AxisRectangle aStrip       = {-1.0, 37.0, 10.2, 10.9};

  TopoDS_Compound aCompound;
  BRep_Builder    aBuilder;
  aBuilder.MakeCompound(aCompound);
  double aVisibleLength = perimeter(aCover);
  double aHiddenLength  = 0.0;
  for (int aRow = 0; aRow < THE_NB_TILES; ++aRow)
  {
    for (int aCol = 0; aCol < THE_NB_TILES; ++aCol)
    {
      const AxisRectangle aTile = {aCol * THE_PITCH,
                                   aCol * THE_PITCH + 1.0,
                                   aRow * THE_PITCH,
                                   aRow * THE_PITCH + 1.0};
      aBuilder.Add(aCompound,
                   makeRectangularFace(0.0, aTile.XMin, aTile.XMax, aTile.YMin, aTile.YMax));
      const double aHidden = hiddenBoundaryLength(aTile, {aCover, aStrip});
      aHiddenLength += aHidden;
      aVisibleLength += perimeter(aTile) - aHidden;
    }
  }
  aBuilder.Add(aCompound,
               makeRectangularFace(1.0, aStrip.XMin, aStrip.XMax, aStrip.YMin, aStrip.YMax));
  const double aStripHidden = hiddenBoundaryLength(aStrip, {aCover});
  aHiddenLength += aStripHidden;
  aVisibleLength += perimeter(aStrip) - aStripHidden;
  aBuilder.Add(aCompound,
               makeRectangularFace(2.0, aCover.XMin, aCover.XMax, aCover.YMin, aCover.YMax));

  const occ::handle<HLRBRep_Algo> anAlgorithm = performExactHLR(aCompound);
  ASSERT_FALSE(anAlgorithm->DataStructure().IsNull());
  EXPECT_EQ(anAlgorithm->DataStructure()->NbEdges(), 4 * (THE_NB_TILES * THE_NB_TILES + 2));
  EXPECT_NEAR(sharpEdgesLength(anAlgorithm, true), aVisibleLength, 1.0e-6);
  EXPECT_NEAR(sharpEdgesLength(anAlgorithm, false), aHiddenLength, 1.0e-6);
}

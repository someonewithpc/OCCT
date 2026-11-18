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

#include <Poly_Triangulation.hxx>
#include <RWStl.hxx>
#include <gp_Vec.hxx>

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>

namespace
{
std::string formatXYZ(const double theX, const double theY, const double theZ)
{
  char aBuffer[128];
  std::snprintf(aBuffer, sizeof(aBuffer), "%.12e %.12e %.12e\n", theX, theY, theZ);
  return aBuffer;
}

//! ASCII STL text as the stream-based writer produced it: every real as "%.12e".
std::string expectedAscii(const occ::handle<Poly_Triangulation>& theMesh)
{
  std::string aText = "solid \n";
  for (int aTriIter = 1; aTriIter <= theMesh->NbTriangles(); ++aTriIter)
  {
    int aNodes[3];
    theMesh->Triangle(aTriIter).Get(aNodes[0], aNodes[1], aNodes[2]);
    const gp_Pnt aP1   = theMesh->Node(aNodes[0]);
    const gp_Pnt aP2   = theMesh->Node(aNodes[1]);
    const gp_Pnt aP3   = theMesh->Node(aNodes[2]);
    gp_Vec       aNorm = gp_Vec(aP1, aP2).Crossed(gp_Vec(aP1, aP3));
    if (aNorm.SquareMagnitude() > gp::Resolution())
    {
      aNorm.Normalize();
    }
    else
    {
      aNorm.SetCoord(0.0, 0.0, 0.0);
    }
    aText += " facet normal " + formatXYZ(aNorm.X(), aNorm.Y(), aNorm.Z());
    aText += "   outer loop\n";
    aText += "     vertex " + formatXYZ(aP1.X(), aP1.Y(), aP1.Z());
    aText += "     vertex " + formatXYZ(aP2.X(), aP2.Y(), aP2.Z());
    aText += "     vertex " + formatXYZ(aP3.X(), aP3.Y(), aP3.Z());
    aText += "   endloop\n endfacet\n";
  }
  return aText + "endsolid\n";
}
} // namespace

TEST(RWStl_WriterTest, AsciiRealsMatchPrintfScientific)
{
  const double                    aValues[] = {0.0,
                                               -0.0,
                                               1.0,
                                               -1.0,
                                               0.1,
                                               1.0e-7,
                                               5.0e-324,
                                               1.0e300,
                                               -2.5e-13,
                                               123.456,
                                               1.0e15,
                                               9.9999999999995e-1,
                                               -499.75,
                                               1.0e-5,
                                               7.0,
                                               3.0e-310,
                                               -1.0e22,
                                               2.0 / 3.0};
  const int                       aNbNodes  = int(sizeof(aValues) / sizeof(aValues[0])) / 3;
  occ::handle<Poly_Triangulation> aMesh     = new Poly_Triangulation(aNbNodes, aNbNodes - 2, false);
  for (int aNodeIter = 0; aNodeIter < aNbNodes; ++aNodeIter)
  {
    aMesh->SetNode(
      aNodeIter + 1,
      gp_Pnt(aValues[3 * aNodeIter], aValues[3 * aNodeIter + 1], aValues[3 * aNodeIter + 2]));
  }
  for (int aTriIter = 1; aTriIter <= aNbNodes - 2; ++aTriIter)
  {
    aMesh->SetTriangle(aTriIter, Poly_Triangle(aTriIter, aTriIter + 1, aTriIter + 2));
  }

  std::ostringstream anOutput;
  ASSERT_TRUE(RWStl::WriteAscii(aMesh, anOutput, Message_ProgressRange()));
  EXPECT_EQ(expectedAscii(aMesh), anOutput.str());
}

TEST(RWStl_WriterTest, AsciiLargeMeshMatchesPrintfScientific)
{
  // Enough facets to fill the writer's output buffer several times.
  const int                       aNbTriangles = 5000;
  occ::handle<Poly_Triangulation> aMesh =
    new Poly_Triangulation(aNbTriangles + 2, aNbTriangles, false);
  for (int aNodeIter = 1; aNodeIter <= aNbTriangles + 2; ++aNodeIter)
  {
    const double anAngle = 0.37 * aNodeIter;
    aMesh->SetNode(
      aNodeIter,
      gp_Pnt(250.0 * std::cos(anAngle), 0.01 * aNodeIter, -3.0e-4 * std::sin(anAngle)));
  }
  for (int aTriIter = 1; aTriIter <= aNbTriangles; ++aTriIter)
  {
    aMesh->SetTriangle(aTriIter, Poly_Triangle(aTriIter, aTriIter + 1, aTriIter + 2));
  }

  std::ostringstream anOutput;
  ASSERT_TRUE(RWStl::WriteAscii(aMesh, anOutput, Message_ProgressRange()));
  EXPECT_EQ(expectedAscii(aMesh), anOutput.str());
}

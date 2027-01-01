// Copyright (c) 2027 OPEN CASCADE SAS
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

#ifndef _BRepMesh_NodeGrid_HeaderFile
#define _BRepMesh_NodeGrid_HeaderFile

#include <Bnd_Box2d.hxx>
#include <NCollection_LinearVector.hxx>
#include <gp_XY.hxx>

#include <algorithm>
#include <cmath>

//! Grid of square cells that finds a mesh node near a point.
//! Each cell keeps the last node added to it. Above the finest level of cells there are coarser
//! ones, each with half the cells per side, up to a single cell
class BRepMesh_NodeGrid
{
public:
  //! Empties the grid and sizes it for about theNbNodes nodes in theBox
  void Init(const Bnd_Box2d& theBox, const size_t theNbNodes)
  {
    myCells.Clear();
    if (theBox.IsVoid())
    {
      return;
    }

    double aMaxX, aMaxY;
    theBox.Get(myMin.ChangeCoord(1), myMin.ChangeCoord(2), aMaxX, aMaxY);
    const double aSizeX   = aMaxX - myMin.X();
    const double aSizeY   = aMaxY - myMin.Y();
    const double aNbCells = std::max(1.0, static_cast<double>(theNbNodes) / 2.0);
    const double aCell =
      std::max(std::sqrt(aSizeX * aSizeY / aNbCells), std::max(aSizeX, aSizeY) / aNbCells);

    myInvCell = aCell > 0.0 ? 1.0 / aCell : 0.0;
    myNbX     = std::max(1, static_cast<int>(std::ceil(aSizeX * myInvCell)));
    myNbY     = std::max(1, static_cast<int>(std::ceil(aSizeY * myInvCell)));

    size_t aNbAll = 0;
    for (int aLevel = 0;; ++aLevel)
    {
      const int aNbX = ((myNbX - 1) >> aLevel) + 1;
      const int aNbY = ((myNbY - 1) >> aLevel) + 1;
      aNbAll += static_cast<size_t>(aNbX) * aNbY;
      if (aNbX == 1 && aNbY == 1)
      {
        break;
      }
    }
    myCells.Resize(aNbAll, 0);
  }

  //! Adds a node, which becomes the one its cells return
  void Add(const int theNode, const gp_XY& thePoint)
  {
    ForEach(thePoint, [theNode](int& theCell) {
      theCell = theNode;
      return true;
    });
  }

  //! Calls theFunction for the cell holding the point on each level, the smallest first,
  //! until it returns false
  template <class Function>
  void ForEach(const gp_XY& thePoint, const Function& theFunction)
  {
    const int aX     = index(thePoint.X() - myMin.X(), myNbX);
    const int aY     = index(thePoint.Y() - myMin.Y(), myNbY);
    size_t    aStart = 0;
    for (int aLevel = 0; aStart < myCells.Size(); ++aLevel)
    {
      const size_t aNbX = ((myNbX - 1) >> aLevel) + 1;
      const size_t aNbY = ((myNbY - 1) >> aLevel) + 1;
      if (!theFunction(myCells[aStart + (aY >> aLevel) * aNbX + (aX >> aLevel)]))
      {
        return;
      }
      aStart += aNbX * aNbY;
    }
  }

private:
  int index(const double theOffset, const int theNbCells) const
  {
    return static_cast<int>(
      std::min(std::max(theOffset * myInvCell, 0.0), static_cast<double>(theNbCells - 1)));
  }

private:
  gp_XY                         myMin;
  double                        myInvCell = 0.0;
  int                           myNbX     = 1;
  int                           myNbY     = 1;
  NCollection_LinearVector<int> myCells;
};

#endif

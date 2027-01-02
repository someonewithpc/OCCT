// Created on: 1997-12-19
// Created by: Philippe MANGIN
// Copyright (c) 1997-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

#ifndef _GeomFill_CorrectedFrenet_HeaderFile
#define _GeomFill_CorrectedFrenet_HeaderFile

#include <Standard.hxx>

#include <NCollection_Array1.hxx>
#include <NCollection_LinearVector.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <GeomFill_TrihedronLaw.hxx>
#include <Standard_Real.hxx>
#include <Standard_Integer.hxx>
#include <GeomAbs_Shape.hxx>
#include <GeomFill_Trihedron.hxx>
class GeomFill_Frenet;

//! Defines a Corrected Frenet Trihedron Law. It starts as
//! the Frenet trihedron and follows the curve without
//! turning around the tangent (rotation minimizing frame).
class GeomFill_CorrectedFrenet : public GeomFill_TrihedronLaw
{

public:
  Standard_EXPORT GeomFill_CorrectedFrenet();

  //! Same as the constructor above, the argument has no effect any more.
  Standard_EXPORT GeomFill_CorrectedFrenet(const bool ForEvaluation);

  Standard_EXPORT occ::handle<GeomFill_TrihedronLaw> Copy() const override;

  //! initialize curve of frenet law
  //! @return true in case if execution end correctly
  Standard_EXPORT bool SetCurve(const occ::handle<Adaptor3d_Curve>& C) override;

  Standard_EXPORT void SetInterval(const double First, const double Last) override;

  //! compute Triedrhon on curve at parameter <Param>
  Standard_EXPORT bool D0(const double Param,
                          gp_Vec&      Tangent,
                          gp_Vec&      Normal,
                          gp_Vec&      BiNormal) override;

  //! compute Triedrhon and derivative Trihedron on curve
  //! at parameter <Param>
  //! Warning : It used only for C1 or C2 approximation
  Standard_EXPORT bool D1(const double Param,
                          gp_Vec&      Tangent,
                          gp_Vec&      DTangent,
                          gp_Vec&      Normal,
                          gp_Vec&      DNormal,
                          gp_Vec&      BiNormal,
                          gp_Vec&      DBiNormal) override;

  //! compute Trihedron on curve
  //! first and second derivatives.
  //! Warning : It used only for C2 approximation
  Standard_EXPORT bool D2(const double Param,
                          gp_Vec&      Tangent,
                          gp_Vec&      DTangent,
                          gp_Vec&      D2Tangent,
                          gp_Vec&      Normal,
                          gp_Vec&      DNormal,
                          gp_Vec&      D2Normal,
                          gp_Vec&      BiNormal,
                          gp_Vec&      DBiNormal,
                          gp_Vec&      D2BiNormal) override;

  //! Returns the number of intervals for continuity
  //! <S>.
  //! May be one if Continuity(me) >= <S>
  Standard_EXPORT int NbIntervals(const GeomAbs_Shape S) const override;

  //! Stores in <T> the parameters bounding the intervals
  //! of continuity <S>.
  //!
  //! The array must provide enough room to accommodate
  //! for the parameters. i.e. T.Length() > NbIntervals()
  Standard_EXPORT void Intervals(NCollection_Array1<double>& T,
                                 const GeomAbs_Shape         S) const override;

  //! Tries to define the best trihedron mode
  //! for the curve. It can be:
  //! - Frenet
  //! - CorrectedFrenet
  //! - DiscreteTrihedron
  //! Warning: the curve must be set by method SetCurve.
  Standard_EXPORT GeomFill_Trihedron EvaluateBestMode();

  //! Get average value of Tangent(t) and Normal(t) it is useful to
  //! make fast approximation of rational surfaces.
  Standard_EXPORT void GetAverageLaw(gp_Vec& ATangent, gp_Vec& ANormal, gp_Vec& ABiNormal) override;

  //! Say if the law is Constant.
  Standard_EXPORT bool IsConstant() const override;

  //! Return True.
  Standard_EXPORT bool IsOnlyBy3dCurve() const override;

  DEFINE_STANDARD_RTTIEXT(GeomFill_CorrectedFrenet, GeomFill_TrihedronLaw)

private:
  //! Point of the curve with its tangent and the normal of the frame.
  struct Node
  {
    double Param = 0.;
    gp_Pnt Pnt;
    gp_Vec Tangent;
    gp_Vec Normal;
  };

  //! Carries the normal from the start of the curve to its end.
  Standard_EXPORT void Init();

  //! Carries the normal of a node to another parameter in one step.
  Node nextNode(const Node& theNode, const double theParam) const;

  //! Adds the nodes needed from the given one up to a parameter, and returns the node there.
  Node addNodes(const Node& theNode, const double theLast, const double theMinStep);

  //! Replaces the normal and the binormal of Frenet.
  void correct(const double  theParam,
               const gp_Vec& theTangent,
               gp_Vec&       theNormal,
               gp_Vec&       theBiNormal) const;

  //! Finds the bounds of the intervals of continuity: the frame is as smooth as the tangent.
  void findIntervals(const GeomAbs_Shape               theShape,
                     NCollection_LinearVector<double>& theBounds) const;

  occ::handle<GeomFill_Frenet>     frenet;
  bool                             isFrenet; //!< a conic or a line, the frame of Frenet is used
  NCollection_LinearVector<Node>   myNodes;  //!< sorted by parameter
  NCollection_LinearVector<double> myJumps;  //!< parameters where the tangent jumps
};

#endif // _GeomFill_CorrectedFrenet_HeaderFile

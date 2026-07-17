#ifndef Foam_DGGenerals_H
#define Foam_DGGenerals_H

// OpenFOAM and equation-independent DG infrastructure.
#include "fvCFD.H"
#include "dgGeomMesh.H"

#include "dgField.H"
#include "dgExpr.H"
#include "dgMath.H"
#include "dgBasisField.H"

#include "dgLimiterManager.H"
#include "dgMassProjection.H"
#include "dgTimeDiscretization.H"

#include "dgConvectiveTerm.H"
#include "dgDiffusiveTerm.H"
#include "dgSourceTerm.H"
#include "dgResidual.H"
#include "auxEqnResidual.H"

#include <optional>

#endif

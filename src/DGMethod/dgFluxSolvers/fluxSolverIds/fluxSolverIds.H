/*---------------------------------------------------------------------------*\
  Stable identifiers for GPU-dispatched DG flux solvers.
\*---------------------------------------------------------------------------*/

#ifndef Foam_fluxSolverIds_H
#define Foam_fluxSolverIds_H

#include "label.H"

#define FOAM_CONVECTIVE_FLUX_SOLVER_IDS(Model) \
    Model(central, 1)                            \
    Model(LaxFriedrichs, 2)                      \
    Model(AUSM, 3)                               \
    Model(HLLC, 4)                               \
    Model(HLLE, 5)                               \
    Model(Roe, 6)                                \
    Model(ExactToro, 7)

#define FOAM_DIFFUSIVE_FLUX_SOLVER_IDS(Model) \
    Model(dgCentralPenalty, 1)

namespace Foam
{
namespace fluxSolverIds
{

enum class fluxSolverFamily : label
{
    fluxSolverBase = 0,
    convectiveFluxSolver = 1,
    diffusiveFluxSolver = 2
};

enum class convectiveFluxSolver : label
{
    convectiveFluxSolverBase = 0,
#define FOAM_FLUX_ID(Name, Id) Name = Id,
    FOAM_CONVECTIVE_FLUX_SOLVER_IDS(FOAM_FLUX_ID)
#undef FOAM_FLUX_ID
};

enum class diffusiveFluxSolver : label
{
    diffusiveFluxSolverBase = 0,
#define FOAM_FLUX_ID(Name, Id) Name = Id,
    FOAM_DIFFUSIVE_FLUX_SOLVER_IDS(FOAM_FLUX_ID)
#undef FOAM_FLUX_ID
};

template<class Id>
constexpr label toLabel(const Id id)
{
    return static_cast<label>(id);
}

#define FOAM_FLUX_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteConvectiveFluxSolverId(const label id)
{
    switch (id)
    {
        FOAM_CONVECTIVE_FLUX_SOLVER_IDS(FOAM_FLUX_ID_CASE)
        default: return false;
    }
}

inline bool isConcreteDiffusiveFluxSolverId(const label id)
{
    switch (id)
    {
        FOAM_DIFFUSIVE_FLUX_SOLVER_IDS(FOAM_FLUX_ID_CASE)
        default: return false;
    }
}

#undef FOAM_FLUX_ID_CASE

} // End namespace fluxSolverIds
} // End namespace Foam

#endif

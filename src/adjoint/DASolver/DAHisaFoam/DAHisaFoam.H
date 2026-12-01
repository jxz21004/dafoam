/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Child class for DAHisaFoam
    
    This class is modified from the High Speed Aerodynamic (HiSA) solver
    
    Website: https://hisa.gitlab.io/index.html
    Repo: https://gitlab.com/hisa/hisa

\*---------------------------------------------------------------------------*/

#ifndef DAHisaFoam_H
#define DAHisaFoam_H

#include "DASolver.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "pimpleControl.H"
#include "pseudotimeControl.H"
#include "solverModule.H"
#include "fluxScheme.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
      Class DAHisaFoam Declaration
\*---------------------------------------------------------------------------*/

class DAHisaFoam
    : public DASolver
{

protected:
    autoPtr<solverModule> hisaSolverPtr_;

    vector previousFreestream_ = vector::zero;
    scalar previousFreestreamP_ = 0, previousFreestreamT_ = 0;
    bool haveFreestream_ = false;
    bool freestreamCorrected_ = false;
    bool readFreestream(vector& velocity, scalar& pressure, scalar& temperature);
    void correctFreestreamInitialGuess();

    struct HybridReference
    {
        scalarList freestream;
        scalarList scales;
        scalarList residuals;
        label globalCells;
    };
    HashTable<HybridReference> hybridReferences_;

    /// turbulence pointer
    autoPtr<compressible::turbulenceModel> turbulencePtr_;

    /// DATurbulenceModel pointer
    autoPtr<DATurbulenceModel> daTurbulenceModelPtr_;

public:
    TypeName("DAHisaFoam");
    // Constructors

    //- Construct from components
    DAHisaFoam(
        char* argsAll,
        PyObject* pyOptions);

    //- Destructor
    virtual ~DAHisaFoam()
    {
    }

    /// initialize fields and variables
    virtual void initSolver();

    /// solve the primal equations
    virtual label solvePrimal();

    label solveHybrid();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

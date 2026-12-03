#include "DAHisaFoam.H"
#include "HisaPetscNK.H"
#include "IOdictionary.H"
#include "uniformDimensionedFields.H"
#include <iostream>
#include <limits>
#include <streambuf>
#include <memory>

namespace
{

struct NullOutput : std::streambuf
{
    int overflow(int c) override
    {
        return c;
    }
};

struct Quiet
{
    NullOutput sink;
    std::streambuf* previousBuffer;

    explicit Quiet(bool quiet)
        : previousBuffer(quiet ? std::cout.rdbuf(&sink) : nullptr)
    {
    }

    ~Quiet()
    {
        if (previousBuffer)
        {
            std::cout.rdbuf(previousBuffer);
        }
    }
};

}

namespace Foam
{

label DAHisaFoam::solveHybrid()
{
#ifdef CODI_ADR
    FatalErrorInFunction
        << "Hybrid primal must run through the native solver, not the reverse AD instance"
        << exit(FatalError);
    return 1;
#else
    const dictionary& daOptions = daOptionPtr_->getAllOptions();
    const word scenario = daOptions.get<word>("hisaHybridScenario");
    dictionary cfg(meshPtr_->solutionDict().subDict("hisaHybrid"));
    cfg.merge(daOptions.subDict("hisaHybridScenarios").subOrEmptyDict(scenario));

    solverModule& solver = hisaSolverPtr_();
    Time& time = runTimePtr_();
    if (!solver.steadyState() || daOptionPtr_->getOption<word>("adjStateOrdering") != "state")
    {
        FatalErrorInFunction
            << "Hybrid requires steady state and adjStateOrdering=state" << exit(FatalError);
    }
    const label localCells = getNLocalCells(), localStates = getNLocalAdjointStates();
    if (localStates != 6 * localCells || !meshPtr_->foundObject<volScalarField>("nuTilda"))
    {
        FatalErrorInFunction
            << "Hybrid currently supports U,p,T,nuTilda RANS only" << exit(FatalError);
    }

    const label maxIterations = cfg.lookupOrDefault<label>("ncycles", 8000);
    const label minPTCIterations = cfg.lookupOrDefault<label>("ptcMinIterations", 10);
    const label monitorInterval = cfg.lookupOrDefault<label>("monitorInterval", 10);
    const label minRecoverySteps = cfg.lookupOrDefault<label>("ptcRecoverySteps", 10);
    const double switchTol = cfg.lookupOrDefault<scalar>("nkSwitchTol", 1e-6);
    const double referenceRelTol = cfg.lookupOrDefault<scalar>("steadyRelTol", 1e-8);
    const double absTol = cfg.lookupOrDefault<scalar>("steadyAbsTol", 1e-14);
    const double callRelTol = cfg.lookupOrDefault<scalar>("steadyCallRelTol", 0);
    if (!std::isfinite(callRelTol) || callRelTol < 0 || callRelTol >= 1)
    {
        FatalErrorInFunction << "steadyCallRelTol must be in [0, 1)" << exit(FatalError);
    }
    const bool useCallTol = callRelTol > 0;
    const bool coupledCall = useCallTol && daOptions.get<bool>("hisaHybridCoupling");
    if (coupledCall)
    {
        time.setTime(0.0, 0);
    }

    wordList monitors;
    if (cfg.found("monitors"))
    {
        cfg.lookup("monitors") >> monitors;
    }
    else
    {
        monitors.setSize(6);
        monitors[0] = "relative";
        monitors[1] = "absolute";
        monitors[2] = "ksp";
        monitors[3] = "linear";
        monitors[4] = "alpha";
        monitors[5] = "cfl";
    }
    auto show = [&](const word& key)
    {
        return monitors.found(key);
    };
    forAll(monitors, i)
    {
        if (
            monitors[i] != "relative" && monitors[i] != "absolute"
            && monitors[i] != "blocks" && monitors[i] != "combined"
            && monitors[i] != "ksp" && monitors[i] != "linear"
            && monitors[i] != "alpha" && monitors[i] != "cfl")
        {
            FatalErrorInFunction << "Unknown hybrid monitor " << monitors[i] << exit(FatalError);
        }
    }

    const bool detailed = cfg.lookupOrDefault<bool>("detailed", false);
    if (
        maxIterations < 1 || minPTCIterations < 0 || monitorInterval < 1
        || minRecoverySteps < 0 || referenceRelTol <= 0 || switchTol < referenceRelTol)
    {
        FatalErrorInFunction
            << "Invalid hisaHybrid thresholds or iteration limits" << exit(FatalError);
    }

    hisaNK::Options nkOptions;
    nkOptions.subspace = cfg.lookupOrDefault<label>("nkSubspace", 60);
    nkOptions.maxLinear = cfg.lookupOrDefault<label>("nkMaxLinearIterations", 60);
    nkOptions.overlap = cfg.lookupOrDefault<label>("nkASMOverlap", 1);
    nkOptions.fill = cfg.lookupOrDefault<label>("nkILUFill", 2);
    nkOptions.lag = cfg.lookupOrDefault<label>("nkJacobianLag", 20);
    nkOptions.rtol = cfg.lookupOrDefault<scalar>("nkLinearTol", .3);
    nkOptions.ew = cfg.lookupOrDefault<bool>("nkUseEW", true);
    nkOptions.stagnationTol = cfg.lookupOrDefault<scalar>("nkLinearStagnationTol", .99);
    word lineSearch = cfg.lookupOrDefault<word>("nkLineSearch", "relaxedCubic");
    // Former option value: adflowCubic. Use relaxedCubic.
    if (lineSearch != "relaxedCubic" && lineSearch != "strictCubic")
    {
        FatalErrorInFunction << "Unknown nkLineSearch " << lineSearch << exit(FatalError);
    }
    nkOptions.relaxedCubic = lineSearch == "relaxedCubic";
    nkOptions.minStep = cfg.lookupOrDefault<scalar>("nkMinLineSearchStep", .01);
    nkOptions.turbulenceStart = 5 * localCells;

    // The state vector stores the velocity components first, followed by p, T and nuTilda.
    const dictionary scaling = daOptionPtr_->getAllOptions().subDict("normalizeStates");
    scalarList scales(4);
    wordList names(4);
    names[0] = "U";
    names[1] = "p";
    names[2] = "T";
    names[3] = "nuTilda";
    forAll(scales, i)
    {
        scales[i] = scaling.get<scalar>(names[i]);
        if (scales[i] <= 0)
        {
            FatalErrorInFunction << "Invalid state scale" << exit(FatalError);
        }
    }

    auto stateBlock = [&](label i) -> label
    {
        return i < 3 * localCells ? 0 : (i < 4 * localCells ? 1 : (i < 5 * localCells ? 2 : 3));
    };

    auto readScaledState = [&]()
    {
        scalarField dimensionalState(localStates);
        getOFFields(dimensionalState.data());
        hisaNK::Array scaledState(localStates);
        forAll(dimensionalState, i)
        {
            double stateValue;
            assignValueCheckAD(stateValue, dimensionalState[i]);
            scaledState[i] = stateValue / scales[stateBlock(i)];
        }
        return scaledState;
    };

    auto evaluateResidual = [&](const hisaNK::Array& scaledState)
    {
        Quiet quiet(!detailed);
        scalarField dimensionalState(localStates);
        forAll(dimensionalState, i)
        {
            dimensionalState[i] = scaledState[i] * scales[stateBlock(i)];
        }
        updateOFFields(dimensionalState.data());
        hisaNK::Array residualValues(localStates);
        getResiduals(residualValues.data());
        return residualValues;
    };

    auto admissible = [&](const hisaNK::Array& scaledState)
    {
        int admissibleLocal = 1, admissibleGlobal = 0;
        for (label i = 0; i < localStates; ++i)
        {
            if (
                !std::isfinite(scaledState[i])
                || (i >= 3 * localCells && i < 5 * localCells && scaledState[i] <= 0)
                || (i >= 5 * localCells && scaledState[i] < 0))
            {
                admissibleLocal = 0;
            }
        }
        MPI_Allreduce(
            &admissibleLocal, &admissibleGlobal, 1, MPI_INT, MPI_MIN, PETSC_COMM_WORLD);
        return admissibleGlobal != 0;
    };

    auto blockRms = [&](const hisaNK::Array& residualValues)
    {
        double localSquared[4] = {0, 0, 0, 0}, globalSquared[4];
        for (label i = 0; i < localStates; ++i)
        {
            localSquared[stateBlock(i)] += residualValues[i] * residualValues[i];
        }
        MPI_Allreduce(localSquared, globalSquared, 4, MPI_DOUBLE, MPI_SUM, PETSC_COMM_WORLD);

        scalarList result(4);
        label cellCount = returnReduce(localCells, sumOp<label>());
        forAll(result, i)
        {
            result[i] = std::sqrt(globalSquared[i] / (cellCount * (i == 0 ? 3 : 1)));
        }
        return result;
    };

    hisaNK::Array scaledState = readScaledState(), residualValues = evaluateResidual(scaledState);
    scalarList initialBlockRms = blockRms(residualValues);
    const label globalCells = returnReduce(localCells, sumOp<label>());
    label iteration = 0, nkIterations = 0, recoverySteps = minRecoverySteps;
    word stage = "PTC";
    IOdictionary saved(
        IOobject(
            "hisaHybridState", time.timeName(), "uniform", meshPtr_(),
            IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false));
    const bool reset = coupledCall || cfg.lookupOrDefault<bool>("resetBaseline", false);
    const bool resume = saved.found("initialResidual") && !reset;
    if (resume)
    {
        saved.lookup("initialResidual") >> initialBlockRms;
        saved.lookup("stage") >> stage;
        iteration = saved.get<label>("outerIteration");
        nkIterations = saved.get<label>("nkIteration");
        recoverySteps = saved.get<label>("recoverySteps");
        scalarList savedScales;
        saved.lookup("stateScales") >> savedScales;
        if (
            savedScales != scales || initialBlockRms.size() != 4
            || saved.get<label>("globalCells") != globalCells)
        {
            FatalErrorInFunction
                << "Hybrid checkpoint incompatible with state scales or mesh size"
                << exit(FatalError);
        }
    }
    else if (time.value() != 0 && !reset)
    {
        FatalErrorInFunction
            << "Restart missing hisaHybridState. "
               "Supply a compatible checkpoint or explicitly resetBaseline."
            << exit(FatalError);
    }
    if (stage != "PTC" && stage != "NK")
    {
        FatalErrorInFunction << "Invalid saved stage" << exit(FatalError);
    }

    scalarList freestream;
    bool resumeReference = false;
    if (useCallTol)
    {
        // Evaluate a uniform field with the active scenario's mesh and boundary conditions.
        const dictionary& initialConditions = daOptions.subDict("primalInitCondition");
        const scalarList velocity(initialConditions.get<scalarList>("U"));
        if (velocity.size() != 3)
        {
            FatalErrorInFunction
                << "primalInitCondition.U must contain three values" << exit(FatalError);
        }
        freestream = {
            velocity[0], velocity[1], velocity[2],
            initialConditions.get<scalar>("p"), initialConditions.get<scalar>("T"),
            initialConditions.get<scalar>("nuTilda")};
        if (resume && saved.found("referenceFreestream"))
        {
            if (
                saved.get<word>("scenario") != scenario
                || saved.get<scalarList>("referenceFreestream") != freestream)
            {
                FatalErrorInFunction
                    << "Hybrid checkpoint has a different scenario or freestream. "
                    << "Use resetBaseline true to start a new solve." << exit(FatalError);
            }
            resumeReference = true;
        }
        else if (
            hybridReferences_.found(scenario)
            && hybridReferences_[scenario].freestream == freestream
            && hybridReferences_[scenario].scales == scales
            && hybridReferences_[scenario].globalCells == globalCells)
        {
            initialBlockRms = hybridReferences_[scenario].residuals;
        }
        else
        {
            hisaNK::Array uniformState(localStates);
            forAll(uniformState, i)
            {
                const label blockIndex = stateBlock(i);
                const label component = blockIndex == 0 ? i % 3 : blockIndex + 2;
                uniformState[i] = freestream[component] / scales[blockIndex];
            }
            if (!admissible(uniformState))
            {
                FatalErrorInFunction
                    << "Invalid uniform reference in primalInitCondition" << exit(FatalError);
            }
            initialBlockRms = blockRms(evaluateResidual(uniformState));
            residualValues = evaluateResidual(scaledState);
        }
        hybridReferences_.set(
            scenario, HybridReference{freestream, scales, initialBlockRms, globalCells});
    }

    // Weight each residual component by its fixed initial block RMS.
    forAll(initialBlockRms, i)
    {
        if (!std::isfinite(initialBlockRms[i]) || initialBlockRms[i] < 0)
        {
            FatalErrorInFunction << "Invalid initial residual" << exit(FatalError);
        }
    }
    hisaNK::Array weights(localStates);
    for (label i = 0; i < localStates; ++i)
    {
        weights[i] = 1 / std::max(double(initialBlockRms[stateBlock(i)]), 1e-30);
    }
    auto scaledNorm = [&](const hisaNK::Array& residualVector)
    {
        hisaNK::Array scaled(residualVector);
        forAll(scaled, i)
        {
            scaled[i] *= weights[i];
        }
        return hisaNK::norm(scaled);
    };

    double referenceNormSquared = 0;
    forAll(initialBlockRms, i)
    {
        double normalizedRms = initialBlockRms[i] / std::max(double(initialBlockRms[i]), 1e-30);
        referenceNormSquared += globalCells * (i == 0 ? 3 : 1) * normalizedRms * normalizedRms;
    }
    double referenceNorm = std::sqrt(referenceNormSquared);
    if ((resumeReference || (!useCallTol && !reset)) && saved.found("initialTotalResidual"))
    {
        referenceNorm = saved.get<scalar>("initialTotalResidual");
    }
    if (!std::isfinite(referenceNorm) || referenceNorm < 0)
    {
        FatalErrorInFunction << "Invalid total residual baseline" << exit(FatalError);
    }

    const double callStartNorm = useCallTol
        ? (resumeReference ? saved.get<scalar>("callStartResidual") : scaledNorm(residualValues))
        : 0;
    if (!std::isfinite(callStartNorm) || callStartNorm < 0)
    {
        FatalErrorInFunction << "Invalid CFD call starting residual" << exit(FatalError);
    }
    label ptcIterations = iteration - nkIterations;
    if (ptcIterations < 0)
    {
        FatalErrorInFunction << "Invalid checkpoint iteration counts" << exit(FatalError);
    }

    const dictionary pseudoTime = meshPtr_->solutionDict().subDict("pseudoTime");
    const dictionary flowSolver = meshPtr_->solutionDict().subDict("flowSolver");
    if (
        pseudoTime.lookupOrDefault<bool>("resetPseudo", false)
        || flowSolver.subOrEmptyDict("GMRES").lookupOrDefault<bool>("limitedUpdate", false))
    {
        FatalErrorInFunction
            << "Hybrid total-residual CFL requires resetPseudo=false and limitedUpdate=false; "
               "avoid competing CFL controllers"
            << exit(FatalError);
    }
    scalar initialCFL = pseudoTime.lookupOrDefault<scalar>("pseudoCoNum", 1);
    if (!reset && saved.found("initialCFL"))
    {
        initialCFL = saved.get<scalar>("initialCFL");
    }
    if (!std::isfinite(initialCFL) || initialCFL <= 0)
    {
        FatalErrorInFunction << "Invalid initial CFL" << exit(FatalError);
    }

    uniformDimensionedScalarField hybridRelativeResidual(
        IOobject(
            "hybridRelativeResidual", time.timeName(), meshPtr_(),
            IOobject::NO_READ, IOobject::NO_WRITE),
        dimensionedScalar("relative", dimless, 1));
    uniformDimensionedScalarField hybridInitialCFL(
        IOobject(
            "hybridInitialCFL", time.timeName(), meshPtr_(),
            IOobject::NO_READ, IOobject::NO_WRITE),
        dimensionedScalar("initialCFL", dimless, initialCFL));
    IOdictionary nativeMonitor(
        IOobject(
            "nativeCFLMonitor", time.timeName(), meshPtr_(),
            IOobject::NO_READ, IOobject::NO_WRITE));
    const bool nativeCFL = cfg.lookupOrDefault<bool>("nativePTCCFL", false);

    bool coloringReady = false;
    auto buildPreconditioner = [&]()
    {
        Quiet quiet(!detailed);
        evaluateResidual(scaledState);
        if (!coloringReady)
        {
            runColoring();
            coloringReady = true;
        }
        Mat matrix;
        hisaNK::check(MatCreate(PETSC_COMM_WORLD, &matrix));
        calcdRdWT(1, matrix);
        hisaNK::check(MatTranspose(matrix, MAT_INPLACE_MATRIX, &matrix));
        return matrix;
    };

    std::unique_ptr<hisaNK::Solver> nk(
        new hisaNK::Solver(nkOptions, weights, evaluateResidual, admissible, buildPreconditioner));
    const label solveStartIteration = iteration;
    const label minimumNewIterations = freestreamCorrected_
        ? max(label(1), daOptionPtr_->getOption<label>("primalMinIters"))
        : 0;

    auto persist = [&](const word& status)
    {
        const unsigned int precision = IOstream::defaultPrecision();
        if (useCallTol)
        {
            IOstream::defaultPrecision(
                std::max(precision, unsigned(std::numeric_limits<scalar>::max_digits10)));
        }
        IOdictionary checkpoint(
            IOobject(
                "hisaHybridState", time.timeName(), "uniform", meshPtr_(),
                IOobject::NO_READ, IOobject::NO_WRITE, false));
        checkpoint.add("initialResidual", initialBlockRms);
        checkpoint.add("initialTotalResidual", referenceNorm);
        checkpoint.add("initialCFL", initialCFL);
        checkpoint.add("ptcIteration", ptcIterations);
        checkpoint.add("stateScales", scales);
        checkpoint.add("globalCells", globalCells);
        checkpoint.add("outerIteration", iteration);
        checkpoint.add("nkIteration", nkIterations);
        checkpoint.add("stage", stage);
        checkpoint.add("recoverySteps", recoverySteps);
        checkpoint.add("status", status);
        if (useCallTol)
        {
            checkpoint.add("scenario", scenario);
            checkpoint.add("referenceFreestream", freestream);
            checkpoint.add("callStartResidual", callStartNorm);
        }
        checkpoint.regIOobject::write();
        if (useCallTol)
        {
            IOstream::defaultPrecision(precision);
        }
    };

    if (useCallTol)
    {
        Info << "Hybrid scenario " << scenario << " referenceResidual " << referenceNorm
             << " callStartResidual " << callStartNorm << " referenceRelTol " << referenceRelTol
             << " callRelTol " << callRelTol << " absTol " << absTol << endl;
    }
    Info << "Hybrid initialResidual " << initialBlockRms
         << " initialTotalResidual " << referenceNorm
         << " cumulative iteration " << iteration << " stage " << stage << endl;

    word status = "maxIterations";
    hisaNK::Result nkResult;
    word convergenceReason("none");
    word lastSolveStage("none");
    while (true)
    {
        scalarList residualBlocks = blockRms(residualValues);
        const double absoluteResidual = scaledNorm(residualValues);
        const double relativeResidual = absoluteResidual / std::max(referenceNorm, 1e-30);
        const double callRelativeResidual = useCallTol
            ? absoluteResidual / std::max(callStartNorm, 1e-30)
            : 0;
        if (!std::isfinite(absoluteResidual))
        {
            FatalErrorInFunction << "Nonfinite hybrid residual" << exit(FatalError);
        }
        hybridRelativeResidual.value() = relativeResidual;
        const bool referenceConverged = relativeResidual <= referenceRelTol;
        const bool callConverged = useCallTol && callRelativeResidual <= callRelTol;
        const bool converged = (absoluteResidual <= absTol || referenceConverged || callConverged)
            && iteration - solveStartIteration >= minimumNewIterations;
        if (iteration % monitorInterval == 0 || converged || iteration >= maxIterations)
        {
            Info << "Hybrid " << iteration << ' ' << stage;
            Info << " relative " << relativeResidual << " absolute " << absoluteResidual;
            if (useCallTol)
            {
                Info << " callRelative " << callRelativeResidual;
            }
            if (nativeCFL && stage == "PTC")
            {
                if (
                    lastSolveStage == "PTC"
                    && nativeMonitor.lookupOrDefault<label>("timeIndex", -1) == time.timeIndex())
                {
                    Info << " cflResidual " << nativeMonitor.get<scalar>("current")
                         << " cflReference " << nativeMonitor.get<scalar>("reference");
                }
                else
                {
                    Info << " cflResidual n/a";
                }
            }
            if (show("blocks"))
            {
                Info << " blockRMS " << residualBlocks;
            }
            if (show("combined"))
            {
                Info << " combined " << relativeResidual;
            }
            if (show("cfl"))
            {
                if (stage == "PTC")
                {
                    const auto* cfl =
                        meshPtr_->cfindObject<uniformDimensionedScalarField>("pseudoCoNum");
                    if (cfl)
                    {
                        Info << " CFL " << cfl->value();
                    }
                    if (
                        lastSolveStage == "PTC"
                        && meshPtr_->foundObject<IOdictionary>("hisaCFLPlateauState"))
                    {
                        const auto& history =
                            meshPtr_->lookupObject<IOdictionary>("hisaCFLPlateauState");
                        if (history.lookupOrDefault<label>("lastIndex", -1) == time.timeIndex())
                        {
                            Info << " plateauIntegral " << history.get<scalar>("integral");
                            const scalar target = history.get<scalar>("targetCFL");
                            if (
                                cfl && mag(target - cfl->value())
                                    > SMALL * max(scalar(1), mag(cfl->value())))
                            {
                                Info << " targetCFL " << target;
                            }
                            if (history.found("lastDecay"))
                            {
                                Info << " plateauDecay " << history.get<scalar>("lastDecay");
                            }
                        }
                    }
                    if (meshPtr_->foundObject<volScalarField>("pseudoCoField"))
                    {
                        const scalarField& localCFL =
                            meshPtr_->lookupObject<volScalarField>("pseudoCoField").primitiveField();
                        Info << " localCFL[min,max] " << gMin(localCFL) << ' ' << gMax(localCFL);
                    }
                }
            }
            if (stage == "NK" && lastSolveStage == "NK")
            {
                if (show("ksp"))
                {
                    Info << " KSP " << nkResult.iterations;
                }
                if (show("linear"))
                {
                    Info << " linRel " << nkResult.linear;
                }
                if (show("alpha"))
                {
                    Info << " alpha " << nkResult.alpha
                         << " ls " << (nkResult.minimumStep ? "minimumStep" : "sufficientDecrease")
                         << " prelimited " << nkResult.prelimited;
                }
            }
            if (
                stage == "PTC" && lastSolveStage == "PTC"
                && meshPtr_->foundObject<IOdictionary>("hisaPTCGMRESPerformance"))
            {
                const IOdictionary& performance =
                    meshPtr_->lookupObject<IOdictionary>("hisaPTCGMRESPerformance");
                if (performance.lookupOrDefault<label>("timeIndex", -1) == time.timeIndex())
                {
                    if (show("ksp"))
                    {
                        Info << " GMRES " << performance.lookupOrDefault<label>("steps", 0)
                             << " cycles " << performance.lookupOrDefault<label>("cycles", 0);
                    }
                    if (show("linear"))
                    {
                        Info << " linRelMax " << performance.lookupOrDefault<scalar>("relativeMax", 0)
                             << " linearStop " << performance.lookupOrDefault<word>("reason", "unknown");
                    }
                }
            }
            Info << endl;
        }

        if (converged)
        {
            status = "converged";
            convergenceReason = referenceConverged ? "referenceRelative"
                                                  : (callConverged ? "callRelative" : "absolute");
            break;
        }
        if (iteration >= maxIterations)
        {
            status = "maxIterations";
            break;
        }
        bool running;
        {
            Quiet quiet(!detailed);
            running = time.run();
        }
        if (!running)
        {
            status = "endTime";
            break;
        }

        if (stage == "NK" && (relativeResidual > switchTol || ptcIterations < minPTCIterations))
        {
            Info << "Hybrid NK -> PTC: ";
            if (relativeResidual > switchTol)
            {
                Info << "relative residual " << relativeResidual
                     << " exceeded nkSwitchTol " << switchTol;
            }
            else
            {
                Info << "minimum PTC requirement";
            }
            Info << endl;
            stage = "PTC";
            recoverySteps = 0;
            nk->restart();
        }
        if (
            stage == "PTC" && relativeResidual <= switchTol
            && ptcIterations >= minPTCIterations && recoverySteps >= minRecoverySteps)
        {
            Info << "Hybrid PTC -> NK: switch threshold reached" << endl;
            stage = "NK";
            nk->restart();
        }

        {
            Quiet quiet(!detailed);
            solver.preTimeIncrement();
            time++;
        }
        ++iteration;
        lastSolveStage = stage;
        if (stage == "NK")
        {
            ++nkIterations;
            nkResult = nk->step(scaledState);
            residualValues = evaluateResidual(scaledState);
            if (nkResult.retries)
            {
                Info << "Hybrid NK PC rebuilt after linear stagnation: firstLinRel "
                     << nkResult.firstLinear << " retryLinRel " << nkResult.linear
                     << " totalKSP " << nkResult.iterations << endl;
            }
            if (nkResult.stagnated)
            {
                Info << "Hybrid NK linear solve still stagnant after rebuild; ";
                if (nkResult.accepted)
                {
                    Info << "accepted nonlinear trial at alpha " << nkResult.alpha
                         << (nkResult.minimumStep ? " (minimum step)" : " (sufficient decrease)");
                }
                else
                {
                    Info << "restored base state and returning to PTC";
                }
                Info << endl;
            }
            if (!nkResult.accepted)
            {
                Info << "Hybrid NK -> PTC: rejected update, KSP reason " << nkResult.reason << endl;
                stage = "PTC";
                recoverySteps = 0;
                nk->restart();
            }
        }
        else
        {
            {
                Quiet quiet(!detailed);
                solver.beginTimeStep();
                if (!solver.solnControl().loop())
                {
                    FatalErrorInFunction << "PTC stopped before hybrid controller" << exit(FatalError);
                }
                solver.outerIteration();
                // Use the same derived fields and boundary fluxes for the
                // segregated SA update and the hybrid steady residual.
                this->updateStateBoundaryConditions();
                daTurbulenceModelPtr_->correct(detailed);
            }
            scaledState = readScaledState();
            residualValues = evaluateResidual(scaledState);
            ++recoverySteps;
            ++ptcIterations;
        }

        {
            Quiet quiet(!detailed);
            calcAllFunctions(detailed);
        }
        if (time.writeTime())
        {
            Quiet quiet(!detailed);
            time.write();
            persist("running");
        }
    }

    evaluateResidual(scaledState);
    {
        Quiet quiet(!detailed);
        time.writeNow();
        persist(status);
    }
    primalFinalTimeIndex_ = time.timeIndex();
    Info << "Hybrid finished: " << status << " iteration " << iteration
         << " NK iterations " << nkIterations << endl;
    if (useCallTol && status == "converged")
    {
        Info << "Hybrid convergence criterion: " << convergenceReason << endl;
    }
    return status == "converged" ? 0 : 1;
#endif
}

} // End namespace Foam

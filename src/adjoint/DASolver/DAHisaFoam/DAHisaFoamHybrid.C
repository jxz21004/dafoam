#include "DAHisaFoam.H"
#include "HisaPetscNK.H"
#include "IOdictionary.H"
#include "uniformDimensionedFields.H"
#include <iostream>
#include <limits>
#include <streambuf>
#include <memory>
namespace {
struct NullOutput : std::streambuf {int overflow(int c) override {return c;}};
struct Quiet {
    NullOutput sink; std::streambuf* old;
    explicit Quiet(bool quiet):old(quiet?std::cout.rdbuf(&sink):nullptr){}
    ~Quiet(){if(old)std::cout.rdbuf(old);}
};
}
namespace Foam {
label DAHisaFoam::solveHybrid()
{
#ifdef CODI_ADR
    FatalErrorInFunction<<"Hybrid primal must run through the native solver, not the reverse AD instance"<<exit(FatalError);
    return 1;
#else
    const dictionary& daOptions = daOptionPtr_->getAllOptions();
    const word scenario = daOptions.get<word>("hisaHybridScenario");
    dictionary cfg(meshPtr_->solutionDict().subDict("hisaHybrid"));
    cfg.merge(daOptions.subDict("hisaHybridScenarios").subOrEmptyDict(scenario));
    solverModule& solver=hisaSolverPtr_(); Time& time=runTimePtr_();
    if(!solver.steadyState() || daOptionPtr_->getOption<word>("adjStateOrdering")!="state")
        FatalErrorInFunction<<"Hybrid requires steady state and adjStateOrdering=state"<<exit(FatalError);
    const label nc=getNLocalCells(),ns=getNLocalAdjointStates();
    if(ns!=6*nc || !meshPtr_->foundObject<volScalarField>("nuTilda"))
        FatalErrorInFunction<<"Hybrid currently supports U,p,T,nuTilda RANS only"<<exit(FatalError);
    const label maxOuter=cfg.lookupOrDefault<label>("ncycles",8000);
    const label ptcMin=cfg.lookupOrDefault<label>("ptcMinIterations",10);
    const label interval=cfg.lookupOrDefault<label>("monitorInterval",10);
    const label recoveryMin=cfg.lookupOrDefault<label>("ptcRecoverySteps",10);
    const double switchTol=cfg.lookupOrDefault<scalar>("nkSwitchTol",1e-6);
    const double finalTol=cfg.lookupOrDefault<scalar>("steadyRelTol",1e-8);
    const double absTol=cfg.lookupOrDefault<scalar>("steadyAbsTol",1e-14);
    const double callTol = cfg.lookupOrDefault<scalar>("steadyCallRelTol", 0);
    if (!std::isfinite(callTol) || callTol < 0 || callTol >= 1)
        FatalErrorInFunction << "steadyCallRelTol must be in [0, 1)" << exit(FatalError);
    const bool useCallTol = callTol > 0;
    const bool coupledCall = useCallTol && daOptions.get<bool>("hisaHybridCoupling");
    if (coupledCall) time.setTime(0.0, 0);
    wordList monitors;
    if(cfg.found("monitors")) cfg.lookup("monitors")>>monitors;
    else {monitors.setSize(6);monitors[0]="relative";monitors[1]="absolute";monitors[2]="ksp";monitors[3]="linear";monitors[4]="alpha";monitors[5]="cfl";}
    auto show=[&](const word& key){return monitors.found(key);};
    forAll(monitors,i) if(monitors[i]!="relative"&&monitors[i]!="absolute"&&monitors[i]!="blocks"&&monitors[i]!="combined"&&monitors[i]!="ksp"&&monitors[i]!="linear"&&monitors[i]!="alpha"&&monitors[i]!="cfl") FatalErrorInFunction<<"Unknown hybrid monitor "<<monitors[i]<<exit(FatalError);
    const bool detailed=cfg.lookupOrDefault<bool>("detailed",false);
    if(maxOuter<1||ptcMin<0||interval<1||recoveryMin<0||finalTol<=0||switchTol<finalTol)
        FatalErrorInFunction<<"Invalid hisaHybrid thresholds or iteration limits"<<exit(FatalError);
    hisaNK::Options opts;opts.subspace=cfg.lookupOrDefault<label>("nkSubspace",60);opts.maxLinear=cfg.lookupOrDefault<label>("nkMaxLinearIterations",60);
    opts.overlap=cfg.lookupOrDefault<label>("nkASMOverlap",1);opts.fill=cfg.lookupOrDefault<label>("nkILUFill",2);opts.lag=cfg.lookupOrDefault<label>("nkJacobianLag",20);opts.rtol=cfg.lookupOrDefault<scalar>("nkLinearTol",.3);opts.ew=cfg.lookupOrDefault<bool>("nkUseEW",true);
    opts.stagnationTol=cfg.lookupOrDefault<scalar>("nkLinearStagnationTol",.99);
    word lineSearch=cfg.lookupOrDefault<word>("nkLineSearch","relaxedCubic");
    // Former option value: adflowCubic. Use relaxedCubic.
    if(lineSearch!="relaxedCubic" && lineSearch!="strictCubic")
        FatalErrorInFunction<<"Unknown nkLineSearch "<<lineSearch<<exit(FatalError);
    opts.relaxedCubic=lineSearch=="relaxedCubic";
    opts.minStep=cfg.lookupOrDefault<scalar>("nkMinLineSearchStep",.01);
    opts.turbulenceStart=5*nc;
    const dictionary scaling=daOptionPtr_->getAllOptions().subDict("normalizeStates");
    scalarList scales(4);wordList names(4);names[0]="U";names[1]="p";names[2]="T";names[3]="nuTilda";
    forAll(scales,i) {scales[i]=scaling.get<scalar>(names[i]);if(scales[i]<=0)FatalErrorInFunction<<"Invalid state scale"<<exit(FatalError);}
    auto block=[&](label i)->label{return i<3*nc?0:(i<4*nc?1:(i<5*nc?2:3));};
    auto state=[&](){scalarField raw(ns);getOFFields(raw.data());hisaNK::Array z(ns);forAll(raw,i){double v;assignValueCheckAD(v,raw[i]);z[i]=v/scales[block(i)];}return z;};
    auto residual=[&](const hisaNK::Array&z){Quiet q(!detailed);scalarField w(ns);forAll(w,i)w[i]=z[i]*scales[block(i)];updateOFFields(w.data());hisaNK::Array r(ns);getResiduals(r.data());return r;};
    auto admissible=[&](const hisaNK::Array&z){int ok=1,global=0;for(label i=0;i<ns;++i)if(!std::isfinite(z[i])||(i>=3*nc&&i<5*nc&&z[i]<=0)||(i>=5*nc&&z[i]<0))ok=0;MPI_Allreduce(&ok,&global,1,MPI_INT,MPI_MIN,PETSC_COMM_WORLD);return global!=0;};
    auto norms=[&](const hisaNK::Array&r){double sum[4]={0,0,0,0},total[4];for(label i=0;i<ns;++i)sum[block(i)]+=r[i]*r[i];MPI_Allreduce(sum,total,4,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD);scalarList result(4);label globalN=returnReduce(nc,sumOp<label>());forAll(result,i)result[i]=std::sqrt(total[i]/(globalN*(i==0?3:1)));return result;};
    hisaNK::Array z=state(),r=residual(z);scalarList initial=norms(r);
    const label globalCells=returnReduce(nc,sumOp<label>());
    label iter=0,nkCount=0,recovery=recoveryMin;word stage="PTC";
    IOdictionary saved(IOobject("hisaHybridState",time.timeName(),"uniform",meshPtr_(),IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false));
    const bool reset = coupledCall || cfg.lookupOrDefault<bool>("resetBaseline", false);
    const bool resume = saved.found("initialResidual") && !reset;
    if(resume){saved.lookup("initialResidual")>>initial;saved.lookup("stage")>>stage;iter=saved.get<label>("outerIteration");nkCount=saved.get<label>("nkIteration");recovery=saved.get<label>("recoverySteps");scalarList oldScales;saved.lookup("stateScales")>>oldScales;
        if(oldScales!=scales||initial.size()!=4||saved.get<label>("globalCells")!=globalCells)FatalErrorInFunction<<"Hybrid checkpoint incompatible with state scales or mesh size"<<exit(FatalError);
    }else if(time.value()!=0&&!reset)FatalErrorInFunction<<"Restart missing hisaHybridState. Supply a compatible checkpoint or explicitly resetBaseline."<<exit(FatalError);
    if(stage!="PTC"&&stage!="NK")FatalErrorInFunction<<"Invalid saved stage"<<exit(FatalError);

    scalarList freestream;
    bool resumeReference = false;
    if (useCallTol)
    {
        // Evaluate a uniform field with the active scenario's mesh and boundary conditions.
        const dictionary& ic = daOptions.subDict("primalInitCondition");
        const scalarList velocity(ic.get<scalarList>("U"));
        if (velocity.size() != 3)
            FatalErrorInFunction << "primalInitCondition.U must contain three values" << exit(FatalError);
        freestream = {velocity[0], velocity[1], velocity[2],
                      ic.get<scalar>("p"), ic.get<scalar>("T"), ic.get<scalar>("nuTilda")};
        if (resume && saved.found("referenceFreestream"))
        {
            if (saved.get<word>("scenario") != scenario
                || saved.get<scalarList>("referenceFreestream") != freestream)
            {
                FatalErrorInFunction << "Hybrid checkpoint has a different scenario or freestream. "
                    << "Use resetBaseline true to start a new solve." << exit(FatalError);
            }
            resumeReference = true;
        }
        else if (hybridReferences_.found(scenario)
                 && hybridReferences_[scenario].freestream == freestream
                 && hybridReferences_[scenario].scales == scales
                 && hybridReferences_[scenario].globalCells == globalCells)
        {
            initial = hybridReferences_[scenario].residuals;
        }
        else
        {
            hisaNK::Array uniformState(ns);
            forAll(uniformState, i)
            {
                const label b = block(i);
                const label component = b == 0 ? i % 3 : b + 2;
                uniformState[i] = freestream[component] / scales[b];
            }
            if (!admissible(uniformState))
                FatalErrorInFunction << "Invalid uniform reference in primalInitCondition" << exit(FatalError);
            initial = norms(residual(uniformState));
            r = residual(z);
        }
        hybridReferences_.set(scenario, HybridReference{freestream, scales, initial, globalCells});
    }
    forAll(initial,i)if(!std::isfinite(initial[i])||initial[i]<0)FatalErrorInFunction<<"Invalid initial residual"<<exit(FatalError);
    hisaNK::Array weights(ns);for(label i=0;i<ns;++i)weights[i]=1/std::max(double(initial[block(i)]),1e-30);
    auto scaledNorm = [&](const hisaNK::Array& residualVector)
    {
        hisaNK::Array scaled(residualVector);
        forAll(scaled, i) scaled[i] *= weights[i];
        return hisaNK::norm(scaled);
    };
    double initialSquared=0;
    forAll(initial,i) {double a=initial[i]/std::max(double(initial[i]),1e-30);initialSquared+=globalCells*(i==0?3:1)*a*a;}
    double initialTotal=std::sqrt(initialSquared);
    if((resumeReference || (!useCallTol && !reset)) && saved.found("initialTotalResidual"))
        initialTotal=saved.get<scalar>("initialTotalResidual");
    if(!std::isfinite(initialTotal)||initialTotal<0) FatalErrorInFunction<<"Invalid total residual baseline"<<exit(FatalError);
    const double callStart = useCallTol
        ? (resumeReference ? saved.get<scalar>("callStartResidual") : scaledNorm(r)) : 0;
    if (!std::isfinite(callStart) || callStart < 0)
        FatalErrorInFunction << "Invalid CFD call starting residual" << exit(FatalError);
    label ptcCount=iter-nkCount;
    if(ptcCount<0) FatalErrorInFunction<<"Invalid checkpoint iteration counts"<<exit(FatalError);
    const dictionary pseudo=meshPtr_->solutionDict().subDict("pseudoTime");
    const dictionary flow=meshPtr_->solutionDict().subDict("flowSolver");
    if(pseudo.lookupOrDefault<bool>("resetPseudo",false) || flow.subOrEmptyDict("GMRES").lookupOrDefault<bool>("limitedUpdate",false))
        FatalErrorInFunction<<"Hybrid total-residual CFL requires resetPseudo=false and limitedUpdate=false; avoid competing CFL controllers"<<exit(FatalError);
    scalar initialCFL=pseudo.lookupOrDefault<scalar>("pseudoCoNum",1);
    if(!reset && saved.found("initialCFL")) initialCFL=saved.get<scalar>("initialCFL");
    if(!std::isfinite(initialCFL)||initialCFL<=0) FatalErrorInFunction<<"Invalid initial CFL"<<exit(FatalError);
    uniformDimensionedScalarField hybridRelativeResidual(
        IOobject("hybridRelativeResidual",time.timeName(),meshPtr_(),IOobject::NO_READ,IOobject::NO_WRITE),
        dimensionedScalar("relative",dimless,1));
    uniformDimensionedScalarField hybridInitialCFL(
        IOobject("hybridInitialCFL",time.timeName(),meshPtr_(),IOobject::NO_READ,IOobject::NO_WRITE),
        dimensionedScalar("initialCFL",dimless,initialCFL));
    IOdictionary nativeMonitor(IOobject("nativeCFLMonitor",time.timeName(),meshPtr_(),
        IOobject::NO_READ,IOobject::NO_WRITE));
    const bool nativeCFL=cfg.lookupOrDefault<bool>("nativePTCCFL",false);
    bool colored=false;
    auto pcMatrix=[&](){Quiet q(!detailed);residual(z);if(!colored){runColoring();colored=true;}Mat m;hisaNK::check(MatCreate(PETSC_COMM_WORLD,&m));calcdRdWT(1,m);hisaNK::check(MatTranspose(m,MAT_INPLACE_MATRIX,&m));return m;};
    std::unique_ptr<hisaNK::Solver> nk(new hisaNK::Solver(opts,weights,residual,admissible,pcMatrix));
    const label solveStartIteration = iter;
    const label minimumNewIterations = freestreamCorrected_ ? max(label(1),daOptionPtr_->getOption<label>("primalMinIters")) : 0;
    auto persist = [&](const word& status)
    {
        const unsigned int precision = IOstream::defaultPrecision();
        if (useCallTol)
            IOstream::defaultPrecision(std::max(precision, unsigned(std::numeric_limits<scalar>::max_digits10)));
        IOdictionary out(IOobject("hisaHybridState", time.timeName(), "uniform", meshPtr_(),
                                  IOobject::NO_READ, IOobject::NO_WRITE, false));
        out.add("initialResidual", initial);
        out.add("initialTotalResidual", initialTotal);
        out.add("initialCFL", initialCFL);
        out.add("ptcIteration", ptcCount);
        out.add("stateScales", scales);
        out.add("globalCells", globalCells);
        out.add("outerIteration", iter);
        out.add("nkIteration", nkCount);
        out.add("stage", stage);
        out.add("recoverySteps", recovery);
        out.add("status", status);
        if (useCallTol)
        {
            out.add("scenario", scenario);
            out.add("referenceFreestream", freestream);
            out.add("callStartResidual", callStart);
        }
        out.regIOobject::write();
        if (useCallTol) IOstream::defaultPrecision(precision);
    };
    if (useCallTol)
    {
        Info << "Hybrid scenario " << scenario << " referenceResidual " << initialTotal
            << " callStartResidual " << callStart << " referenceRelTol " << finalTol
            << " callRelTol " << callTol << " absTol " << absTol << endl;
    }
    Info<<"Hybrid initialResidual "<<initial<<" initialTotalResidual "<<initialTotal<<" cumulative iteration "<<iter<<" stage "<<stage<<endl;
    word status="maxIterations";hisaNK::Result linear;
    word convergenceReason("none");
    word lastSolveStage("none");
    while(true){scalarList values=norms(r);
        const double ab = scaledNorm(r);
        const double rel=ab/std::max(initialTotal,1e-30);
        const double callRel = useCallTol ? ab / std::max(callStart, 1e-30) : 0;
        if(!std::isfinite(ab)) FatalErrorInFunction<<"Nonfinite hybrid residual"<<exit(FatalError);
        hybridRelativeResidual.value()=rel;
        const bool referenceConverged = rel <= finalTol;
        const bool callConverged = useCallTol && callRel <= callTol;
        const bool converged = (ab <= absTol || referenceConverged || callConverged)
            && iter - solveStartIteration >= minimumNewIterations;
        if(iter%interval==0||converged||iter>=maxOuter) {
            Info<<"Hybrid "<<iter<<' '<<stage;
            Info<<" relative "<<rel<<" absolute "<<ab;
            if (useCallTol) Info << " callRelative " << callRel;
            if(nativeCFL && stage=="PTC") {
                if(lastSolveStage=="PTC" && nativeMonitor.lookupOrDefault<label>("timeIndex",-1)==time.timeIndex())
                    Info<<" cflResidual "<<nativeMonitor.get<scalar>("current")
                        <<" cflReference "<<nativeMonitor.get<scalar>("reference");
                else Info<<" cflResidual n/a";
            }
            if(show("blocks")) Info<<" blockRMS "<<values;
            if(show("combined")) Info<<" combined "<<rel;
            if(show("cfl")) {
                if(stage=="PTC") {
                    const auto* cfl = meshPtr_->cfindObject<uniformDimensionedScalarField>("pseudoCoNum");
                    if(cfl) Info<<" CFL "<<cfl->value();
                    if(lastSolveStage=="PTC"
                        && meshPtr_->foundObject<IOdictionary>("hisaCFLPlateauState")) {
                        const auto& history=meshPtr_->lookupObject<IOdictionary>("hisaCFLPlateauState");
                        if(history.lookupOrDefault<label>("lastIndex",-1)==time.timeIndex()) {
                            Info<<" plateauIntegral "<<history.get<scalar>("integral");
                            const scalar target = history.get<scalar>("targetCFL");
                            if(cfl && mag(target-cfl->value())>SMALL*max(scalar(1), mag(cfl->value())))
                                Info<<" targetCFL "<<target;
                            if(history.found("lastDecay"))
                                Info<<" plateauDecay "<<history.get<scalar>("lastDecay");
                        }
                    }
                    if(meshPtr_->foundObject<volScalarField>("pseudoCoField")) {
                        const scalarField& co=meshPtr_->lookupObject<volScalarField>("pseudoCoField").primitiveField();
                        Info<<" localCFL[min,max] "<<gMin(co)<<' '<<gMax(co);
                    }
                }
            }
            if(stage=="NK" && lastSolveStage=="NK") {
                if(show("ksp")) Info<<" KSP "<<linear.iterations;
                if(show("linear")) Info<<" linRel "<<linear.linear;
                if(show("alpha")) Info<<" alpha "<<linear.alpha
                    <<" ls "<<(linear.minimumStep?"minimumStep":"sufficientDecrease")
                    <<" prelimited "<<linear.prelimited;
            }
            if(stage=="PTC" && lastSolveStage=="PTC"
                && meshPtr_->foundObject<IOdictionary>("hisaPTCGMRESPerformance")) {
                const IOdictionary& perf=meshPtr_->lookupObject<IOdictionary>("hisaPTCGMRESPerformance");
                if(perf.lookupOrDefault<label>("timeIndex",-1)==time.timeIndex()) {
                    if(show("ksp")) Info<<" GMRES "<<perf.lookupOrDefault<label>("steps",0)
                        <<" cycles "<<perf.lookupOrDefault<label>("cycles",0);
                    if(show("linear")) Info<<" linRelMax "<<perf.lookupOrDefault<scalar>("relativeMax",0)
                        <<" linearStop "<<perf.lookupOrDefault<word>("reason","unknown");
                }
            }
            Info<<endl;
        }
        if (converged)
        {
            status = "converged";
            convergenceReason = referenceConverged ? "referenceRelative"
                : (callConverged ? "callRelative" : "absolute");
            break;
        }
        if(iter>=maxOuter){status="maxIterations";break;}bool running;{Quiet q(!detailed);running=time.run();}if(!running){status="endTime";break;}
        if(stage=="NK"&&(rel>switchTol||ptcCount<ptcMin)){
            Info<<"Hybrid NK -> PTC: ";
            if(rel>switchTol) Info<<"relative residual "<<rel<<" exceeded nkSwitchTol "<<switchTol;
            else Info<<"minimum PTC requirement";
            Info<<endl;
            stage="PTC";recovery=0;nk->restart();
        }
        if(stage=="PTC"&&rel<=switchTol&&ptcCount>=ptcMin&&recovery>=recoveryMin){Info<<"Hybrid PTC -> NK: switch threshold reached"<<endl;stage="NK";nk->restart();}
        {Quiet q(!detailed);solver.preTimeIncrement();time++;}
        ++iter;
        lastSolveStage=stage;
        if(stage=="NK"){
            ++nkCount;linear=nk->step(z);r=residual(z);
            if(linear.retries) Info<<"Hybrid NK PC rebuilt after linear stagnation: firstLinRel "<<linear.firstLinear<<" retryLinRel "<<linear.linear<<" totalKSP "<<linear.iterations<<endl;
            if(linear.stagnated){
                Info<<"Hybrid NK linear solve still stagnant after rebuild; ";
                if(linear.accepted) Info<<"accepted nonlinear trial at alpha "<<linear.alpha
                    <<(linear.minimumStep?" (minimum step)":" (sufficient decrease)");
                else Info<<"restored base state and returning to PTC";
                Info<<endl;
            }
            if(!linear.accepted){Info<<"Hybrid NK -> PTC: rejected update, KSP reason "<<linear.reason<<endl;stage="PTC";recovery=0;nk->restart();}
        }else{
            {
                Quiet q(!detailed);
                solver.beginTimeStep();
                if(!solver.solnControl().loop())
                    FatalErrorInFunction<<"PTC stopped before hybrid controller"<<exit(FatalError);
                solver.outerIteration();
                // Use the same derived fields and boundary fluxes for the
                // segregated SA update and the hybrid steady residual.
                this->updateStateBoundaryConditions();
                daTurbulenceModelPtr_->correct(detailed);
            }
            z=state();r=residual(z);++recovery;++ptcCount;
        }
        {Quiet q(!detailed);calcAllFunctions(detailed);}
        if(time.writeTime()){Quiet q(!detailed);time.write();persist("running");}
    }
    residual(z);{Quiet q(!detailed);time.writeNow();persist(status);}primalFinalTimeIndex_=time.timeIndex();
    Info<<"Hybrid finished: "<<status<<" iteration "<<iter<<" NK iterations "<<nkCount<<endl;
    if (useCallTol && status == "converged")
        Info << "Hybrid convergence criterion: " << convergenceReason << endl;
    return status=="converged"?0:1;
#endif
}
}

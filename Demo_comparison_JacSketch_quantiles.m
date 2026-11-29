% Compare VRRK-AS and two coordinate JacSketch implementations over controlled numerical ranks.
clear;
close all;
clc;
repositoryRoot=fileparts(mfilename('fullpath'));
addpath(fullfile(repositoryRoot,'src'));

%%% manual smoke run; set false to use full settings
quickTest=false;
runEquivalenceCheck=~quickTest;

%%% problem parameters
m=1000;
n=200;
rankValues=[150,100,50];
kappaValues=[10,30,100]; % For example, [10 30 100].
delta=0.1;
solutionType="random";           % Choose "random" or "tail".
seed=20260909;

%%% experiment parameters
runTime=20;
maxPasses=50000;                   % Matrix-access passes, including snapshot refreshes.
stopAtTolerance=true;
tolerance=1e-6;
sampling="uniform";
thresholds=tolerance;

%%% algorithm parameters
VRRK_cAlpha=0.5;                 % Common actual stepsize; no separate tuning.
equivalenceIterations=1000;
methods=["VRRK-AS","JacSketch-explicit","JacSketch-structured"];

%%% plotting and output parameters
fontSize=15;
lineWidth=2.4;
saveFigures=true;
showFigures=true;
if quickTest
    m=200;
    n=30;
    rankValues=20;
    maxPasses=10;
    runTime=1;
    tolerance=1e-3;
    thresholds=tolerance;


end
fprintf('Starting: m=%d, n=%d, %d rank(s), %d trial(s), maxPasses=%g\n',...
    m,n,numel(rankValues),runTime,maxPasses);
outputFolder=new_result_folder(fullfile(repositoryRoot,'results','jacsketch_rank_quantiles'),...
    sprintf('%s_m%d_n%d_seed%d',solutionType,m,n,seed));
save(fullfile(outputFolder,'run_settings.mat'));

%%% validate settings and configure shared solvers
assert(all(rankValues>=1 & rankValues<=n & rankValues<m & rankValues==floor(rankValues)));
assert(ismember(sampling,["row-norm","uniform"]));
cfg=revision_config("quick");
cfg.seed=seed;
cfg.maxPasses=maxPasses;
cfg.tol=tolerance*stopAtTolerance;
cfg.sampling=sampling;
cfg.thresholds=thresholds;
par=struct('cAlpha',VRRK_cAlpha);
%%% independent small-matrix pathwise check, both ranks and samplings
if runEquivalenceCheck
equivalence=struct([]);
for rankA=[12 8]
    prob=make_synthetic_problem(60,12,rankA,30,0.1,cfg.seed,"random");
    for sampling=["uniform","row-norm"]
        c=cfg; c.sampling=sampling; c.maxIterations=equivalenceIterations;
        c.maxPasses=equivalenceIterations; c.tol=0; c.saveTrace=true;
        p=prob.uniformP; if sampling=="row-norm", p=prob.rowP; end
        rng(cfg.seed+1); indices=sample_discrete(p,equivalenceIterations);
        hv=run_vrrk_as(prob,par,c,indices);
        he=run_jacsketch(prob,par,c,"explicit",indices);
        hs=run_jacsketch(prob,par,c,"structured",indices);
        errorE=max(vecnorm(he.trace-hv.trace)./(1+vecnorm(hv.trace)));
        errorS=max(vecnorm(hs.trace-hv.trace)./(1+vecnorm(hv.trace)));
        equivalence=[equivalence;struct('rank',rankA,'sampling',sampling,...
            'explicitRelativeError',errorE,'structuredRelativeError',errorS)]; %#ok<AGROW>
        assert(max(errorE,errorS)<1e-9,'Matched trajectories disagree.');
    end
end
writetable(struct2table(equivalence),fullfile(outputFolder,'equivalence.csv'));
end

%%% compare methods on paired trials for each requested rank
summaryRows=struct([]);
paperRows=struct([]);
for kappa=kappaValues(:)'
for rankIndex=1:numel(rankValues)
    rankA=rankValues(rankIndex);
    caseSeed=seed+1000000*rankIndex;
    caseFolder=fullfile(outputFolder,sprintf('rank_%d_k%g',rankA,kappa));
    mkdir(caseFolder);
    parameters={par,par,par};
    runs=cell(1,numel(methods));
    attainment=struct([]);
    mrtd=0;
    for trial=1:runTime
        prob=make_synthetic_problem(m,n,rankA,kappa,delta,caseSeed+trial,solutionType);
        warm=cfg; warm.maxIterations=5; warm.tol=0;
        for j=1:numel(methods)
            run_revision_method(methods(j),prob,parameters{j},warm);
        end
        for j=circshift(1:numel(methods),[0 mod(trial-1,numel(methods))])
            rng(caseSeed+1000+trial,'twister');
            fprintf('[rank %d (%d/%d), trial %d/%d] Starting %s ...\n',...
                rankA,rankIndex,numel(rankValues),trial,runTime,methods(j));
            methodTimer=tic;
            h=run_revision_method(methods(j),prob,parameters{j},cfg);
            fprintf('  Finished %s | %.2f s | %d iterations | %.2f passes | RSE %.3e | %s\n',...
                methods(j),toc(methodTimer),h.iter(end),h.pass(end),h.rse(end),h.stopReason);
            runs{j}{trial}=h;
            attainment=[attainment;revision_attainment(h,methods(j),trial,thresholds)]; %#ok<AGROW>
        end
        commonSteps=min(cellfun(@(trials) trials{trial}.iter(end),runs));
        discrepancy=jacsketch_discrepancy(prob,par,cfg,caseSeed+1000+trial,commonSteps);
        mrtd=max(mrtd,discrepancy);
        fprintf('  Trial MRTD %.3e over %d iterations\n',discrepancy,commonSteps);
    end
    paper=struct('m',m,'n',n,'rankA',rankA,'kappa',kappa,'MRTD',mrtd,...
        'targetRSE',tolerance,'trials',runTime);
    shortNames=["VRRK","JSE","JSS"];
    writetable(struct2table(attainment),fullfile(caseFolder,'attainment.csv'));
    save(fullfile(caseFolder,'histories.mat'),'runs','methods','parameters','cfg','caseSeed');
    for j=1:numel(methods)
        rse=cellfun(@(h) h.rse(end),runs{j});
        elapsed=cellfun(@(h) h.totalTime(end),runs{j});
        row=struct('rankA',rankA,'method',methods(j),'medianRSE',median(rse),...
            'q25RSE',sample_percentile(rse(:),25,1),'q75RSE',sample_percentile(rse(:),75,1),...
            'medianTotalSeconds',median(elapsed),'failedTrials',sum(cellfun(@(h) h.failed,runs{j})));
        target=attainment([attainment.method]==methods(j) & [attainment.threshold]==tolerance);
        name=shortNames(j);
        paper.(name+"_seconds")=median([target.iterationSeconds]);
        paper.(name+"_reached")=sum([target.reached]);
        paper.(name+"_KiB")=runs{j}{1}.stateBytes/1024;
        row.kappa=kappa;
        row.stateBytes=runs{j}{1}.stateBytes;
        row.medianInitializationSeconds=median(cellfun(@(h) h.initializationSeconds,runs{j}));
        summaryRows=[summaryRows;row]; %#ok<AGROW>
    end
    paperRows=[paperRows;paper]; %#ok<AGROW>
    disp(struct2table(paper));
    writetable(struct2table(paperRows),fullfile(outputFolder,'paper_table.csv'));
    writetable(struct2table(summaryRows),fullfile(outputFolder,'summary.csv'));
    if saveFigures || showFigures
        plot_revision_comparison(runs,methods,caseFolder,showFigures,saveFigures,rankA,kappa,fontSize,lineWidth);
    end
end
end
disp(struct2table(summaryRows));

function cfg = revision_config(mode)
%REVISION_CONFIG Settings for the JacSketch comparison.
if nargin<1, mode="quick"; end
cfg=experiment_config(mode);
cfg.maxIterations=Inf;
cfg.maxTableBytes=512*1024^2;
cfg.saveTrace=false;
cfg.thresholds=[1e-4 1e-8];
cfg.recordPass=0.25;
cfg.maxPasses=30;
cfg.numTrials=3;
cfg.kappas=[10 100];
cfg.solutionTypes=["random","tail"];
cfg.m=200; cfg.n=30;
if mode=="paper"
    cfg.m=2000; cfg.n=200; cfg.kappas=[10 30 100 300];
    cfg.maxPasses=500; cfg.numTrials=20;
end
end

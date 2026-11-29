function run_revision_tests()
%RUN_REVISION_TESTS Check matched JacSketch trajectories.
root=fileparts(mfilename('fullpath')); addpath(fullfile(root,'src'));
cfg=revision_config("quick"); cfg.tol=0; cfg.maxPasses=100;
cfg.maxIterations=100; cfg.saveTrace=true;
for rankA=[5 3]
    prob=make_synthetic_problem(20,5,rankA,10,.1,18,"random");
    for sampling=["uniform","row-norm"]
        cfg.sampling=sampling;
        p=prob.uniformP; if sampling=="row-norm", p=prob.rowP; end
        rng(7); indices=sample_discrete(p,cfg.maxIterations);
        par=struct('cAlpha',.5);
        hv=run_vrrk_as(prob,par,cfg,indices);
        for representation=["explicit","structured"]
            hj=run_jacsketch(prob,par,cfg,representation,indices);
            assert(max(vecnorm(hj.trace-hv.trace))<1e-10);
            assert(hj.alpha==hv.alpha && hj.iter(end)==hv.iter(end));
        end
    end
end
fprintf('REVISION_TESTS_PASSED\n');
end

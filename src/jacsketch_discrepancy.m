function result=jacsketch_discrepancy(prob,par,cfg,seed,steps)
% Replay each JacSketch run alongside the singleton VRRK-AS recurrence.
p=prob.uniformP;
if cfg.sampling=="row-norm", p=prob.rowP; end
alpha=par.cAlpha/max(prob.rowNorm2./max(p,eps));
cfg.maxIterations=steps;
cfg.tol=0;
cfg.iterateObserver=@compareIterate;
result=0;
for representation=["explicit","structured"]
    ref=zeros(prob.n,1);
    residual=-prob.b;
    aggregate=prob.A'*residual;
    rng(seed,'twister');
    h=run_jacsketch(prob,par,cfg,representation);
    assert(h.iter(end)==steps,'Incomplete trajectory comparison.');
end

    function compareIterate(i,x)
        ai=prob.A(i,:)';
        d=full(ai'*ref)-prob.b(i)-residual(i);
        ref=ref-alpha*(aggregate+(d/p(i))*ai);
        aggregate=aggregate+d*ai;
        residual(i)=residual(i)+d;
        gap=norm(x-ref)/(1+norm(ref));
        if ~isfinite(gap), gap=Inf; end
        result=max(result,gap);
    end
end

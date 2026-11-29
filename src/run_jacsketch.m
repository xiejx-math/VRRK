function h = run_jacsketch(prob,par,cfg,representation,indices)
%RUN_JACSKETCH Coordinate JacSketch with explicit or scalar gradient memory.
% Objective: f(x)=0.5*norm(A*x-b)^2; component i has gradient r_i*a_i/p_i.
% Both representations incrementally maintain the weighted table aggregate.
if nargin<5, indices=[]; end
representation=string(representation);
assert(ismember(representation,["explicit","structured"]));
initialTimer=tic;
A=prob.A; b=prob.b; n=prob.n;
p=prob.uniformP;
if cfg.sampling=="row-norm", p=prob.rowP; end
assert(all(p>0),'Remove zero rows for this comparison.');
alpha=par.cAlpha/max(prob.rowNorm2./p);
cdf=cumsum(p); cdf(end)=1;
x=zeros(n,1);
if representation=="explicit"
    assert(8*prob.m*prob.n<=cfg.maxTableBytes,'Explicit table exceeds memory cap.');
    J=full(A').*((-b./p)');
    aggregate=J*p;
    state=whos('J','aggregate','x');
else
    coefficients=-b./p;
    aggregate=A'*(p.*coefficients);
    state=whos('coefficients','aggregate','x');
end
initializationSeconds=toc(initialTimer);
stateBytes=sum([state.bytes]);
if ~isempty(indices)
    assert(all(indices>=1 & indices<=prob.m & indices==floor(indices)));
    assert(numel(indices)>=cfg.maxIterations,'Supply the entire index stream.');
end
traceEnabled=isfield(cfg,'saveTrace') && cfg.saveTrace;
trace=[];
if traceEnabled
    assert(isfinite(cfg.maxIterations) && n*(cfg.maxIterations+1)<=2e7);
    trace=zeros(n,cfg.maxIterations+1);
end
h=init_history(cfg.maxPasses); h=add_history(h,prob,x,0,0,0);
h.stopReason="budget"; work=0; k=0; next=cfg.recordPass;
checkTrajectory=isfield(cfg,'iterateObserver');
excludedTime=0; timer=tic;
while work<cfg.maxPasses*prob.nnz && k<cfg.maxIterations
    k=k+1;
    if isempty(indices), i=draw_cdf(cdf); else, i=indices(k); end
    ai=A(i,:)';
    coefficient=(full(ai'*x)-b(i))/p(i);
    if representation=="explicit"
        newColumn=coefficient*ai;
        difference=newColumn-J(:,i);
        g=aggregate+difference;
        x=x-alpha*g;
        aggregate=aggregate+p(i)*difference;
        J(:,i)=newColumn;
    else
        difference=coefficient-coefficients(i);
        g=aggregate+difference*ai;
        x=x-alpha*g;
        aggregate=aggregate+p(i)*difference*ai;
        coefficients(i)=coefficient;
    end
    if checkTrajectory, cfg.iterateObserver(i,x); end
    if traceEnabled, trace(:,k+1)=x; end
    work=work+nnz(ai);
    if work/prob.nnz>=next
        [h,excludedTime,stop]=record_solver_state(h,prob,x,work,k,timer,excludedTime,cfg);
        next=work/prob.nnz+cfg.recordPass;
        if stop, break; end
    end
end
if h.iter(h.count)~=k
    h=record_solver_state(h,prob,x,work,k,timer,excludedTime,cfg);
end
h=finalize_history(h); h.xFinal=x; h.alpha=alpha;
h.initializationSeconds=initializationSeconds;
h.stateBytes=stateBytes; h.representation=representation;
h.totalTime=h.time+initializationSeconds;
h.samplingIncluded=isempty(indices);
if traceEnabled, h.trace=trace(:,1:k+1); end
end

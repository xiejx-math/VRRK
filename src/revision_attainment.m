function rows = revision_attainment(h,method,trial,thresholds)
%REVISION_ATTAINMENT First recorded threshold crossing; failures stay NaN.
rows=struct([]);
for j=1:numel(thresholds)
    q=find(isfinite(h.rse) & h.rse<=thresholds(j),1);
    row=struct('method',string(method),'trial',trial,'threshold',thresholds(j),...
        'reached',~isempty(q),'iterations',NaN,'passes',NaN,...
        'iterationSeconds',NaN,'totalSeconds',NaN,'failed',h.failed);
    if ~isempty(q)
        row.iterations=h.iter(q); row.passes=h.pass(q);
        row.iterationSeconds=h.time(q); row.totalSeconds=h.totalTime(q);
    end
    rows=[rows;row]; %#ok<AGROW>
end
end

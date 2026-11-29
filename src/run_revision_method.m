function h = run_revision_method(method,prob,par,cfg)
%RUN_REVISION_METHOD Dispatch without changing the original experiment API.
switch string(method)
    case "VRRK-AS", h=run_vrrk_as(prob,par,cfg);
    case "AVRRK-AS", h=run_avrrk_as(prob,par,cfg);
    case "JacSketch-explicit", h=run_jacsketch(prob,par,cfg,"explicit");
    case "JacSketch-structured", h=run_jacsketch(prob,par,cfg,"structured");
    otherwise, error('Unknown revision method.');
end
end

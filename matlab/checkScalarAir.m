function stats = checkScalarAir()
% Reproduce the 365.3 nm scalar benchmark without changing simulation settings.
% Run in matlab/. CSVs are independent order sums from tests/audit_scalar_air.py.
base=fileparts(fileparts(mfilename('fullpath')));
p=LithoLab('importsettings',fullfile(base,'examples','scalar-air-365nm.json'));
r=LithoLab('simulate',p);
a=dlmread(fullfile(base,'docs','scalar-air-365nm.csv'),',',1,0);
b=dlmread(fullfile(base,'docs','scalar-depth-365nm.csv'),',',1,0);
assert(nnz(r.source)==441 && isequal(r.x(:),a(:,2)) && isequal(r.z(:),b(:,2)));
err=abs(r.air-a(:,3));
stats.airError=max(err(:));
depthPeak=reshape(max(max(r.bulk,[],1),[],2),[],1);
stats.depthError=max(abs(depthPeak-b(:,3)));
assert(stats.airError<1e-11 && stats.depthError<1e-11);
stats.peaks=[max(r.air(:)),max(depthPeak),max(r.rate(:))];
assert(max(abs(stats.peaks-[1.185993404642575 1.048301648593224 77.67245309398456]))<1e-9);
stats.peakRows=find(abs(r.air(:,1)-stats.peaks(1))<1e-12);
stats.peakDepth=r.z(abs(depthPeak-stats.peaks(2))<1e-12);
stats.ratio=stats.peaks(2)/stats.peaks(1);
fprintf('Absolute RC: air %.9f, bulk %.9f at z=%g nm, rate %.8f nm/s\n', ...
    stats.peaks(1),stats.peaks(2),stats.peakDepth,stats.peaks(3));
fprintf('Peak ratio bulk/air %.9f, max errors vs CSV %.3g (air), %.3g (depth peaks)\n', ...
    stats.ratio,stats.airError,stats.depthError);

% Two diagnostic intensity references only. Neither is applied to r.
q=p.wavelength*hypot(r.source_rays(:,1),r.source_rays(:,2))/p.mag;
gain=@(x) sqrt((1-(p.mag*x).^2)./(1-x.^2));
stats.disk441=mean(gain(q));
stats.continuous=integral(@(t) 2*t.*gain(p.NA*p.sigma_o*t),0,1);
assert(max(abs(a(:,3)/stats.disk441-a(:,8)))<1e-10);
assert(max(abs(a(:,3)/stats.continuous-a(:,9)))<1e-10);
fprintf('Diagnostic divisors: 441 points %.9f, continuous disk %.9f\n', ...
    stats.disk441,stats.continuous);
end

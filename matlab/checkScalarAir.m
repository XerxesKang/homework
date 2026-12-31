function stats = checkScalarAir()
% Reproduce the 365.3 nm scalar benchmark on its original absolute scale.
% Run in matlab/. CSVs are independent order sums from tests/audit_scalar_air.py.
base=fileparts(fileparts(mfilename('fullpath')));
p=LithoLab('importsettings',fullfile(base,'examples','scalar-air-365nm.json'));
p.open_frame=false; % Historical CSVs use the absolute scale.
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
clear r
stats.probes=singleSourceChecks(base,p);
stats.referencePeak=-log(0.13836918)/(p.C*p.dose);
fprintf('On-axis reference peak from latent minimum %.10f\n',stats.referencePeak);
end

function probes=singleSourceChecks(base,p)
% One ray on axis and two at the same radius, parallel and normal to the lines.
fid=fopen(fullfile(base,'docs','scalar-probes-365nm.csv'),'rt');
assert(fid>=0,'Missing scalar-probes-365nm.csv');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
rows=textscan(fid,'%s%f%f%f%f%f%f','Delimiter',',','HeaderLines',1);
locations=[0 0; .4 0; 0 .4];
labels={'axis','x','y'};
for k=1:numel(labels)
    key=labels{k};
    cfg=p;
    if k==1
        cfg.sigma_o=0;
    else
        cfg.sourceType='txt';
        cfg.sourceData=LithoLab('readtxt',fullfile(base,'examples',['source-' key '04.txt']));
    end
    r=LithoLab('simulate',cfg);
    assert(size(r.source_rays,1)==1);
    uv=r.source_rays(1,1:2)*p.wavelength/(p.mag*p.NA);
    assert(max(abs(uv-locations(k,:)))<1e-12);
    actual=[max(r.air(:)),max(r.bulk(:)),min(r.latent(:)),max(r.latent(:)),max(r.rate(:))];
    idx=strcmp(rows{1},key);
    expected=cellfun(@(col) col(idx),rows(2:6));
    assert(max(abs(actual-expected))<1e-9);
    probes.(key)=actual;
    fprintf('%s: air %.9f bulk %.9f latent [%.9f, %.9f] rate %.8f nm/s\n',key,actual);
end
end

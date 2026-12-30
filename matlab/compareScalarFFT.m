function out = compareScalarFFT(sigma)
% Compare infinite horizontal lines to direct plane-wave transforms.
% Run a=compareScalarFFT(0.6) or a=compareScalarFFT(0) in matlab/.
% Fixed 365.3 nm benchmark: no aberration or defocus, n0=1, absolute RC.
if nargin==0, sigma=0.6; end
base=fileparts(fileparts(mfilename('fullpath')));
p=LithoLab('importsettings',fullfile(base,'examples','scalar-air-365nm.json'));
p.sigma_o=sigma;
r=LithoLab('simulate',p);
N=p.N; y=r.y(:); x=r.x(:).';
assert(isequal(r.mask,repmat(r.mask(:,1),1,N)) && p.films(1,1)==1);
out.y=y; out.orders=r.air;
out.fft2=zeros(N); line=zeros(N,1); shifted=line;
f=ifftshift(r.frequency(:)); H=ifftshift(r.pupil);
for s=1:size(r.source_rays,1)
    ray=r.source_rays(s,:);
    % Transform the mask-side source to wafer frequencies exactly once.
    sx=ray(1)/p.mag; sy=ray(2)/p.mag; weight=ray(3);
    wave=exp(2i*pi*sy*y);
    % A: direct 2D FFT on a fixed grid, as for a finite mask raster.
    incident=r.mask.*(wave*exp(2i*pi*sx*x));
    E=ifft2(fft2(incident).*H);
    out.fft2=out.fft2+weight*abs(E).^2;
    % B: the line has no X variation, so preserve the exact X frequency.
    input=r.mask(:,1).*wave;
    E=ifft(fft(input).*pupil(p,sx,f));
    line=line+weight*abs(E).^2;
    % C: evaluate the tilted field's DFT directly at sy + k/(N*dx).
    % Only transmitted samples enter the inverse sum. No order table reused.
    fy=sy+f;
    h=pupil(p,sx,fy);
    keep=h>0;
    basis=exp(2i*pi*y*fy(keep).');
    spectrum=(basis'*input)/N;
    E=basis*(spectrum.*h(keep));
    shifted=shifted+weight*abs(E).^2;
end
out.fft1=repmat(line,1,N);
out.shifted=repmat(shifted,1,N);
assert(max(abs(out.shifted(:)-out.orders(:)))<1e-11);
if sigma==0
    assert(max(abs(out.fft1(:)-out.orders(:)))<1e-11);
    assert(max(abs(out.fft2(:)-out.orders(:)))<1e-11);
end
fprintf('sigma %.4g, %d sources, delta f %.9g /um\n',sigma,size(r.source_rays,1),1e3/(N*p.dx));
for key={'orders','shifted','fft1','fft2'}
    a=out.(key{1}); err=a-out.orders;
    fprintf('%-8s peak %.10f  center column %.10f  max error %.3g  RMS %.3g\n',...
        key{1},max(a(:)),max(a(:,N/2)),max(abs(err(:))),sqrt(mean(err(:).^2)));
end
end

function h=pupil(p,sx,fy)
rho=hypot(sx,fy);
pass=rho<=p.NA/p.wavelength;
q=p.wavelength*rho(pass);
h=zeros(size(fy));
h(pass)=((1-(p.mag*q).^2)./(1-q.^2)).^0.25;
end

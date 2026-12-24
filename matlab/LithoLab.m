function out = LithoLab(action, varargin)
% LITHOLAB  Vector lithography workbench. No toolboxes required.
%   LithoLab                           open the GUI
%   p = LithoLab('defaults');          preview preset (lengths in nm)
%   p = LithoLab('full');              All.m sampling
%   r = LithoLab('simulate', p);       volumes indexed as (y,x,z)
%   r2 = LithoLab('simulate', p2, r); reuse unchanged stages
%   v = LithoLab('views', r, 'bulk', [ix iy iz]);
%   J = LithoLab('jones', fx, fy, wavelength, n);
%   F = LithoLab('film', 's', theta, films, wavelength);
if nargin == 0, action = 'gui'; end
switch lower(action)
    case 'gui'
        out = workbench();
    case {'defaults','full'}
        out = defaults(strcmpi(action,'full'));
    case 'simulate'
        out = simulate(varargin{:});
    case 'views'
        out = makeViews(varargin{:});
    case 'jones'
        out = Jones_Polar_ex(varargin{:});
    case 'film'
        out = E_trans_coeff_eff(varargin{:});
    case 'stages'
        out = stages();
    otherwise
        error('LithoLab:action','Unknown action %s',action);
end
end

function p = defaults(fullGrid)
p.N = 96; p.Ns = 9; p.dx = 40; p.dz = 20;
if fullGrid
    p.N = 512; p.Ns = 41; p.dx = 20; p.dz = 10;
end
p.wavelength = 365; p.NA = 0.9; p.mag = 0.25;
p.sigma_i = 0.5; p.sigma_o = 0.8; p.defocus = 0; p.pol_deg = 0;
p.pitch = 1600; p.length = 8000; p.periods = 3;
% n, extinction coefficient, thickness. First/last are half-spaces.
p.films = [1 0 0; 1.72 0.024 700; 1.63 0.31 200; 6.522 2.705 0];
p.m = 2; p.C = 0.008; p.dose = 220; p.diffusion = 36.2;
p.r_max = 115.6; p.r_min = 0.036; p.threshold = 0.65;
p.exponent = 1.97; p.notch = 20.67; p.S = 201.6; p.seconds = 60;
p.dense = false;  % full-size inverse FFT reference mode
p.useMex = true;  % optional compiled FMM, automatic MATLAB fallback
end

function validate(p)
names = fieldnames(defaults(false));
for j = 1:numel(names)
    key = names{j};
    if strcmp(key,'films'), continue; end
    a = p.(key);
    assert((isnumeric(a) || islogical(a)) && isreal(a) && isscalar(a) && isfinite(a), ...
        '参数 %s 必须是有限实数', key);
end
assert(p.N >= 16 && p.N <= 512 && mod(p.N,2)==0, 'N 须为 16 至 512 的偶数');
assert(p.Ns>=1 && p.Ns<=61 && mod(p.Ns,2)==1, 'Ns 须为 1 至 61 的奇数');
assert(p.periods >= 1 && fix(p.periods)==p.periods, '周期数须为正整数');
assert(min([p.dx p.dz p.mag p.pitch p.length p.wavelength p.S p.r_min p.exponent])>0, ...
    '采样、波长、倍率、掩模尺寸及速率参数须为正');
assert(min([p.dose p.C p.seconds p.diffusion p.r_max])>=0 && ...
    p.notch>1 && p.threshold>0 && p.threshold<1,'请检查曝光、烘烤及显影参数');
assert(0<=p.sigma_i && p.sigma_i<=p.sigma_o && p.sigma_o<=1,'需要 0 ≤ 内环 ≤ 外环 ≤ 1');
checkFilms(p.films);
assert(p.m==fix(p.m) && p.m>1 && p.m<size(p.films,1),'胶层序号须为中间层编号');
assert(p.NA>0 && p.NA<min(p.films(1,1),1/p.mag),'NA 超出传播范围');
assert(4*p.dx*p.NA < p.wavelength, '防止强度混叠需要 dx < 波长/(4 NA)');
nz = p.films(p.m,3)/p.dz;
assert(nz>=1 && nz<=160 && p.diffusion/min(p.dx,p.dz)<=100,'请检查胶厚、扩散长度和采样步长');
end

function checkFilms(f)
assert(isnumeric(f) && isreal(f) && size(f,2)==3 && size(f,1)>=2 && ...
    all(isfinite(f(:))) && all(f(:,1)>0) && all(f(:,2)>=0) && ...
    f(1,2)==0 && all(f(2:end-1,3)>0), '膜系需为 [n>0, k≥0, d]，入射介质无损，内层厚度为正');
end

function r = simulate(p, previous, progress)
if nargin<2, previous = []; end
if nargin<3, progress = @(text,percent) []; end
start = tic;
validate(p);
% Keep the cache explicit, so independent simulations do not share state.
optical = {'N','Ns','dx','dz','wavelength','NA','mag','sigma_i','sigma_o', ...
    'defocus','pol_deg','pitch','length','periods','films','m','dense'};
exposure = [optical {'dose','C'}];
bake = [exposure {'diffusion'}];
kinetics = [bake {'r_max','r_min','threshold','exponent','notch','S','useMex'}];
old = [];
if ~isempty(previous), old = previous.params; end
reuse = @(keys) ~isempty(old) && all(cellfun(@(k) isequal(old.(k),p.(k)),keys));
if reuse(optical)
    r = previous;
else
    r = imageFields(p,progress);
end
opticsTime = toc(start);
if ~reuse(exposure)
    progress('曝光潜像',0.70);
    r.latent = exp(-p.C*p.dose*r.bulk);
end
if ~reuse(bake)
    progress('曝光后烘烤',0.73);
    r.peb = diffuse(r.latent, p.diffusion./[p.dx p.dx r.z(2)]);
end
beforeDevelop = toc(start);
if ~reuse(kinetics)
    x = 1 - min(max(r.peb,0),1);
    a = (p.notch+1)/(p.notch-1)*(1-p.threshold)^p.notch;
    g = x.^p.notch;
    r.rate = p.r_max*x.^p.exponent.*(a+1).*g./(a+g) + p.r_min*p.S.^x;
    clear x g
    assert(all(isfinite(r.rate(:))) && min(r.rate(:))>0,'显影速率必须为正且有限');
    spacing = [p.dx p.dx r.z(2)];
    if p.useMex && exist('litho_fmm','file')==3
        progress('快速行进法 MEX',0.78);
        r.arrival = litho_fmm(r.rate,spacing);
        r.solver = 'FMM MEX';
    else
        r.arrival = develop(r.rate,spacing,progress);
        r.solver = 'MATLAB FIM';
    end
end
progress('显影轮廓',0.98);
r.remaining = r.arrival>p.seconds;
[found,upper] = max(r.remaining,[],3);
lower = max(1,upper-1);
idx = reshape(1:p.N^2,p.N,p.N);
ta = r.arrival(idx+(lower-1)*p.N^2);
tb = r.arrival(idx+(upper-1)*p.N^2);
fraction = zeros(size(ta));
good = found & tb>ta;
fraction(good) = (p.seconds-ta(good))./(tb(good)-ta(good));
r.height = (r.z(end)-(lower-1+fraction)*r.z(2)).*found;
r.params = p;
r.timing = struct('optics',opticsTime,'development',toc(start)-beforeDevelop,'total',toc(start));
progress('完成',1);
end

function J = Jones_Polar_ex(fx,fy,lambda,n)
% Return a 3-by-3-by-ray rotation, rays flattened in column-major order.
u = lambda*fx(:)/n; v = lambda*fy(:)/n;
s2 = u.^2+v.^2;
assert(all(s2<=1+1e-12),'Jones 旋转仅适用于传播波');
c = sqrt(max(0,1-s2));
b = 1./(1+c);  % (1-cos theta)/sin^2 theta including the optical axis
uv = -u.*v.*b;
J = permute(reshape([1-u.^2.*b uv -u uv 1-v.^2.*b -v u v c],[],3,3),[2 3 1]);
end

function y = rotateRays(J,x,reverse)
% x may contain a single incident polarization or one vector per frequency.
if reverse, J = permute(J,[2 1 3]); end
y = reshape(J(:,1,:),3,[]).'.*x(:,1) + ...
    reshape(J(:,2,:),3,[]).'.*x(:,2) + reshape(J(:,3,:),3,[]).'.*x(:,3);
end

function f = E_trans_coeff_eff(pol,theta,films,lambda)
% Rows index rays, columns index media. Positive Im(kz) gives decay.
checkFilms(films);
assert(isreal(theta) && all(abs(theta(:))<pi/2) && lambda>0,'波长或入射角无效');
n = (films(:,1)+1i*films(:,2)).';
q = n(1)*sin(theta(:));
gamma = sqrt(complex(n.^2-q.^2));
assert(~any(any(gamma(:,2:end-1)==0)), '中间膜层恰处临界角，请调整入射角采样');
ct = gamma./n;
f.theta = -1i*log(ct+1i*q./n);
f.kz = 2*pi/lambda*gamma;
f.alpha = 2*imag(f.kz);
f.a = ones(size(gamma));
f.a(:,2:end-1) = exp(1i*f.kz(:,2:end-1).*films(2:end-1,3).');
if strcmpi(pol,'s')
    left = gamma(:,1:end-1); right = gamma(:,2:end);
elseif strcmpi(pol,'p')
    % Reflection referenced to a common tangential electric field direction.
    left = n(1:end-1).*ct(:,2:end); right = n(2:end).*ct(:,1:end-1);
else
    error('偏振须为 s 或 p');
end
rij = (left-right)./(left+right);
tij = 2*gamma(:,1:end-1)./(left+right);
f.r = zeros(size(gamma));
f.t = ones(size(gamma));
for j = numel(n)-1:-1:1
    loadTerm = f.r(:,j+1).*f.a(:,j+1).^2;
    denom = 1+rij(:,j).*loadTerm;
    f.r(:,j) = (rij(:,j)+loadTerm)./denom;
    f.t(:,j+1) = tij(:,j)./denom;
end
for j = 2:numel(n)
    f.t(:,j) = f.t(:,j).*f.t(:,j-1).*f.a(:,j-1);
end
end

function r = imageFields(p,progress)
N = p.N; w = p.wavelength; m = p.m;
n0 = p.films(1,1); d = p.films(m,3);
r.z = linspace(0,d,ceil(d/p.dz)+1);
r.x = (-N/2+1:N/2)*p.dx;
xm = r.x/p.mag;
stripes = mod(round(abs(xm)*2/p.pitch),2)==0 & abs(xm)<p.pitch*p.periods/2;
window = abs(xm)<=p.length/2;
r.mask = stripes(:) & window;
s = linspace(-1,1,p.Ns);
if p.Ns==1, s=0; end
[sx,sy] = meshgrid(s);
rho = hypot(sx,sy);
r.source = rho>=p.sigma_i-1e-12 & rho<=p.sigma_o+1e-12;
assert(any(r.source(:)), '光源为空，请增大 Ns 或放宽环形范围');
sx = sx(r.source)*p.mag*p.NA/w; sy = sy(r.source)*p.mag*p.NA/w;
js = rotateRays(Jones_Polar_ex(sx,sy,w,1),[cosd(p.pol_deg) sind(p.pol_deg) 0],false);
% Separable modulated mask spectra, one row per illumination point.
tx = fft(window.*exp(2i*pi*sx*xm),[],2);
ty = fft(stripes.*exp(2i*pi*sy*xm),[],2);
r.frequency = (-N/2:N/2-1)/(N*p.dx);
[ix,iy] = meshgrid(-N/2:N/2-1);
ap = hypot(ix,iy)/(N*p.dx)<=p.NA/w;
ix = ix(ap); iy = iy(ap);
fx = ix/(N*p.dx); fy = iy/(N*p.dx);
obj = Jones_Polar_ex(fx*p.mag,fy*p.mag,w,1);
img = Jones_Polar_ex(fx,fy,w,n0);
co = reshape(obj(3,3,:),[],1);
ci = reshape(img(3,3,:),[],1);
pupil = sqrt(co./ci).*exp(2i*pi*n0*p.defocus*(1-ci)/w);
phi = atan2(fy,fx); sn = sin(phi); c = cos(phi);
angle = asin(w*hypot(fx,fy)/n0);
fs = E_trans_coeff_eff('s',angle,p.films,w);
fp = E_trans_coeff_eff('p',angle,p.films,w);
r.pupil = toGrid(ap,pupil);
r.jones_zx = toGrid(ap,img(3,1,:));
r.theta = toGrid(ap,fs.theta(:,m));
r.alpha = toGrid(ap,fs.alpha(:,m));
r.phase = toGrid(ap,fs.a(:,m));
r.ts = toGrid(ap,fs.t(:,m)); r.rs = toGrid(ap,fs.r(:,m));
r.tp = toGrid(ap,fp.t(:,m)); r.rp = toGrid(ap,fp.r(:,m));

% Compute the upgoing wave over distance 2d-z to avoid exponential overflow.
down = exp(1i*fs.kz(:,m)*r.z);
up = exp(1i*fs.kz(:,m)*(2*d-r.z));
es = fs.t(:,m).*(down+fs.r(:,m).*up);
er = -cos(fs.theta(:,m)).*fp.t(:,m).*(down+fp.r(:,m).*up);
ez = sin(fs.theta(:,m)).*fp.t(:,m).*(down-fp.r(:,m).*up);
clear down up fs fp
% Intensity has at most twice the field bandwidth. Find a smooth FFT size.
L = 4*max(ix)+1;
while L<N && any(factor(L)>5), L=L+1; end
if p.dense, L=N; end
fftIdx = 1+mod(iy,L)+L*mod(ix,L);
rows = 1+mod(iy,N); cols = 1+mod(ix,N);
nz = numel(r.z);
batch = max(1,floor(500000/L^2));
air = zeros(L,L); bulk = zeros(L,L,nz);
for i = 1:numel(sx)
    spec = (tx(i,cols).*ty(i,rows)).';
    field = rotateRays(obj,js(i,:),true).*(pupil.*spec);
    projected = rotateRays(img,field,false);
    air = air + intensity(projected,fftIdx,L,1);
    ps = -sn.*field(:,1)+c.*field(:,2);
    pp = -c.*field(:,1)-sn.*field(:,2);
    for start = 1:batch:nz
        b = start:min(nz,start+batch-1);
        sField = es(:,b).*ps;
        radial = er(:,b).*pp;
        fields = [-sn.*sField+c.*radial c.*sField+sn.*radial ez(:,b).*pp];
        bulk(:,:,b) = bulk(:,:,b) + intensity(fields,fftIdx,L,numel(b));
    end
    if mod(i,5)==0 || i==numel(sx)
        progress(sprintf('矢量成像 %d / %d',i,numel(sx)),0.68*i/numel(sx));
    end
end
scale = (L/N)^4/numel(sx);
r.air = n0*scale*interpolateIntensity(air,N);
r.bulk = hypot(p.films(m,1),p.films(m,2))*scale*interpolateIntensity(bulk,N);
end

function a = toGrid(ap,values)
a = zeros(size(ap)); a(ap) = values(:);
end

function I = intensity(fields,idx,L,count)
spectrum = complex(zeros(L^2,3*count));
spectrum(idx,:) = fields;
field = ifft2(reshape(spectrum,L,L,count,3));
I = sum(abs(field).^2,4);
end

function a = interpolateIntensity(a,N)
L = size(a,1);
if L~=N
    % The unused Nyquist bin is zero for even L. Retain FFT wrap order.
    bins = mod(-floor(L/2):ceil(L/2)-1,L)+1;
    dst = mod(-floor(L/2):ceil(L/2)-1,N)+1;
    out = zeros(N,N,size(a,3));
    for k=1:size(a,3)
        src = fft2(a(:,:,k));
        tmp = zeros(N);
        tmp(dst,dst) = src(bins,bins);
        out(:,:,k) = real(ifft2(tmp))*(N/L)^2;
    end
    a = out;
end
a = max(0,a);
end

function a = diffuse(a,sigma)
% Three 1D convolutions with half-sample symmetric extension.
for dim=1:3
    if sigma(dim)==0, continue; end
    n = size(a,dim); half = ceil(3*sigma(dim));
    x = -half:half;
    kernel = exp(-0.5*(x/sigma(dim)).^2);
    shape = [1 1 1]; shape(dim)=numel(x);
    idx = mod((-half:n+half-1),2*n);
    subs = {':',':',':'};
    subs{dim} = 1+min(idx,2*n-1-idx);
    a = convn(a(subs{:}),reshape(kernel/sum(kernel),shape),'valid');
end
end

function T = develop(rate,h,progress)
% Fast iterative method (FIM) on an active set. Same one-sided Eikonal
% discretization as the heap-based MEX. Ghost cells stay at infinity.
sz = size(rate)+2;
T = inf(sz);
T(2:end-1,2:end-1,2)=0;
slow = zeros(sz);
slow(2:end-1,2:end-1,3:end-1)=1./rate(:,:,2:end);
stride = [1 sz(1) sz(1)*sz(2)];
offset = [-stride stride];
active = find(T==0)+stride(3);
iter = 0;
while ~isempty(active)
    iter = iter+1;
    if mod(iter,20)==1
        progress(sprintf('显影迭代 %d · %d 个活动点',iter,numel(active)),0.78);
    end
    lo = min(T(active-stride),T(active+stride));
    [a,order] = sort(lo,2);
    weights = 1./h(order).^2;
    % Shift by the earliest neighbor before solving the local quadratic.
    b = a(:,2)-a(:,1); c = a(:,3)-a(:,1);
    f2 = slow(active).^2;
    u = sqrt(f2./weights(:,1));
    two = find(u>b);
    if ~isempty(two)
        w = weights(two,1)+weights(two,2);
        meanB = b(two).*weights(two,2)./w;
        residual = f2(two)-weights(two,1).*b(two).*meanB;
        u(two) = meanB+sqrt(max(0,residual./w));
    end
    three = find(u>c);
    if ~isempty(three)
        w = weights(three,:);
        delta = a(three,:)-a(three,1);
        meanB = sum(w.*delta,2)./sum(w,2);
        residual = f2(three)-sum(w.*(delta-meanB).^2,2);
        u(three) = meanB+sqrt(max(0,residual./sum(w,2)));
    end
    candidate = a(:,1)+u;
    changed = candidate+1e-12*max(1,candidate)<T(active);
    active = active(changed);
    T(active) = candidate(changed);
    if isempty(active), break; end
    nb = active+offset;
    % Only later arrivals can be decreased by an earlier neighbor.
    next = nb(T(nb)>T(active) & slow(nb)>0);
    active = unique(next(:));
end
T = T(2:end-1,2:end-1,2:end-1);
end

function items = stages()
% Key, label, unit. Complex arrays are retained when saving results.
items = {
    'source',  '01   照明光源',           '0 / 1'
    'mask',    '02   掩模透过率',         '0 / 1'
    'pupil',   '03   投影光瞳 · 振幅',    '|P|'
    'defocus', '03   投影光瞳 · 相位',    'rad'
    'jones_zx','03   Jones 矩阵 · Jzx',   'Jzx'
    'theta',   '04   膜系 · 折射角实部',  'deg'
    'alpha',   '04   膜系 · 轴向衰减系数','1/nm'
    'phase',   '04   膜系 · 单程衰减',    '|a|'
    'ts',      '04   膜系 · s 透射振幅',  '|ts|'
    'tp',      '04   膜系 · p 透射振幅',  '|tp|'
    'rs',      '04   膜系 · s 反射振幅',  '|rs|'
    'rp',      '04   膜系 · p 反射振幅',  '|rp|'
    'air',     '05   空间像',             '相对光强'
    'bulk',    '06   胶内光强',           '相对光强'
    'latent',  '07   曝光潜像',           '浓度'
    'peb',     '08   曝光后烘烤',         '浓度'
    'rate',    '09   显影速率',           'nm/s'
    'arrival', '10   显影液到达时间',     's'
    'remaining','11   显影后保留区域',    '0 / 1'
    'height',  '12   剩余胶厚',           'nm'
    };
end

function v = makeViews(r,key,idx)
% idx is [x y z], one-based. Cut planes have horizontal axis first in name.
p = r.params;
if strcmp(key,'defocus')
    a = angle(r.pupil);
else
    a = r.(key);
end
v.coord = r.x; v.unit = 'nm';
switch key
    case 'source'
        v.coord = linspace(-1,1,p.Ns); v.unit = 'sigma';
        if p.Ns==1, v.coord = 0; end
    case 'mask'
        v.coord = r.x/p.mag;
    case {'pupil','defocus','jones_zx','theta','alpha','phase','ts','tp','rs','rp'}
        radius = floor(p.N*p.dx*p.NA/p.wavelength);
        sub = p.N/2+1+(-radius:radius);
        v.coord = 1000*r.frequency(sub); v.unit = '1/um';
        a = a(sub,sub);
        if strcmp(key,'theta')
            a = real(a)*180/pi;
        elseif ~strcmp(key,'defocus') && ~strcmp(key,'jones_zx')
            a = abs(a);
        end
end
v.volume = ndims(a)==3;
if nargin<3
    [~,mid] = min(abs(v.coord));
    idx = [mid mid ceil(numel(r.z)/2)];
end
upper = [numel(v.coord) numel(v.coord) numel(r.z)];
idx = min(upper,max(1,round(idx)));
v.idx = idx; v.z = r.z;
v.xy = double(a(:,:,min(idx(3),size(a,3))));
if v.volume
    v.xz = double(reshape(a(idx(2),:,:),p.N,[]).');
    v.yz = double(reshape(a(:,idx(1),:),p.N,[]).');
else
    v.xz = v.xy(idx(2),:);
    v.yz = v.xy(:,idx(1)).';
end
vals = [v.xy(:);v.xz(:);v.yz(:)];
v.range = [min(vals) max(vals)];
if any(strcmp(key,{'source','mask','remaining'}))
    v.range = [0 1];
elseif v.range(1)==v.range(2)
    v.range = [min(0,v.range(1)) max(1,v.range(2))];
end
end

function names = parameterLabels()
names = {
    'N','横向网格 N'; 'Ns','光源网格 Ns'; 'dx','横向步长 dx'; 'dz','目标步长 dz'
    'wavelength','波长'; 'NA','数值孔径 NA'; 'mag','缩小倍率'; 'sigma_i','光源内环'
    'sigma_o','光源外环'; 'defocus','离焦量'; 'pol_deg','偏振角 (deg)'; 'pitch','掩模周期'
    'length','掩模长度'; 'periods','周期数'; 'm','目标胶层序号'; 'dose','剂量 (mJ/cm²)'
    'C','曝光常数 C'; 'diffusion','烘烤扩散长度'; 'seconds','显影时间 (s)'; 'r_max','R max (nm/s)'
    'r_min','R min (nm/s)'; 'threshold','缺口阈值'; 'exponent','反应指数'; 'notch','缺口指数'
    'S','选择比 S'};
end

function fig = workbench()
bg = [0.95 0.965 0.987]; ink = [0.105 0.16 0.27]; blue = [0.14 0.31 0.77];
fig = figure('Name','Litho Lab  |  MATLAB 计算光刻','NumberTitle','off', ...
    'Units','normalized','Position',[0.04 0.07 0.92 0.84], ...
    'MenuBar','none','ToolBar','figure','Color',bg,'Tag','LithoLab');
names = parameterLabels(); items = stages();
initial = defaults(false);
result = []; cursor = []; busy = false;
panel = uipanel('Parent',fig,'Units','normalized','Position',[.012 .021 .254 .958], ...
    'BackgroundColor','white','BorderType','none');
control(panel,'text',[.05 .936 .90 .05],'工艺参数   /   长度单位 nm', ...
    'FontWeight','bold','FontSize',12,'HorizontalAlignment','left');
control(panel,'pushbutton',[.04 .87 .44 .054],'快速预览','Callback',@(~,~) preset(false));
control(panel,'pushbutton',[.51 .87 .45 .054],'原始采样','Callback',@(~,~) preset(true));
values = cellfun(@(key) initial.(key),names(:,1));
params = uitable('Parent',panel,'Units','normalized','Position',[.04 .425 .92 .425], ...
    'Data',values,'RowName',names(:,2),'ColumnName',{'参数值'}, ...
    'ColumnEditable',true,'ColumnWidth',{105},'Tag','params','CellEditCallback',@dirty);
control(panel,'text',[.04 .369 .92 .042],'膜系   /   自上而下，首尾为半无限介质', ...
    'HorizontalAlignment','left','FontWeight','bold');
films = uitable('Parent',panel,'Units','normalized','Position',[.04 .214 .92 .155], ...
    'Data',initial.films,'ColumnName',{'n','k','厚度'},'ColumnEditable',true(1,3), ...
    'ColumnWidth',{64 64 66},'CellEditCallback',@dirty,'Tag','films');
control(panel,'pushbutton',[.04 .158 .44 .045],'+ 插入底层膜','Callback',@(~,~) editFilm(1));
control(panel,'pushbutton',[.51 .158 .45 .045],'移除底层膜','Callback',@(~,~) editFilm(-1));
useMex = control(panel,'checkbox',[.04 .10 .93 .048],'优先使用 MEX 显影加速', ...
    'Value',1,'Callback',@dirty);
control(panel,'pushbutton',[.04 .022 .56 .066],'运行模拟','FontWeight','bold', ...
    'BackgroundColor',blue,'ForegroundColor','white','Callback',@runModel,'Tag','run');
saveButton = control(panel,'pushbutton',[.63 .022 .33 .066],'导出 MAT', ...
    'Callback',@saveResult,'Enable','off');

control(fig,'text',[.284 .921 .19 .051],'Litho Lab','FontSize',18, ...
    'FontWeight','bold','HorizontalAlignment','left','BackgroundColor',bg);
selector = control(fig,'popupmenu',[.458 .925 .285 .052],items(:,2), ...
    'Value',find(strcmp(items(:,1),'bulk')),'Tag','stage','Callback',@switchStage);
mode = control(fig,'popupmenu',[.76 .925 .226 .052],{'正交切片 / 双向剖面','俯视图 / 双角度曲面'}, ...
    'Tag','mode','Callback',@redraw);
status = control(fig,'text',[.284 .868 .702 .047],'准备就绪','HorizontalAlignment','left', ...
    'BackgroundColor',bg,'ForegroundColor',blue,'Tag','status');
card = uipanel('Parent',fig,'BorderType','none','BackgroundColor','white', ...
    'Position',[.28 .173 .708 .694],'Units','normalized');
mainAx = axes('Parent',card,'Units','normalized','Position',[.078 .14 .41 .765],'Tag','xy');
topAx = axes('Parent',card,'Units','normalized','Position',[.625 .639 .33 .27],'Tag','xz');
bottomAx = axes('Parent',card,'Units','normalized','Position',[.625 .157 .33 .27],'Tag','yz');
scaleAx = axes('Parent',card,'Units','normalized','Position',[.078 .065 .39 .019]);
set(fig,'Colormap',lithoMap());
bars = cell(1,3); labels = cell(1,3);
for k=1:3
    pos = .286+(k-1)*.236;
    labels{k} = control(fig,'text',[pos .101 .22 .045],'', ...
        'BackgroundColor',bg,'HorizontalAlignment','left','FontWeight','bold');
    bars{k} = control(fig,'slider',[pos .063 .213 .033],'','Callback',@sliderMove, ...
        'Tag',sprintf('slider%d',k));
end
control(fig,'text',[.286 .007 .70 .043], ...
    '点击图像定位截线，拖动滑块切换切片。修改参数后重新运行。', ...
    'BackgroundColor',bg,'HorizontalAlignment','left','ForegroundColor',ink);
runModel();

    function h = control(parent,style,rect,label,varargin)
        h = uicontrol('Parent',parent,'Style',style,'Units','normalized', ...
            'Position',rect,'String',label,'BackgroundColor','white', ...
            'ForegroundColor',ink,'FontSize',10,varargin{:});
    end

    function config = readForm()
        config = defaults(false);
        val = get(params,'Data');
        for ii=1:size(names,1), config.(names{ii,1})=val(ii); end
        config.films = get(films,'Data');
        config.useMex = logical(get(useMex,'Value'));
    end

    function dirty(varargin)
        % Table widgets may also fire edit events when re-enabled.
        if ~busy && ~isempty(result) && ~isequal(readForm(),result.params)
            set(status,'String','参数已修改，图中仍为上次运行结果');
        end
    end

    function preset(fullGrid)
        config = defaults(fullGrid);
        val = get(params,'Data');
        val(1:4) = [config.N;config.Ns;config.dx;config.dz];
        set(params,'Data',val);
        dirty();
    end

    function editFilm(direction)
        f = get(films,'Data');
        if direction>0
            f = [f(1:end-1,:);1.5 0 100;f(end,:)];
        elseif size(f,1)>3
            f(end-1,:) = [];
        end
        set(films,'Data',f);
        dirty();
    end

    function showProgress(msg,fraction)
        if ~ishandle(fig), error('LithoLab:closed','窗口已关闭'); end
        set(status,'String',sprintf('%3.0f%%    %s',100*fraction,msg));
        drawnow;
    end

    function runModel(varargin)
        if busy, return; end
        busy = true;
        controls = findall(panel,'Type','uicontrol');
        set(controls,'Enable','off');
        set(params,'ColumnEditable',false);
        set(films,'ColumnEditable',false(1,3));
        try
            config = readForm();
            showProgress('准备计算',0);
            result = simulate(config,result,@showProgress);
            if ~ishandle(fig), return; end
            setappdata(fig,'result',result);
            cursor = [];
            redraw();
            set(status,'String',sprintf('%d × %d × %d    ·    %d 个光源点    ·    %s    ·    %.3f s', ...
                config.N,config.N,numel(result.z),nnz(result.source),result.solver,result.timing.total));
        catch err
            if ~ishandle(fig), return; end
            set(status,'String',['运行失败 · ' err.message]);
            warning('LithoLab:run','%s',err.message);
        end
        set(controls,'Enable','on');
        set(params,'ColumnEditable',true);
        set(films,'ColumnEditable',true(1,3));
        busy = false;
        if isempty(result), set(saveButton,'Enable','off'); end
    end

    function saveResult(varargin)
        if isempty(result) || busy, return; end
        [file,folder] = uiputfile('*.mat','保存仿真结果','litho_result.mat');
        if isequal(file,0), return; end
        data = result; %#ok<NASGU>
        if exist('OCTAVE_VERSION','builtin')
            save(fullfile(folder,file),'data','-mat7-binary');
        else
            save(fullfile(folder,file),'data','-v7.3');
        end
        set(status,'String',['已保存   ' fullfile(folder,file)]);
    end

    function switchStage(varargin)
        if ~isempty(result)
            j = get(selector,'Value');
            v = makeViews(result,items{j,1});
            if ~isempty(cursor)
                v.idx(3) = cursor(3);
                if numel(v.coord)==result.params.N && ~strcmp(items{j,1},'source') && ...
                        get(bars{1},'Max')==result.params.N
                    v.idx(1:2) = cursor(1:2);
                end
            end
            cursor = v.idx;
            redraw();
        end
    end

    function sliderMove(varargin)
        if isempty(result), return; end
        cursor = cellfun(@(h) round(get(h,'Value')),bars);
        redraw();
    end

    function locate(ax,v,plane)
        point = get(ax,'CurrentPoint');
        if plane==1
            [~,cursor(1)] = min(abs(v.coord-point(1,1)));
            [~,cursor(2)] = min(abs(v.coord-point(1,2)));
        else
            [~,cursor(plane-1)] = min(abs(v.coord-point(1,1)));
            [~,cursor(3)] = min(abs(v.z-point(1,2)));
        end
        redraw();
    end

    function redraw(varargin)
        if isempty(result), return; end
        j = get(selector,'Value'); key = items{j,1}; unit = items{j,3};
        if isempty(cursor)
            v = makeViews(result,key);
        else
            v = makeViews(result,key,cursor);
        end
        cursor = v.idx;
        letters = 'XYZ';
        for dim=1:3
            coord = v.coord; coordUnit = v.unit;
            if dim==3, coord=v.z; coordUnit='nm'; end
            span = max(1,numel(coord)-1);
            set(bars{dim},'Min',1,'Max',span+1,'Value',cursor(dim), ...
                'SliderStep',[1/span min(1,10/span)],'Enable','on');
            set(labels{dim},'String',sprintf('%c   %.5g %s',letters(dim),coord(cursor(dim)),coordUnit));
            if numel(coord)==1 || (dim==3 && ~v.volume)
                set(bars{dim},'Enable','off');
                if dim==3, set(labels{dim},'String','二维数据'); end
            end
        end
        xy = v.coord;
        px = xy(cursor(1)); py = xy(cursor(2)); pz = v.z(cursor(3));
        showImage(mainAx,xy,xy,v.xy,v.range,@(~,~) locate(mainAx,v,1));
        axis(mainAx,'image');
        mark(mainAx,px,py);
        xlabel(mainAx,['X / ' v.unit]); ylabel(mainAx,['Y / ' v.unit]);
        title(mainAx,['XY    ' items{j,2} '   (' unit ')'],'Interpreter','none');
        imagesc(scaleAx,linspace(0,1,256));
        set(scaleAx,'YTick',[],'XTick',[1 128 256],'FontSize',8, ...
            'XTickLabel',arrayfun(@(a) sprintf('%.4g',a),linspace(v.range(1),v.range(2),3),'UniformOutput',false));
        if get(mode,'Value')==2 && numel(xy)>1
            surfaceView(topAx,v,unit,-42);
            surfaceView(bottomAx,v,unit,48);
        elseif v.volume
            showImage(topAx,xy,v.z,v.xz,v.range,@(~,~) locate(topAx,v,2));
            showImage(bottomAx,xy,v.z,v.yz,v.range,@(~,~) locate(bottomAx,v,3));
            mark(topAx,px,pz); mark(bottomAx,py,pz);
            xlabel(topAx,'X / nm'); ylabel(topAx,'Z / nm');
            xlabel(bottomAx,'Y / nm'); ylabel(bottomAx,'Z / nm');
            title(topAx,sprintf('XZ     Y = %.4g nm',py));
            title(bottomAx,sprintf('YZ     X = %.4g nm',px));
        else
            profile(topAx,xy,v.xz,px,'X',v.unit,unit,py,'Y');
            profile(bottomAx,xy,v.yz,py,'Y',v.unit,unit,px,'X');
        end
        setappdata(fig,'cursor',cursor);
    end
end

function showImage(ax,x,y,a,limits,callback)
cla(ax);
im = imagesc(ax,x,y,a);
set(im,'ButtonDownFcn',callback);
set(ax,'YDir','reverse','CLim',limits,'TickDir','out','FontSize',9);
view(ax,2);
end

function mark(ax,x,y)
line(ax,xlim(ax),[y y],'Color','w','LineStyle','--','HitTest','off');
line(ax,[x x],ylim(ax),'Color','w','LineStyle','--','HitTest','off');
end

function profile(ax,x,a,point,label,coordUnit,unit,fixed,other)
cla(ax);
plot(ax,x,a,'Color',[.14 .31 .77],'LineWidth',1.6);
if numel(x)==1, line(ax,x,a,'Marker','o'); end
view(ax,2);
set(ax,'YDir','normal','FontSize',9);
grid(ax,'on');
line(ax,[point point],ylim(ax),'Color',[.8 .35 .1],'LineStyle','--');
xlabel(ax,[label ' / ' coordUnit]); ylabel(ax,unit);
title(ax,sprintf('%s 方向剖面     %s = %.4g %s',label,other,fixed,coordUnit));
end

function surfaceView(ax,v,unit,azimuth)
cla(ax);
surf(ax,v.coord,v.coord,v.xy,'EdgeColor','none');
view(ax,azimuth,32); axis(ax,'tight');
set(ax,'CLim',v.range,'YDir','normal','FontSize',8);
xlabel(ax,['X / ' v.unit]); ylabel(ax,['Y / ' v.unit]); zlabel(ax,unit);
title(ax,sprintf('XY 曲面    方位角 %d°',azimuth));
end

function map = lithoMap()
% Fixed scale for all three axes, independent of the installed release.
map = interp1(linspace(0,1,6),[10 21 52;24 60 128;23 111 162;25 168 174; ...
    113 212 166;255 213 86]/255,linspace(0,1,256));
end

function test_LithoLab(testGUI)
% Run test_LithoLab for numerical tests or test_LithoLab(true) with a desktop.
if nargin==0, testGUI = false; end
p = LithoLab('defaults');
J = LithoLab('jones',[0 .8]/365,[0 0],365,1);
near(J(:,:,1),eye(3),1e-14);
near(J(:,:,2),[.6 0 .8;0 1 0;-.8 0 .6],1e-14);
near(J(:,:,2).'*J(:,:,2),eye(3),1e-14);
for pol = 'sp'
    a = LithoLab('film',pol,0,[1 0 0;1.5 0 0],365);
    near(a.t,[1 .8],1e-13);
    near(a.r,[-.2 0],1e-13);
    a = LithoLab('film',pol,linspace(0,1.15,20),[1 0 0;1.7 0 700;1.2 0 200;1.45 0 0],365);
    energy = abs(a.r(:,1)).^2 + real(a.kz(:,end))./real(a.kz(:,1)).*abs(a.t(:,end)).^2;
    near(energy,ones(20,1),1e-13);
    a = LithoLab('film',pol,1,[1.5 0 0;1 0 0],365);
    assert(imag(a.kz(2))>0);
    near(abs(a.r(1)),1,1e-13);
end
a = LithoLab('film','p',atan(1.5),[1 0 0;1.5 0 0],365);
assert(abs(a.r(1))<1e-13);
a = LithoLab('film','s',0,p.films,p.wavelength);
near(a.alpha,4*pi*p.films(:,2).'/p.wavelength,1e-13);
near(abs(a.a(2))^2,exp(-a.alpha(2)*p.films(2,3)),1e-13);
disp('PASS   Jones, Snell, Fresnel, absorption and energy balance');

p.useMex = false;
r = LithoLab('simulate',p);
assert(nnz(r.source)==28 && isequal(size(r.bulk),[96 96 36]));
% Baseline from Python litholab.process.simulate(Settings()).
near(max(r.air(:)),0.7661529931681831,1e-12);
near(max(r.bulk(:)),0.5943338350007195,1e-12);
near(max(r.arrival(:)),19404.200497934893,1e-5);
near(r.latent,exp(-p.C*p.dose*r.bulk),1e-13);
near(mean(mean(mean(r.peb))),mean(mean(mean(r.latent))),1e-13);
assert(all(isfinite(r.arrival(:))) && min(r.height(:))==0);
v = LithoLab('views',r,'bulk',[22 30 9]);
near(v.xy,r.bulk(:,:,9),0);
near(v.xz,squeeze(r.bulk(30,:,:)).',0);
near(v.yz,squeeze(r.bulk(:,22,:)).',0);
v = LithoLab('views',r,'air',[22 30 9]);
near(v.xz,r.air(30,:),0);
near(v.yz,r.air(:,22).',0);
items = LithoLab('stages');
for j=1:size(items,1)
    v = LithoLab('views',r,items{j,1});
    assert(all(isfinite(v.range)) && v.range(2)>v.range(1));
end
disp('PASS   preview reference, exposure, all stages and orthogonal views');

if exist('litho_fmm','file')==3
    useCompiled = p; useCompiled.useMex = true;
    fast = LithoLab('simulate',useCompiled,r);
    near(fast.arrival,r.arrival,1e-5);
    near(fast.height,r.height,1e-6);
    assert(isequal(fast.remaining,r.remaining));
    fprintf('PASS   FIM %.3f s, compiled FMM %.3f s (development)\n', ...
        r.timing.development,fast.timing.development);
else
    disp('SKIP   optional compiled MEX comparison');
end

p.seconds = 0;
zeroTime = LithoLab('simulate',p,r);
assert(isequal(r.arrival,zeroTime.arrival));
near(zeroTime.height,700*ones(p.N),1e-12);
p.dose = 0; p.seconds = 60;
dark = LithoLab('simulate',p,r);
near(dark.rate,p.r_min*ones(size(r.rate)),1e-12);
near(dark.height,(700-p.seconds*p.r_min)*ones(p.N),1e-10);
disp('PASS   caching, zero development time and uniform dissolution');

p = LithoLab('defaults');
p.N = 64; p.Ns = 7; p.dz = 70; p.pol_deg = 33; p.defocus = 210;
small = LithoLab('simulate',p);
p.dense = true;
large = LithoLab('simulate',p,small);
near(small.air,large.air,1e-12);
near(small.bulk,large.bulk,1e-12);
fprintf('PASS   cropped FFT %.3f s, dense FFT %.3f s (optics)\n', ...
    small.timing.optics,large.timing.optics);
p.N = 32; p.Ns = 1; p.sigma_i = 0; p.pitch = 50000;
p.films = [1 0 0;1 0 700;1 0 0]; p.useMex = false;
uniform = LithoLab('simulate',p);
near(uniform.bulk,ones(size(uniform.bulk)),1e-12);
near(uniform.air,ones(p.N),1e-12);
p.sigma_i = .5;
failed = false;
try
    LithoLab('simulate',p);
catch
    failed = true;
end
assert(failed,'An empty source must be rejected');
disp('PASS   uniform mask and invalid illumination');
if testGUI, checkGUI(items); end
end

function near(a,b,tol)
assert(isequal(size(a),size(b)) && max(abs(a(:)-b(:)))<=tol,'Numerical mismatch');
end

function checkGUI(items)
prev = get(0,'DefaultFigureVisible');
cleanup = onCleanup(@() set(0,'DefaultFigureVisible',prev)); %#ok<NASGU>
set(0,'DefaultFigureVisible','off');
fig = LithoLab();
finish = onCleanup(@() close(fig)); %#ok<NASGU>
assert(~isempty(getappdata(fig,'cursor')),'GUI preview failed');
control = @(key) findobj(fig,'Tag',key);
for mode=1:2
    choose(control('mode'),mode);
    for j=1:size(items,1)
        choose(control('stage'),j);
        assert(numel(findobj(fig,'Type','axes'))==4);
    end
end
choose(control('mode'),1);
choose(control('stage'),find(strcmp(items(:,1),'bulk')));
for k=1:3, choose(control(sprintf('slider%d',k)),k+2); end
assert(isequal(getappdata(fig,'cursor'),[3 4 5]));
table = control('params');
vals = get(table,'Data');
rows = get(table,'RowName');
vals(strcmp(rows,'显影时间 (s)'))=0;
set(table,'Data',vals);
feval(get(control('run'),'Callback'),[],[]);
r = getappdata(fig,'result');
assert(r.params.seconds==0 && all(r.height(:)==700));
disp('PASS   GUI stages, surface angles, sliders and parameter recomputation');
end

function choose(h,value)
set(h,'Value',value);
feval(get(h,'Callback'),h,[]);
end

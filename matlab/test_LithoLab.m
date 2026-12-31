function test_LithoLab(testGUI)
% Run test_LithoLab for numerical tests or test_LithoLab(true) with a desktop.
if nargin==0, testGUI = false; end
p = LithoLab('defaults');
p.open_frame=false; p.length=8000; p.periods=3;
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
q=p; q.relative_rc=true;
rel=LithoLab('simulate',q,r);
u=p.wavelength*hypot(r.source_rays(:,1),r.source_rays(:,2));
ratio=sqrt(1-(u/(p.mag*p.films(1,1))).^2)./sqrt(1-u.^2);
near(rel.source_rays(:,3),r.source_rays(:,3).*ratio,1e-13);
assert(rel.bulk_factor==1 && max(rel.air(:))<max(r.air(:)));
assert(isequal(r.x,((1:p.N)-(p.N+1)/2)*p.dx) && r.frequency(p.N/2+1)==0);
assert(nnz(r.source)==28 && isequal(size(r.bulk),[96 96 35]));
folder=tempname;
path=LithoLab('exportmat',r,fullfile(folder,'run'));
saved=load(path,'data');
assert(isequaln(saved.data,r));
delete(path);
bundle=LithoLab('exportzip',r,'bulk',[3 4 5],fullfile(folder,'result.zip'));
unzip(bundle,folder);
saved=load(fullfile(folder,'data.mat'),'data');
assert(isequaln(saved.data,r) && numel(dir(fullfile(folder,'*.txt')))==75);
assert(numel(dir(fullfile(folder,'*.csv')))==5);
info=jsondecode(fileread(fullfile(folder,'manifest.json')));
assert(strcmp(info.schema,'LithoLab/2') && isequal(info.cursor_xyz(:),[3;4;5]));
f=load(fullfile(folder,'fields.mat'),'fields');
assert(isequaln(f.fields,LithoLab('fields',saved.data,info.source_index,5)));
assert(info.parameters.full_development && strcmp(info.units.theta,'rad'));
near(saved.data.interface_rp(:,end),r.layer_rp(:,end-1),0);
near(saved.data.layer_ts(:,p.m),r.ts(r.aperture),0);
near(saved.data.layer_rp(:,p.m),r.rp(r.aperture),0);
near(saved.data.wave_import+saved.data.wave_zernike,r.wavefront,0);
depth=dlmread(fullfile(folder,'depth.csv'),',',1,0);
near(depth(:,1),r.z(:),1e-13);
near(depth(:,3),reshape(mean(mean(r.bulk,1),2),[],1),1e-12);
delete(fullfile(folder,'*.csv')); delete(fullfile(folder,'manifest.json'));
delete(fullfile(folder,'fields.mat'));
delete(bundle); delete(fullfile(folder,'data.mat'));
assert(LithoLab('exporttxt',r,'bulk',[3 4 5],folder)==75);
v=LithoLab('views',r,'bulk',[3 4 5]);
near(LithoLab('readtxt',fullfile(folder,'bulk_XZ.txt')),v.xz,1e-13);
near(LithoLab('readtxt',fullfile(folder,'bulk_YZ.txt')),v.yz,1e-13);
delete(fullfile(folder,'*.txt')); rmdir(folder);
for model={'MACK','NORCH','ENHANCED MACK','ENHANCED NORCH'}
    q=p; q.model=model{1};
    curve=LithoLab('rate',[1 .5 0],q);
    near(curve(1),p.r_min,1e-12);
    assert(all(diff(curve)>0));
end
near(LithoLab('rate',[0 .65 1],p),[115.6 7.01690223 .036],1e-8);
% Baseline from Python litholab.process.simulate(Settings()).
near(max(r.air(:)),0.7067731893335658,1e-12);
near(max(r.bulk(:)),0.5365897906342934,1e-12);
near(max(r.arrival(:)),18850.18994701176,1e-5);
near(r.z,10:20:690,0); near(r.source_axis,linspace(-1,1,9),0);
near(r.air_defocus,p.defocus+r.z,0);
q=p; q.defocus=p.defocus+r.z(end);
shifted=LithoLab('simulate',q);
near(r.air3d(:,:,end),shifted.air,1e-11);
near(r.latent,exp(-p.C*p.dose*r.bulk),1e-13);
near(mean(r.peb(:)),mean(r.latent(:)),1e-13);
assert(all(all(r.arrival(:,:,1)==0)));
assert(isequal(r.remaining,r.arrival>p.seconds));
near(r.height,sum(r.remaining,3)*20,0);
assert(all(isfinite(r.arrival(:))));
near(min(r.height(:)),80,1e-5);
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
near(zeroTime.height,680*ones(p.N),1e-12);
p.dose = 0; p.seconds = 60;
dark = LithoLab('simulate',p,r);
near(dark.rate,p.r_min*ones(size(r.rate)),1e-12);
near(dark.height,680*ones(p.N),1e-10);
disp('PASS   caching, zero development time and uniform dissolution');

p = LithoLab('defaults');
p.length=8000; p.periods=3;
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
testCutoff(r.params,r);
testRepeatedSections();
testClearField();
testUnpolarized();
testSettingsFile();
testSection();
testUpdatePlan();
x=-5:5; h=min(4,5-abs(x));
f=LithoLab('fitprofile',x,h,6,4);
near(f.angles,[45 45],1e-12); near(f.mean_cd,9.2,1e-12);
g=LithoLab('fitprofile',x,4-h,6,4);
assert(f.ridge && ~g.ridge); near(g.mean_cd,2.8,1e-12);
assert(isempty(LithoLab('fitprofile',x,h,1,4)));
assert(isempty(LithoLab('fitprofile',x,h*.75,6,4,5,15,85)));
t=-4:4; f=LithoLab('fitprofile',t.*abs(t),4-abs(t),5,4);
near(f.mean_cd,25.91555555555556,1e-11); near(f.angles,[1 1]*7.849749245,1e-8);
g=LithoLab('fitprofile',t.*abs(t),4-abs(t),5,4,5,30,25);
near(g.mean_cd,21.92353333333333,1e-11); near(g.angles,[1 1]*9.7275785514,1e-8);
disp('PASS   trapezoid, opening, clipped and incomplete profiles');
testEzModes();
testAbbe();
checkScalarAir();
testFeatures();
testLargeSettings();
testSourceGrid();
testSharedGrid();
testLines();
testDenseLineMask();
testLattice();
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
assert(strcmp(get(fig,'HandleVisibility'),'off') && strcmp(get(fig,'WindowStyle'),'normal'));
waitForRun(fig);
assert(~isempty(getappdata(fig,'cursor')),'GUI preview failed');
control = @(key) findobj(fig,'Tag',key);
for mode=1:2
    choose(control('mode'),mode);
    for j=1:size(items,1)
        choose(control('stage'),j);
        assert(numel(findobj(fig,'Type','axes'))>=4);
    end
end
choose(control('mode'),1);
choose(control('stage'),find(strcmp(items(:,1),'bulk')));
for k=1:3, choose(control(sprintf('slider%d',k)),k+2); end
assert(isequal(getappdata(fig,'cursor'),[3 4 5]));
for tab=1:4
    choose(control(sprintf('tab%d',tab)),1);
end
choose(control('tab3'),1);
set(control('defocus'),'String','250');
feval(get(control('defocus'),'Callback'),[],[]);
wave=get(findobj(control('previewWave'),'Type','image'),'CData');
assert(~isempty(wave) && max(wave(:))>.1);
choose(control('tab4'),1);
layers=get(control('films'),'Data');
layers(2,1)=2.75; set(control('films'),'Data',layers);
feval(get(control('films'),'CellEditCallback'),[],[]);
assert(~get(control('fullDevelopment'),'Value'));
assert(strcmp(get(control('stop'),'Enable'),'off'));
c2=get(control('layer2'),'FaceColor'); c3=get(control('layer3'),'FaceColor');
assert(c2(1)<c3(1));
a=get(control('layer2'),'YData'); b=get(control('layer3'),'YData');
assert((max(a)-min(a))/(max(b)-min(b))==layers(2,3)/layers(3,3));
choose(control('waferMode'),3); choose(control('model'),4);
choose(control('sourceType'),1);
choose(control('polarization'),3);
choose(control('lineDirection'),2);
assert(str2double(get(control('rotation'),'String'))==90);
set(control('waveRotation'),'String','37');
choose(control('maskType'),4);
choose(control('fullDevelopment'),0);
set(control('seconds'),'String','0');
feval(get(control('run'),'Callback'),[],[]);
waitForRun(fig);
r = getappdata(fig,'result');
assert(strcmp(r.params.model,'ENHANCED MACK'));
assert(r.params.seconds==0 && all(r.height(:)==700-700/numel(r.z)) && ~r.params.fullDevelopment);
assert(strcmp(r.params.maskType,'denseHoles') && strcmp(r.params.polarization,'s'));
assert(r.params.waveRotation==37 && isfield(r,'hole_orders'));
choose(control('stage'),find(strcmp(items(:,1),'arrival')));
disp('PASS   GUI stages, surface angles, sliders and parameter recomputation');
end

function waitForRun(fig)
started=tic;
button=findall(fig,'Tag','run');
while strcmp(get(button,'Enable'),'off')
    assert(toc(started)<180,'GUI simulation timed out');
    pause(.05);
end
end

function choose(h,value)
set(h,'Value',value);
feval(get(h,'Callback'),h,[]);
end

function testLattice()
p=LithoLab('defaults'); p.N=64; p.Ns=1; p.sigma_i=0; p.dz=140;
p.maskType='denseHoles'; p.pitch=2560; p.pitchX=1280;
p.waveData=[-.03 .03;-.03 .03]; p.zernike(2)=.04;
r=LithoLab('simulate',p);
p.waveRotation=90;
r=LithoLab('simulate',p,r);
near(r.wavefront,(.04*r.frequency(:)*p.wavelength/p.NA+.03*max(-1,min(1,2*r.frequency(:)*p.wavelength/p.NA))).*r.aperture,1e-14);
q=p; q.maskType='txt'; q.maskData=r.mask; q.dense=true;
ref=LithoLab('simulate',q);
near(r.air,ref.air,1e-12); near(r.bulk,ref.bulk,1e-12);
p.rotation=31; p.waveRotation=37; p.Ns=5; p.pitch=2048;
r=LithoLab('simulate',p);
assert(isfield(r,'hole_orders'));
air=zeros(p.N); bulk=air;
for i=1:size(r.source_rays,1)
    f=LithoLab('fields',r,i,2);
    air=air+sum(abs(f.air).^2,3);
    bulk=bulk+sum(abs(f.bulk).^2,3);
end
near(air*r.air_scale,r.air,1e-12);
near(bulk*r.bulk_scale,r.bulk(:,:,2),1e-12);
disp('PASS   periodic holes and independent wavefront rotation');
end

function testAbbe()
p=LithoLab('defaults'); p.N=64; p.dz=140; p.fullDevelopment=false;
p.imaging='scalar'; p.defocus=90;
raw=LithoLab('simulate',p);
near(raw.air_scale*raw.clear_intensity,p.films(1,1),1e-12);
near(raw.bulk_scale*raw.clear_intensity,hypot(p.films(p.m,1),p.films(p.m,2)),1e-12);
near(raw.latent,exp(-p.C*p.dose*raw.bulk),1e-12);
q=p; q.bulk_target=1.0137;
aligned=LithoLab('simulate',q,raw);
direct=LithoLab('simulate',q);
near(max(aligned.bulk(:)),q.bulk_target,1e-12);
near(aligned.bulk,direct.bulk,1e-12);
near(aligned.air,raw.air,0);
assert(~isfield(aligned,'bulk_edges'));
near(aligned.latent,exp(-p.C*p.dose*aligned.bulk),1e-12);
restored=LithoLab('simulate',p,aligned);
near(restored.bulk,raw.bulk,1e-12);
for kind={'isolatedHole','denseLines','denseHoles'}
    p.maskType=kind{1}; r=LithoLab('simulate',p);
    q=p; q.imaging='vector'; vec=LithoLab('simulate',q);
    near(r.pupil,vec.pupil,1e-12);
    assert(max(abs(r.pupil(:)))>1);
    q=p; q.ez_mode='B'; q.polarization='p';
    other=LithoLab('simulate',q,r);
    near(other.air3d,r.air3d,0); near(other.bulk,r.bulk,0);
    total=zeros(p.N);
    for j=1:size(r.source_rays,1)
        f=LithoLab('fields',r,j,2);
        total=total+abs(f.bulk(:,:,1)).^2;
    end
    near(total*r.bulk_scale,r.bulk(:,:,2),1e-12);
    if strcmp(p.maskType,'isolatedHole')
        [x,y]=meshgrid(r.mask_axis); ref=zeros(p.N);
        for j=1:size(r.source_rays,1)
            ray=r.source_rays(j,:);
            spectrum=fft2(r.mask.*exp(2i*pi*(x*ray(1)+y*ray(2))));
            ref=ref+ray(3)*abs(ifft2(spectrum.*ifftshift(r.pupil))).^2;
        end
        near(ref*r.air_scale,r.air,1e-12);
    end
end
disp('PASS   scalar Abbe, direct FFT and film fields');
end

function testEzModes()
p=LithoLab('defaults'); p.N=48; p.dz=350; p.fullDevelopment=false;
p.films=[1 0 0;1 0 700;1 0 0];
for kind={'isolatedHole','denseLines','denseHoles'}
    p.maskType=kind{1}; p.ez_mode='A';
    a=LithoLab('simulate',p);
    p.ez_mode='B'; b=LithoLab('simulate',p,a);
    for name={'jones_ill','jones_obj','jones_img'}
        ja=a.(name{1}); jb=b.(name{1});
        assert(isequal(ja(:,1:2,:),jb(:,1:2,:)));
        assert(all(reshape(jb(:,3,:)==0,[],1)));
        near(reshape(sum(ja(:,3,:).^2,1),[],1),ones(size(ja,3),1),1e-12);
    end
    assert(isequal(a.pupil,b.pupil) && isequal(a.source_rays,b.source_rays));
    assert(~isfield(b,'z_edges'));
    assert(isequal(a.bulk,b.bulk) && max(abs(a.air(:)-b.air(:)))>1e-6);
    for item={a,b}
        data=item{1};
        total=zeros(p.N); longitudinal=0;
        for i=1:size(data.source_rays,1)
            f=LithoLab('fields',data,i,1);
            total=total+sum(abs(f.air).^2,3);
            longitudinal=longitudinal+sum(sum(abs(f.air(:,:,3)).^2));
        end
        near(total*data.air_scale,data.air,1e-12);
        assert(longitudinal>0);
    end
end
disp('PASS   three SPK/SP matrices and global longitudinal fields');
end

function testUpdatePlan()
p=LithoLab('defaults'); p.N=24; p.Ns=5; p.dz=175; p.useMex=false;
r=LithoLab('simulate',p);
changes={'cd_low_pct',7,'profile';'seconds',20,'height';'fullDevelopment',false,'arrival';...
    'notch',21,'rate';'diffusion',20,'peb';'dose',180,'latent';'defocus',150,'objective';...
    'cd',500,'mask';'polarization','s','source'};
for j=1:size(changes,1)
    q=p;q.(changes{j,1})=changes{j,2};
    plan=LithoLab('updateplan',p,q);
    keys=fieldnames(plan);assert(strcmp(keys{find(cell2mat(struct2cell(plan)),1)},changes{j,3}));
    a=LithoLab('simulate',q,r); b=LithoLab('simulate',q);
    for name={'air','bulk','latent','peb','rate','height'}
        k=name{1}; near(a.(k),b.(k),1e-10);
    end
end
for kind={'denseLines','denseHoles','isolatedHole'}
    for model={'vector','scalar'}
        p.maskType=kind{1};p.imaging=model{1};p.polarization='unpolarized';p.N=33;
        p.fullDevelopment=false;r=LithoLab('simulate',p);
        q=p;q.films(end,:)=[1.6 0 0];
        a=LithoLab('simulate',q,r);b=LithoLab('simulate',q);
        near(a.air3d,r.air3d,0);near(a.bulk,b.bulk,1e-10);near(a.height,b.height,1e-10);
        assert(strcmp(a.updateStage,'胶内光强'));
    end
end
disp('PASS   dependency plan and incremental versus full results');
end

function testSettingsFile()
p=LithoLab('defaults'); p.N=24; p.dz=180; p.useMex=false; p.fullDevelopment=false;
p.sourceType='txt'; p.sourceData=1; p.polarization='unpolarized';
p.maskType='txt'; p.maskData=[0 1;.2 .6]; p.waveData=.015;
p.zernike=(0:36)'*.001; p.rectangles=p.rectangles(1,:); p.dose=173.5;
path=LithoLab('exportsettings',p,tempname);
cleanup=onCleanup(@() delete(path)); %#ok<NASGU>
q=LithoLab('importsettings',path);
for key=fieldnames(p).'
    k=key{1};
    if isnumeric(p.(k)) && ~isempty(p.(k)), near(p.(k),q.(k),1e-12); else, assert(isequal(p.(k),q.(k))); end
end
a=LithoLab('simulate',p); b=LithoLab('simulate',q);
near(a.air,b.air,1e-12); near(a.bulk,b.bulk,1e-12); near(a.height,b.height,1e-8);

% Rectangular TXT masks retain exact dimensions, row/column ordering,
% amplitudes and simulation output in portable settings files.
masks={[0 1 .5;.25 .75 1], [0 .5 1], [0;.5;1], .5};
encoded={'[[0,1,0.5],[0.25,0.75,1]]','[[0,0.5,1]]','[[0],[0.5],[1]]','[[0.5]]'};
for i=1:numel(masks)
    p.maskData=masks{i};
    LithoLab('exportsettings',p,path);
    json=regexprep(fileread(path),'\s','');
    assert(~isempty(strfind(json,['"mask_data":' encoded{i}])),'Mask JSON must contain nested row arrays');
    q=LithoLab('importsettings',path);
    assert(isequal(q.maskData,p.maskData),'Mask dimensions or values changed');
    LithoLab('exportsettings',q,path);
    q=LithoLab('importsettings',path);
    assert(isequal(q.maskData,p.maskData),'Second mask JSON round trip changed the matrix');
    a=LithoLab('simulate',p); b=LithoLab('simulate',q);
    near(a.mask,b.mask,0); near(a.air,b.air,1e-12);
    near(a.bulk,b.bulk,1e-12); near(a.height,b.height,1e-8);
end
% Reject invalid amplitudes, non-matrix masks, and preserve the other
% settings matrix constraints.
for bad={[-.1 1],[0 1.1],[0 Inf],[0 NaN],[0 .5i],zeros(2,3,2),[]}
    q=p; q.maskData=bad{1};
    rejectSettings(@() LithoLab('exportsettings',q,path));
end
for key={'sourceData','waveData','rectangles'}
    q=p; q.(key{1})=ones(2,3);
    rejectSettings(@() LithoLab('exportsettings',q,path));
end
p.maskData=.5; LithoLab('exportsettings',p,path); json=fileread(path);
for bad={'[0,1]','[[0,1],[1]]','[[0,1.1]]','[[null]]','[[true]]','[[[0]]]','[]'}
    fid=fopen(path,'wt'); assert(fid>=0);
    fprintf(fid,'%s',strrep(json,'"mask_data":[[0.5]]',['"mask_data":' bad{1}]));
    fclose(fid);
    rejectSettings(@() LithoLab('importsettings',path));
end
% [] remains the canonical unused-mask value.
p.maskType='denseLines'; p.maskData=[]; LithoLab('exportsettings',p,path);
q=LithoLab('importsettings',path); assert(isempty(q.maskData));
disp('PASS   settings JSON round trip, rectangular masks and replay');
end

function rejectSettings(action)
failed=false;
try
    action();
catch
    failed=true;
end
assert(failed,'Invalid settings matrix must be rejected');
end

function testUnpolarized()
p=LithoLab('defaults'); p.N=32; p.Ns=5; p.dz=200; p.fullDevelopment=false;
for kind={'denseLines','isolatedHole','denseHoles'}
    p.maskType=kind{1};
    if strcmp(p.maskType,'isolatedHole'), p.ez_mode='B'; else, p.ez_mode='A'; end
    p.polarization='x'; x=LithoLab('simulate',p);
    p.polarization='y'; y=LithoLab('simulate',p,x);
    p.polarization='unpolarized'; r=LithoLab('simulate',p,y);
    for name={'air','air3d','bulk'}
        k=name{1}; near(r.(k),(x.(k)+y.(k))/2,1e-12);
    end
    near(sum(r.source_rays(:,3)),1,1e-12);
    near(r.source_rays(1:2:end,4:6),x.source_rays(:,4:6),1e-12);
    near(r.source_rays(2:2:end,4:6),y.source_rays(:,4:6),1e-12);
    total=zeros(p.N);
    for j=1:size(r.source_rays,1)
        f=LithoLab('fields',r,j,1);
        total=total+sum(abs(f.bulk).^2,3);
    end
    near(total*r.bulk_scale,r.bulk(:,:,1),1e-12);
end
disp('PASS   unpolarized X/Y mixture and field reconstruction');
end

function testClearField()
p=LithoLab('defaults'); p.maskType='txt'; p.maskData=ones(2);
r=LithoLab('simulate',p);
near(r.air,ones(p.N),1e-12);
q=p; q.open_frame=false;
clearRaw=LithoLab('simulate',q,r);
near(clearRaw.air,r.clear_intensity*ones(p.N),1e-12);
near(clearRaw.bulk,r.bulk.*r.clear_intensity,1e-12);
near(r.bulk(:,:,1)*r.clear_intensity,1.0097895102763468*ones(p.N),1e-12);
total=zeros(p.N);
for i=1:size(r.source_rays,1)
    f=LithoLab('fields',r,i,1);
    total=total+r.bulk_scale*sum(abs(f.bulk).^2,3);
end
near(total,r.bulk(:,:,1),1e-12);
p.Ns=1; p.sigma_i=0; p.dz=365/6;
p.films=[1 0 0;1.5 0 365/3;1 0 0];
r=LithoLab('simulate',p);
near(reshape(r.bulk(1,1,:),1,[]),[13/12 13/12],1e-12);
assert(~isfield(r,'bulk_edges'));
disp('PASS   off-grid illumination and unscaled standing-wave peaks');
end

function testRepeatedSections()
p=LithoLab('defaults'); p.N=33; p.dz=35; p.Ns=5; p.useMex=false;
for angle=[0 90]
    p.rotation=angle;
    for full=[false true]
        p.fullDevelopment=full;
        r=LithoLab('simulate',p);
        % Perturb only a seed speed (T=0 by definition) to force the full grid.
        previous=r; previous.rate(1,1,1)=2*r.rate(1,1,1); previous.timeLimit=-1;
        ref=LithoLab('simulate',p,previous);
        assert(isequal(r.arrival,ref.arrival) && isequal(r.remaining,ref.remaining));
        assert(isequal(r.height,ref.height));
    end
end
disp('PASS   repeated sections match full-grid development');
end

function testLargeSettings()
p=LithoLab('defaults'); p.N=9; p.Ns=1; p.sigma_i=0; p.dz=4;
p.diffusion=405; p.fullDevelopment=false; p.seconds=0;
p.films=[p.films(1:end-1,:);repmat([1.5 0 20],30,1);p.films(end,:)];
r=LithoLab('simulate',p);
assert(size(r.layer_theta,2)==34 && numel(r.z)==175 && all(isfinite(r.peb(:))));
p.dz=800;
r=LithoLab('simulate',p);
assert(numel(r.z)==2);
disp('PASS   large depth, diffusion and film count');
end

function testSourceGrid()
p=LithoLab('defaults'); p.N=17; p.dz=700;
for n=[8 513 514]
    p.Ns=n;
    s=LithoLab('source',p);
    assert(isequal(size(s.weights),[n n]));
    near(s.weights,rot90(s.weights,2),0);
    near(sum(s.weights(:)),1,1e-10);
end
q=p; q.Ns=8; q.sigma_grid=true; q.sigma_i=.4; q.sigma_o=.6;
check=q; check.Ns=41; check.sourceType='circular'; circle=LithoLab('source',check); assert(nnz(circle.weights)==1257);
for kind={'circular','annular'}
    q.sourceType=kind{1}; s=LithoLab('source',q);
    near(s.axis(:),linspace(-.6,.6,8)',1e-12);
    near(sum(s.weights(:)),1,1e-12);
end
q.sourceType='txt'; q.sourceData=ones(3);
s=LithoLab('source',q); near(s.axis(:),[-2/3;0;2/3],1e-12);
p.sourceType='circular'; p.sigma_o=.004;
r=LithoLab('simulate',p);
assert(size(r.source_rays,1)==4 && all(isfinite(r.air(:))));
disp('PASS   odd and even source grids including Ns > 512');
end

function testSharedGrid()
p=LithoLab('defaults'); p.Ns=1; p.sigma_i=0; p.dz=700;
p.maskType='isolatedLine'; p.fullDevelopment=false; p.seconds=0;
for n=[15 65 513 514]
    p.N=n;
    r=LithoLab('simulate',p);
    mid=floor(n/2)+1;
    assert(isequal(size(r.mask),[n n]) && isequal(size(r.air),[n n]));
    assert(isequal(r.x,-fliplr(r.x)) && r.frequency(mid)==0);
    near(r.mask_axis*p.mag,r.x,0);
    v=LithoLab('views',r,'pupil');
    assert(v.coord(v.idx(1))==0);
    if n==65
        q=p; q.maskType='txt'; q.maskData=r.mask;
        fast=LithoLab('simulate',q);
        q.dense=true;
        ref=LithoLab('simulate',q);
        near(r.air,ref.air,1e-12); near(r.bulk,ref.bulk,1e-12);
        near(fast.air,ref.air,1e-12); near(fast.bulk,ref.bulk,1e-12);
    end
end
disp('PASS   odd and even shared grids including N > 512');
end

function testDenseLineMask()
[t,u,g,M]=denseLineMask();
assert(isequal(u,(-9560:80:9560).') && isequal(t,M(:,1)));
assert(isequal(g.t,[ones(20,1);zeros(40,1);ones(20,1)]) && g.span==6400);
assert(isequal(t,repmat(g.t,3,1)));
assert(isequal(denseLineMask(struct('invert',false)),1-t));

p=LithoLab('defaults');
p.Ns=1; p.sourceType='circular'; p.sigma_o=0; p.dz=350;
p.fullDevelopment=false; p.seconds=0; p.imaging='scalar';
p.mag=.25; p.dx=20; p.pitch=6400; p.offsetX=80; p.offsetY=-160;
% Grid size, rotation, line count, CD, dark-field inversion.
for row=[240 0 0 3200 1; 121 90 0 1440 0; 103 31 0 1660 1; ...
         65 0 0 1760 1; 65 20 0 1600 0; 241 0 3 3200 1; 240 90 2 960 0].'
    p.N=row(1); p.rotation=row(2); p.periods=row(3); p.cd=row(4); p.invert=logical(row(5));
    [t,u,g,M]=denseLineMask(p);
    r=LithoLab('simulate',p);
    assert(isequal(M,r.mask) && isequal(u,r.mask_axis(:)));
    if p.rotation==0, assert(isequal(t,M(:,1))); end
    if p.rotation==90, assert(isequal(t,flipud(M(1,:).'))); end
    % Rebuild each transmitted coefficient at the physical grid centers.
    assert(numel(g.t)==r.fft_size);
    orders=real(r.line_orders(:,2));
    coeff=exp(-2i*pi*orders*g.u.'/g.span)*g.t/numel(g.t);
    near(coeff,r.line_orders(:,5),1e-12);
end
disp('PASS   standalone dense-line mask, coordinates and diffraction coefficients');
end

function testLines()
p=LithoLab('defaults');
p.N=64; p.Ns=1; p.sigma_i=0; p.pitch=2560; p.cd=960; p.dz=140;
p.fullDevelopment=false; p.seconds=0;
for angle=[0 90]
    p.rotation=angle;
    if angle==90, p.maskType='isolatedLine'; end
    r=LithoLab('simulate',p);
    q=p; q.maskType='txt'; q.maskData=r.mask; q.dense=true;
    ref=LithoLab('simulate',q);
    near(r.air,ref.air,1e-12); near(r.bulk,ref.bulk,1e-12);
    near(r.mask_spectrum,ref.mask_spectrum,1e-11);
    assert(isequal(r.air,circshift(r.air,[angle==90 angle==0]+0)));
end
p.maskType='denseLines'; p.rotation=31; p.Ns=5;
p.polarization='p'; p.offsetX=70; p.defocus=50;
r=LithoLab('simulate',p);
air=zeros(p.N); bulk=air;
for i=1:size(r.source_rays,1)
    f=LithoLab('fields',r,i,2);
    air=air+sum(abs(f.air).^2,3);
    bulk=bulk+sum(abs(f.bulk).^2,3);
end
near(air*r.air_scale,r.air,1e-12);
near(bulk*r.bulk_scale,r.bulk(:,:,2),1e-12);
disp('PASS   1D lines, 2D reference and oblique field reconstruction');
end

function testFeatures()
p = LithoLab('defaults');
p.N = 48; p.Ns = 7; p.dz = 50;
p.sourceType='circular'; p.sigma_o=.85;
s=LithoLab('source',p);
assert(s.weights(4,4)>0);
near(sum(s.weights(:)),1,1e-13);
p.sourceType='annular';
s=LithoLab('source',p);
assert(s.weights(4,4)==0);
for mode={'x','y','s','p'}
    p.polarization=mode{1};
    s=LithoLab('source',p);
    k=[s.sx*p.wavelength s.sy*p.wavelength];
    near(sum(s.js.^2,2),ones(size(s.sx)),1e-13);
    near(sum([k sqrt(1-sum(k.^2,2))].*s.js,2),zeros(size(s.sx)),1e-13);
    if strcmp(mode{1},'s'), assert(max(abs(s.js(:,3)))<1e-13); end
    if strcmp(mode{1},'p'), near(-s.js(:,3),hypot(k(:,1),k(:,2)),1e-13); end
end
disp('PASS   circular / annular illumination, Jones polarization and transversality');

% The preview does not sample the half-period boundaries at ±1200 nm.
fullGrid=LithoLab('full');
fullGrid.cd=800; fullGrid.length=8000; fullGrid.periods=3;
xm=(-255.5:255.5)*80;
original = (mod(round(abs(xm)*2/1600),2)==0 & abs(xm)<2400).' & abs(xm)<=4000;
assert(isequal(LithoLab('mask',fullGrid),double(original)));
p.maskType='denseLines'; p.periods=3; p.cd=960;
lines=LithoLab('mask',p);
p.maskType='isolatedLine';
one=LithoLab('mask',p);
assert(nnz(lines)==3*nnz(one));
p.maskType='isolatedHole'; p.holeX=900; p.holeY=900;
hole=LithoLab('mask',p);
p.maskType='denseHoles'; p.countX=3;
array=LithoLab('mask',p);
assert(nnz(array)==9*nnz(hole));
p.maskType='custom'; p.rotation=30;
custom=LithoLab('mask',p);
p.invert=true;
near(custom+LithoLab('mask',p),ones(p.N),0);
p.invert=false;

% Test nonseparable amplitudes and the incoherent intensity-weighted sum.
directory=fullfile(fileparts(mfilename('fullpath')),'examples');
p.sourceType='txt'; p.maskType='txt';
p.sourceData=LithoLab('readtxt',fullfile(directory,'source.txt'));
p.maskData=LithoLab('readtxt',fullfile(directory,'mask.txt'));
p.fullDevelopment=false;
r=LithoLab('simulate',p);
near(r.source,p.sourceData/6,1e-13);
q=p; q.waveData=LithoLab('readtxt',fullfile(directory,'wave.txt'));
mapped=LithoLab('simulate',q,r);
[wx,wy]=meshgrid(r.frequency*p.wavelength/p.NA);
inside=abs(r.pupil)>0;
delta=mapped.wavefront-r.wavefront;
near(delta(inside),.02*max(-1,min(1,1.5*wx(inside)))+.04*max(-1,min(1,1.5*wy(inside))),1e-12);
assert(any(r.mask(:)==.6));
mixture=zeros(size(r.bulk));
for j=find(p.sourceData(:)>0).'
    q=p; q.sourceData=zeros(size(p.sourceData)); q.sourceData(j)=1;
    singleRay=LithoLab('simulate',q);
    mixture=mixture+singleRay.bulk*r.source(j);
end
near(r.bulk,mixture,1e-12);
% Recover original complex fields from the saved optical basis.
img=zeros(p.N); resist=img;
for i=1:size(mapped.source_rays,1)
    f=LithoLab('fields',mapped,i,2);
    img=img+mapped.air_scale*sum(abs(f.air).^2,3);
    resist=resist+mapped.bulk_scale*sum(abs(f.bulk).^2,3);
end
near(img,mapped.air,1e-12);
near(resist,mapped.bulk(:,:,2),1e-12);
disp('PASS   six mask choices, weighted TXT source sum and field recovery');

x=[0 .2 .32 1]; y=[0 .4 .21 0]; rho=hypot(x,y);
for k=1:37
    coeff=zeros(37,1); coeff(k)=1;
    w=LithoLab('zernike',x,y,coeff);
    assert(all(isfinite(w)));
    if k==2, near(w,x,1e-13); end
    if k==3, near(w,y,1e-13); end
    if k==4, near(w,2*rho.^2-1,1e-13); end
    if k==5, near(w,x.^2-y.^2,1e-13); end
    if k==6, near(w,2*x.*y,1e-13); end
    if k==37, near(w([1 4]),[1 1],1e-13); end
end
p.zernike(1)=.125;
piston=LithoLab('simulate',p,r);
near(piston.bulk,r.bulk,1e-12);
p.zernike(4)=.1;
aberrated=LithoLab('simulate',p,piston);
assert(max(abs(aberrated.bulk(:)-r.bulk(:)))>1e-5);
disp('PASS   Fringe Z1-Z37, piston invariance and wavefront cache invalidation');
end

function testCutoff(p,ref)
for compiled = [false true]
    if compiled && exist('litho_fmm','file')~=3, continue; end
    p.useMex=compiled; p.fullDevelopment=false; p.seconds=60;
    cut=LithoLab('simulate',p,ref);
    assert(isequal(cut.remaining,ref.remaining));
    assert(all(isinf(cut.arrival(cut.remaining))));
    near(cut.arrival(~cut.remaining),ref.arrival(~ref.remaining),1e-6);
    near(cut.height,ref.height,0);
    fprintf('PASS   %s cutoff %.3f s, %d of %d voxels reached, max height error %.3g nm\n', ...
        cut.solver,cut.timing.development,nnz(~cut.remaining),numel(cut.remaining), ...
        max(abs(cut.height(:)-ref.height(:))));
    v=LithoLab('views',cut,'arrival');
    assert(all(isfinite(v.range)));
    p.seconds=0;
    zero=LithoLab('simulate',p,cut);
    assert(nnz(isfinite(zero.arrival))==p.N^2 && all(all(zero.arrival(:,:,1)==0)));
    near(zero.height,680*ones(p.N),1e-12);
    p.seconds=60;
    later=LithoLab('simulate',p,zero);
    assert(isequal(later.remaining,ref.remaining));
    p.fullDevelopment=true;
    allTime=LithoLab('simulate',p,later);
    near(allTime.arrival,ref.arrival,1e-5);
end
end


function testSection()
p=LithoLab('defaults'); p.N=16; p.dz=175; p.useMex=false;
p.bulk_data=reshape(linspace(0,1.2,64),4,16);
path=LithoLab('exportsettings',p,tempname);
cleanup=onCleanup(@() delete(path)); %#ok<NASGU>
q=LithoLab('importsettings',path);
near(q.bulk_data,p.bulk_data,1e-14);
a=LithoLab('simulate',p);
assert(~isfield(a,'air') && a.bulk_factor==1);
v=LithoLab('views',a,'bulk'); near(v.yz,p.bulk_data,0);
v=LithoLab('views',a,'latent'); near(v.yz,exp(-p.dose*p.C*p.bulk_data),1e-14);
for key={'latent','peb','rate'}
    q=p; q.import_stage=key{1};
    v=LithoLab('views',a,key{1}); q.bulk_data=v.yz;
    c=LithoLab('simulate',q,a);
    assert(~isfield(c,'bulk') && isequal(c.arrival,a.arrival));
    q.dose=q.dose+1; d=LithoLab('simulate',q,c);
    assert(strcmp(d.updateStage,'无需计算'));
end
p.bulk_xz=true; b=LithoLab('simulate',p,a);
v=LithoLab('views',b,'bulk'); near(v.xz,p.bulk_data,0);
near(b.height,a.height.',1e-8);
p.dose=100; c=LithoLab('simulate',p,b); ref=LithoLab('simulate',p);
near(c.height,ref.height,1e-8);
p.bulk_data=[]; d=LithoLab('simulate',p,c); assert(isfield(d,'air'));
disp('PASS   imported resist section, XZ/YZ and optical restart');
end

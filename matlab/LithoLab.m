function out = LithoLab(action, varargin)
% LITHOLAB  Vector lithography workbench. No toolboxes required.
%   LithoLab                           open the GUI
%   p = LithoLab('defaults');          preview preset (lengths in nm)
%   p = LithoLab('full');              All.m sampling
%   r = LithoLab('simulate', p);       volumes indexed as (y,x,z)
%   r2 = LithoLab('simulate', p2, r); reuse unchanged stages
%   v = LithoLab('views', r, 'bulk', [ix iy iz]);
%   f = LithoLab('fields',r,1,2); % one-based source and depth
%   s = LithoLab('source',p); mask = LithoLab('mask',p);
%   a = LithoLab('readtxt','mask.txt');   % numeric data, no code evaluation
%   W = LithoLab('zernike',x,y,p.zernike); % normalized pupil, wave units
%   J = LithoLab('jones', fx, fy, wavelength, n);
%   F = LithoLab('film', 's', theta, films, wavelength);
if nargin == 0, action = 'gui'; end
switch lower(action)
    case 'gui'
        out = workbench();
    case {'defaults','full'}
        out = defaults(strcmpi(action,'full'));
    case 'exportsettings'
        out = exportSettings(varargin{:});
    case 'importsettings'
        out = importSettings(varargin{:});
    case 'updateplan'
        out=updatePlan(varargin{:});
    case 'simulate'
        out = simulate(varargin{:});
    case 'fields'
        out = rayFields(varargin{:});
    case 'exportmat'
        out = exportMat(varargin{:});
    case 'exportzip'
        out = exportZip(varargin{:});
    case 'exporttxt'
        out = exportViews(varargin{:});
    case 'rate'
        out = rateModel(varargin{:});
    case 'fitprofile'
        out=fitProfile(varargin{:});
    case 'views'
        out = makeViews(varargin{:});
    case 'zernike'
        out = Zernike37(varargin{:});
    case 'source'
        out = illumination(varargin{:});
    case 'mask'
        out = makeMask(varargin{:});
    case 'readtxt'
        out = readMatrix(varargin{:});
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
p.import_stage='bulk'; p.bulk_data=[]; p.bulk_xz=false; p.open_frame=true; p.relative_rc=false; p.sigma_grid=false; p.sigma_i = 0.5; p.sigma_o = 0.8; p.defocus = 0; p.waveRotation = 0; p.pol_deg = 0;
p.pitch = 1600; p.length = 0; p.periods = 0;
% n, extinction coefficient, thickness. First/last are half-spaces.
p.films = [1 0 0; 1.72 0.024 700; 1.63 0.31 200; 6.522 2.705 0];
p.m = 2; p.C = 0.008; p.dose = 220; p.bulk_target=0; p.diffusion = 36.2;
p.model = 'ENHANCED NORCH';
p.r_base = 1; p.k_enh = 114.6; p.k_inh = 1/0.036-1; p.inhibition = 2;
p.r_max = 115.6; p.r_min = 0.036; p.threshold = 0.65;
p.exponent = 1.97; p.notch = 20.67; p.S = 201.6; p.seconds = 60;
p.cd_low_pct=5; p.cd_high_pct=15; p.angle_pct=10;
p.fullDevelopment = true;
p.imaging = 'vector';
p.ez_mode = 'A';  % A: SPK, B: SP at all three pupils.
p.waveData = [];
p.zernike = zeros(37,1);
p.sourceType = 'annular'; p.sourceData = []; p.polarization = 'linear';
p.maskType = 'denseLines'; p.cd = 0; p.holeX = 800; p.holeY = 800;
p.pitchX = 1600; p.countX = 0; p.offsetX = 0; p.offsetY = 0; p.rotation = 0;
p.ellipse = false; p.invert = false; p.maskData = [];
p.rectangles = [0 0 3200 800 1; 0 0 800 3200 1];
p.dense = false;  % full-size inverse FFT reference mode
p.useMex = true;  % optional compiled FMM, automatic MATLAB fallback
end

function name=parameterName(key)
    if strcmp(key,'Ns') || numel(key)==1 || strcmp(key,'NA')
        name=key;
    else
        name=lower(regexprep(key,'([a-z])([A-Z])','$1_$2'));
    end
end

function path=exportSettings(p,path)
checkSettings(p);
[~,~,ext]=fileparts(path);
if isempty(ext), path=[char(path) '.json']; else, assert(strcmpi(ext,'.json'),'请选择 JSON 文件'); end
doc.schema='LithoLab/settings/1';
doc.matlab=struct('dense',logical(p.dense),'use_mex',logical(p.useMex));
names=fieldnames(defaults(false));
for j=1:numel(names)
    key=names{j};
    if any(strcmp(key,{'dense','useMex'})), continue; end
    a=p.(key);
    % JSON vectors otherwise lose their matrix shape. For a singleton
    % mask dimension, explicitly encode an array of row arrays.
    if strcmp(key,'maskData') && ~isempty(a) && isvector(a)
        rows=cell(size(a,1),1);
        for i=1:size(a,1), rows{i}=num2cell(a(i,:)); end
        a=rows;
    elseif any(strcmp(key,{'sourceData','waveData'})) && isscalar(a)
        a={{a}};
    elseif strcmp(key,'rectangles') && size(a,1)==1
        a={a};
    end
    doc.parameters.(parameterName(key))=a;
end
writeTable(path,jsonencode(doc),[]);
end

function p=importSettings(path)
json=fileread(path);
doc=jsondecode(json);
assert(isstruct(doc) && isscalar(doc) && isfield(doc,'schema') && ...
    strcmp(doc.schema,'LithoLab/settings/1') && isfield(doc,'parameters') && ...
    isstruct(doc.parameters) && isscalar(doc.parameters),'请选择 LithoLab 参数 JSON 文件');
% Discard the retired field before validating legacy snapshots.
if isfield(doc.parameters,'latent_half_step'), doc.parameters=rmfield(doc.parameters,'latent_half_step'); end
p=defaults(false);
names=fieldnames(p);
for field={'import_stage','bulk_data','bulk_xz','open_frame','relative_rc','bulk_target','sigma_grid','cd_low_pct','cd_high_pct','angle_pct'}
    key=field{1};
    if ~isfield(doc.parameters,key), doc.parameters.(key)=p.(key); end
end
assert(numel(fieldnames(doc.parameters))==numel(names)-2,'参数字段缺失或不兼容');
for j=1:numel(names)
    key=names{j};
    if any(strcmp(key,{'dense','useMex'})), continue; end
    name=parameterName(key);
    assert(isfield(doc.parameters,name),'缺少参数 %s',name);
    p.(key)=doc.parameters.(name);
end
% MATLAB and Octave may collapse singleton dimensions in jsondecode.
% Read the original nested mask rows to retain their exact orientation.
p.maskData=decodeMaskRows(json);
if isfield(doc,'matlab')
    p.dense=doc.matlab.dense; p.useMex=doc.matlab.use_mex;
end
checkSettings(p);
p.zernike=p.zernike(:);
end

function a=decodeMaskRows(json)
% The portable schema uses [] or an array of numeric row arrays. Recover
% the rows from the JSON text instead of guessing from a decoded vector.
start=regexp(json,'"mask_data"\s*:\s*','end');
assert(isscalar(start),'掩膜参数 mask_data 无效');
value=regexp(json(start+1:end),'^\[\s*(?:\[[^\[\]]*\]\s*(?:,\s*\[[^\[\]]*\]\s*)*)?\]', ...
    'match','once');
assert(~isempty(value),'掩膜参数须为二维数值矩阵');
rows=regexp(value(2:end-1),'\[[^\[\]]*\]','match');
if isempty(rows), a=[]; return; end
row=jsondecode(rows{1});
assert(isnumeric(row) && isreal(row) && isvector(row) && ~isempty(row),'掩膜参数须为二维数值矩阵');
a=zeros(numel(rows),numel(row));
a(1,:)=row(:).';
for i=2:numel(rows)
    row=jsondecode(rows{i});
    assert(isnumeric(row) && isreal(row) && isvector(row) && numel(row)==size(a,2),'掩膜参数须为二维数值矩阵');
    a(i,:)=row(:).';
end
end

function checkSettings(p)
validate(p);
for key={'bulk_xz','open_frame','relative_rc','sigma_grid','dense','useMex','fullDevelopment','ellipse','invert'}
    assert(islogical(p.(key{1})) && isscalar(p.(key{1})),'开关参数 %s 无效',key{1});
end
assert(ischar(p.model) && any(strcmp(p.model,{'MACK','NORCH','ENHANCED MACK','ENHANCED NORCH'})) && ...
    ischar(p.polarization) && any(strcmp(p.polarization,{'x','y','s','p','linear','unpolarized'})) && ...
    ischar(p.sourceType) && any(strcmp(p.sourceType,{'circular','annular','txt'})) && ...
    ischar(p.maskType) && any(strcmp(p.maskType,{'denseLines','isolatedLine','isolatedHole','denseHoles','custom','txt'})), ...
    '未知光源、偏振、掩膜或显影模型');
assert(isnumeric(p.zernike) && isvector(p.zernike) && numel(p.zernike)==37 && all(isfinite(p.zernike(:))),'需要 37 项像差系数');
for key={'sourceData','waveData'}
    a=p.(key{1});
    assert(isnumeric(a) && ismatrix(a) && size(a,1)==size(a,2) && all(isfinite(a(:))),'%s 须为有限方阵',key{1});
end
assert(isempty(p.sourceData) || (min(p.sourceData(:))>=0 && max(p.sourceData(:))>0),'无效光源权重');
assert(isnumeric(p.maskData) && isreal(p.maskData) && ismatrix(p.maskData) && ...
    all(isfinite(p.maskData(:))) && all(p.maskData(:)>=0 & p.maskData(:)<=1),'掩膜须为 0–1 的有限实数矩阵');
assert(~strcmp(p.sourceType,'txt') || ~isempty(p.sourceData),'缺少光源矩阵');
assert(~strcmp(p.maskType,'txt') || ~isempty(p.maskData),'缺少掩膜矩阵');
assert(isnumeric(p.rectangles) && ismatrix(p.rectangles) && all(isfinite(p.rectangles(:))) && ...
    (size(p.rectangles,2)==5 || (isempty(p.rectangles) && ~strcmp(p.maskType,'custom'))),'自定义矩形需要五列');
end

function validate(p)
assert(any(strcmp(p.imaging,{'vector','scalar'})),'请选择矢量或 Abbe 标量');
assert(any(strcmp(p.ez_mode,{'A','B'})),'三处变迹模型 版本须为 A 或 B');
assert(p.r_base>0 && p.k_enh>=0 && p.k_inh>=0 && p.inhibition>0 && ...
    (~strcmp(p.model,'MACK') || p.exponent>1),'检查显影参数，MACK 指数须大于 1');
names = fieldnames(defaults(false));
for j = 1:numel(names)
    key = names{j};
    if any(strcmp(key,{'imaging','ez_mode','model','films','zernike','waveData','sourceType','sourceData','polarization', ...
            'maskType','rectangles','maskData','bulk_data','import_stage'})), continue; end
    a = p.(key);
    assert((isnumeric(a) || islogical(a)) && isreal(a) && isscalar(a) && isfinite(a), ...
        '参数 %s 必须是有限实数', key);
end
assert(p.N>=1 && fix(p.N)==p.N, '掩膜与晶圆共用的网格点数 N 须为正整数');
assert(p.Ns>=1 && fix(p.Ns)==p.Ns, '光源网格 Ns 须为正整数');
assert(p.periods >= 0 && p.length>=0 && fix(p.periods)==p.periods, '线长和周期数须非负，周期数须为整数');
assert(min([p.dx p.dz p.mag p.pitch p.wavelength p.S p.r_min p.exponent])>0, ...
    '采样、波长、倍率、掩模尺寸及速率参数须为正');
assert(min([p.bulk_target p.dose p.C p.seconds p.diffusion p.r_max])>=0 && ...
    p.notch>1 && p.threshold>0 && p.threshold<1,'请检查曝光、烘烤及显影参数');

assert(p.cd_low_pct>=0 && p.cd_low_pct<p.cd_high_pct && p.cd_high_pct<=100 && ...
    p.angle_pct>=0 && p.angle_pct<=100,'CD 高度下限须小于上限，测量高度须在 0–100% 之间');
checkFilms(p.films);
assert(p.m==fix(p.m) && p.m>1 && p.m<size(p.films,1),'胶层序号须为中间层编号');
assert(any(strcmp(p.import_stage,{'bulk','latent','peb','rate'})),'未知导入阶段');
if ~isempty(p.bulk_data)
    a=p.bulk_data;
    checkInput(a,p.import_stage);
    assert(isnumeric(a) && isreal(a) && ismatrix(a) && min(size(a))>=2 && ...
        all(isfinite(a(:))) && min(a(:))>=0,'输入至少 2×2，数值须为非负有限实数');
    d=p.films(p.m,3);
    assert(size(a,2)==p.N && abs(size(a,1)*p.dz-d)<=1e-8*d,'请检查截面列数 N 和行数 × dz 是否对应胶厚');
    assert(p.bulk_target==0,'导入数据时请将目标峰值设为 0');
end
assert(p.NA>0 && p.NA<min(p.films(1,1),1/p.mag),'NA 超出传播范围');
assert(4*p.dx*p.NA < p.wavelength, '防止强度混叠需要 dx < 波长/(4 NA)');
end

function checkInput(a,stage)
if any(strcmp(stage,{'latent','peb'}))
    assert(max(a(:))<=1,'潜像和 PEB 浓度须在 [0,1]');
elseif strcmp(stage,'rate')
    assert(min(a(:))>0,'显影速率须大于 0 nm/s');
end
end

function checkFilms(f)
assert(isnumeric(f) && isreal(f) && size(f,2)==3 && size(f,1)>=2 && ...
    all(isfinite(f(:))) && all(f(:,1)>0) && all(f(:,2)>=0) && ...
    f(1,2)==0 && all(f(2:end-1,3)>0), '膜系需为 [n>0, k≥0, d]，入射介质无损，内层厚度为正');
end

function keys=sourceKeys(p)
keys={'sourceType','NA','wavelength','mag','imaging'};
if strcmp(p.sourceType,'txt'), keys{end+1}='sourceData'; else, keys=[keys {'Ns','sigma_o','sigma_grid'}]; end
if strcmp(p.sourceType,'annular'), keys{end+1}='sigma_i'; end
if strcmp(p.imaging,'vector')
    keys=[keys {'ez_mode','polarization'}];
    if strcmp(p.polarization,'linear'), keys{end+1}='pol_deg'; end
end
end

function keys=maskKeys(p)
keys={'N','dx','mag','maskType','invert'};
if strcmp(p.maskType,'txt'), keys{end+1}='maskData'; return; end
keys=[keys {'offsetX','offsetY','rotation'}];
switch p.maskType
    case 'denseLines', keys=[keys {'cd','length','pitch','periods'}];
    case 'isolatedLine', keys=[keys {'cd','length','pitch'}];
    case 'denseHoles', keys=[keys {'holeX','holeY','ellipse','pitch','pitchX','countX','periods'}];
    case 'isolatedHole', keys=[keys {'holeX','holeY','ellipse'}];
    case 'custom', keys{end+1}='rectangles';
end
end

function keys=objectiveKeys(p)
keys={'wavelength','NA','mag','imaging','zernike','waveData','defocus','waveRotation'};
if strcmp(p.imaging,'vector'), keys{end+1}='ez_mode'; end
end

function plan=updatePlan(old,p)
% A changed input invalidates the current module and its descendants only.
changed=@(keys) isempty(old) || any(cellfun(@(k) ~isfield(old,k) || ~isequal(old.(k),p.(k)),keys));
plan.source=changed(sourceKeys(p)) || changed({'relative_rc'}) || ...
    (p.relative_rc && old.films(1,1)~=p.films(1,1));
plan.mask=changed(maskKeys(p));
plan.objective=changed(objectiveKeys(p)) || old.films(1,1)~=p.films(1,1);
depth=changed({'dz'}) || old.films(old.m,3)~=p.films(p.m,3);
plan.films=changed({'films','m','NA','N','dx','wavelength','imaging'});
plan.air=plan.source || plan.mask || plan.objective || depth || changed({'dense','open_frame'});
plan.bulk=plan.air || plan.films || changed({'bulk_target'});
if ~isempty(p.bulk_data)
    plan.source=false; plan.mask=false; plan.objective=false; plan.films=false; plan.air=false;
    plan.bulk=changed({'import_stage','bulk_data','bulk_xz','N','dx','dz','m'}) || old.films(old.m,3)~=p.films(p.m,3);
elseif ~isempty(old) && isfield(old,'bulk_data') && ~isempty(old.bulk_data)
    plan=updatePlan([],p); return
end

keys={'model','exponent'};
if strcmp(p.model,'ENHANCED MACK')
    keys=[keys {'r_base','k_enh','k_inh','inhibition'}];
else
    keys=[keys {'r_min','r_max','threshold'}];
    if ~strcmp(p.model,'MACK'), keys{end+1}='notch'; end
    if strcmp(p.model,'ENHANCED NORCH'), keys{end+1}='S'; end
end
chain={'bulk','latent','peb','rate'};
deps={{'dose','C'},{'diffusion'},keys};
first=1;
if ~isempty(p.bulk_data)
    first=find(strcmp(chain,p.import_stage),1);
    plan.(chain{first})=plan.bulk;
    for j=1:first-1, plan.(chain{j})=false; end
end
for j=first+1:numel(chain)
    plan.(chain{j})=plan.(chain{j-1}) || changed(deps{j-1});
end
plan.arrival=plan.rate || changed({'fullDevelopment','useMex'}) || (~p.fullDevelopment && changed({'seconds'}));
plan.height=plan.arrival || changed({'seconds'});
plan.profile=plan.height || changed({'cd_low_pct','cd_high_pct','angle_pct'});
end

function r = simulate(p, previous, progress)
if ~isfield(p,'bulk_target'), p.bulk_target=0; end
if ~isfield(p,'imaging'), p.imaging='vector'; end
if ~isfield(p,'ez_mode'), p.ez_mode='A'; end
if nargin<2, previous = []; end
if nargin<3, progress = @(text,percent) []; end
start = tic;
validate(p);
% Keep the cache explicit, so independent simulations do not share state.
old = [];
if ~isempty(previous) && isfield(previous,'z') && ~isfield(previous,'arrival_edges')
    old = previous.params;
    if ~isfield(old,'imaging'), old.imaging='vector'; end
    if ~isfield(old,'ez_mode'), old.ez_mode='A'; end
end
plan=updatePlan(old,p);
limit=Inf;
if ~p.fullDevelopment, limit=p.seconds; end
if ~isfield(previous,'timeLimit') || previous.timeLimit~=limit
    plan.arrival=true; plan.height=true; plan.profile=true;
end
if ~plan.height
    r=previous; r.params=p; r.elapsed=toc(start);
    r.timing=struct('optics',0,'development',0,'total',r.elapsed);
    if plan.profile, r.updateStage='轮廓测量'; else, r.updateStage='无需计算'; end
    return
end
first=find([plan.bulk plan.latent plan.peb plan.rate plan.arrival plan.height],1);
rescale=isempty(p.bulk_data) && plan.bulk && ~plan.air && ~plan.films && isfield(previous,'raw_bulk_peak');
inputStage='';
if ~isempty(p.bulk_data), inputStage=p.import_stage; end
if ~isempty(inputStage) && plan.(inputStage)
    a=p.bulk_data; nz=size(a,1);
    r.x=((1:p.N)-(p.N+1)/2)*p.dx; r.y=r.x;
    r.z=((1:nz)-0.5)*(p.films(p.m,3)/nz);
    v=permute(a,[2 3 1]);
    if p.bulk_xz, v=permute(v,[2 1 3]); end
    r.(inputStage)=v;
elseif ~plan.bulk || rescale
    r = previous;
else
    reuseAir=~plan.air;
    r = imageFields(p,progress,previous,plan);
end
if plan.bulk
    if ~rescale
        r.raw_bulk_peak=max(r.bulk(:));
        r.bulk_factor=1;
    end
    factor=1;
    if p.bulk_target>0
        assert(r.raw_bulk_peak>0 && isfinite(p.bulk_target/r.raw_bulk_peak),'胶内峰值无法归一化，请检查光强或关闭目标峰值');
        factor=p.bulk_target/r.raw_bulk_peak;
    end
    ratio=factor/r.bulk_factor;
    if ratio~=1, r.bulk=r.bulk.*ratio; r.bulk_scale=r.bulk_scale*ratio; end
    r.bulk_factor=factor;
end
opticsTime = toc(start);
if plan.latent && ~strcmp(inputStage,'latent')
    progress('曝光潜像',0.70);
    r.latent=exp(-p.C*p.dose*r.bulk);
end
dz=r.z(2)-r.z(1);
if plan.peb && ~strcmp(inputStage,'peb')
    progress('曝光后烘烤',0.73);
    r.peb = diffuse(r.latent, p.diffusion./[p.dx p.dx dz]);
end
beforeDevelop = toc(start);
if plan.rate && ~strcmp(inputStage,'rate')
    r.rate = rateModel(r.peb,p);
    assert(all(isfinite(r.rate(:))) && min(r.rate(:))>0,'显影速率必须为正且有限');
end
computeTime=plan.arrival;
if computeTime
    spacing = [p.dx p.dx dz];
    % Identical speed profiles and the planar seed give identical arrivals.
    % There is no earlier upwind neighbor along a constant axis.
    speed=r.rate;
    for dim=1:2
        if dim==1, section=speed(1,:,:); else, section=speed(:,1,:); end
        if all(all(speed(:,:,2)==section(:,:,2))) && all(reshape(speed==section,[],1))
            speed=section;
        end
    end
    if p.useMex && exist('litho_fmm','file')==3
        progress('快速行进法 MEX',0.78);
        if isfinite(limit)
            r.arrival = litho_fmm(speed,spacing,limit);
        else
            r.arrival = litho_fmm(speed,spacing);
        end
        r.solver = 'FMM MEX';
    else
        r.arrival = develop(speed,spacing,progress,limit);
        r.solver = 'MATLAB grouped marching';
    end
end
r.timeLimit = limit;
if plan.height
    progress('显影轮廓',0.98);
    r.remaining = r.arrival>p.seconds;
    r.height = sum(r.remaining,3)*dz;
    if isfinite(limit), r.arrival(r.remaining) = Inf; end
    if computeTime && ~isequal(size(r.arrival),size(r.rate))
        copies=size(r.rate)./size(r.arrival);
        r.arrival=repmat(r.arrival,copies);
        r.remaining=repmat(r.remaining,copies);
        r.height=repmat(r.height,copies(1:2));
    end
end
if ~isempty(p.bulk_data)
    r.height=repmat(r.height,p.N./size(r.height));
end
stagesUpdated={'成像','曝光','烘烤','显影速率','到达时间','胶厚'};
r.updateStage=stagesUpdated{first};
if first==1 && ~plan.air, r.updateStage='胶内光强'; end
r.params = p;
r.timing = struct('optics',opticsTime,'development',toc(start)-beforeDevelop,'total',toc(start));
r.elapsed=r.timing.total;
progress('完成',1);
end

function [J,c] = Jones_Polar_ex(fx,fy,lambda,n,mode)
if nargin<5, mode='A'; end
assert(any(strcmp(mode,{'A','B'})),'三处变迹模型须为 A 或 B');
% B stores the two SP columns in a 3x3 array. Its transpose maps XYZ to SP.
u = lambda*fx(:)/n; v = lambda*fy(:)/n;
s2 = u.^2+v.^2;
assert(all(s2<=1+1e-12),'Jones 旋转仅适用于传播波');
c = sqrt(max(0,1-s2));
b = 1./(1+c);  % (1-cos theta)/sin^2 theta including the optical axis
uv = -u.*v.*b;
if strcmp(mode,'A'), k=[u v c]; else, k=zeros(numel(u),3); end
J = permute(reshape([1-u.^2.*b uv -u uv 1-v.^2.*b -v k],[],3,3),[2 3 1]);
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
f.interface_r=rij; f.interface_t=tij;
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

function [wave,modes] = Zernike37(x,y,coeff)
% Fringe Z1..Z37. Coordinates are normalized pupil x,y, coefficients in waves.
% Positive azimuthal index = cosine, negative = sine. No RMS normalization.
assert(isnumeric(coeff) && isreal(coeff) && isvector(coeff) && ...
    numel(coeff)==37 && all(isfinite(coeff(:))),'需要 37 个有限实数像差系数');
modes = zeros(37,2);
j=1;
for band=0:5
    for m=band:-1:1
        modes(j:j+1,:) = [2*band-m m;2*band-m -m];
        j = j+2;
    end
    modes(j,:) = [2*band 0]; j=j+1;
end
modes(37,:) = [12 0];
rho = hypot(x,y); phi = atan2(y,x);
wave = zeros(size(rho));
for j=find(coeff(:)~=0).'
    n = modes(j,1); m = abs(modes(j,2));
    radial = zeros(size(rho));
    for k=0:(n-m)/2
        c = (-1)^k*factorial(n-k)/(factorial(k)*factorial((n+m)/2-k)*factorial((n-m)/2-k));
        radial = radial+c*rho.^(n-2*k);
    end
    if modes(j,2)<0, az = sin(m*phi); else, az = cos(m*phi); end
    wave = wave+coeff(j)*radial.*az;
end
wave(rho>1+1e-12)=0;
end

function data = readMatrix(file)
% No expression evaluation. Spaces, tabs, commas and semicolons delimit numbers.
fid = fopen(file,'rt');
assert(fid>=0,'无法打开 TXT 文件');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
rows = {};
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    if ~isempty(line) && double(line(1))==65279, line=line(2:end); end
    line = strtrim(regexprep(line,'[#%].*$',''));
    if isempty(line), continue; end
    tokens = regexp(line,'[,;\s]+','split');
    val = str2double(tokens);
    assert(isreal(val) && all(isfinite(val)) && (isempty(rows) || numel(rows{1})==numel(val)), ...
        'TXT 需为等列宽的有限实数矩阵，行内请用空格、逗号或制表符分隔');
    rows{end+1,1} = val; %#ok<AGROW>
end
assert(~isempty(rows),'TXT 中没有数据');
data = vertcat(rows{:});
end

function out = illumination(p)
if strcmp(p.sourceType,'txt')
    weights = p.sourceData;
    assert(isnumeric(weights) && isreal(weights) && ismatrix(weights) && ...
        ~isempty(weights) && size(weights,1)==size(weights,2) && ...
        all(isfinite(weights(:))) && all(weights(:)>=0),'光源 TXT 需为非负、有限的方阵');
    ns = size(weights,1);
else
    ns=p.Ns;
    assert(isfinite(ns) && ns>=1 && fix(ns)==ns,'光源网格 Ns 须为正整数');
end
if strcmp(p.sourceType,'txt')
    s=2*cellCenters(ns)/ns;
else
    extent=1;
    if isfield(p,'sigma_grid') && p.sigma_grid, extent=p.sigma_o; end
    if ns==1 || extent==0, s=0; else, s=linspace(-extent,extent,ns); end
end
[sx,sy] = meshgrid(s);
rho = hypot(sx,sy);
switch p.sourceType
    case {'circular','annular'}
        inner=0;
        if strcmp(p.sourceType,'annular'), inner=p.sigma_i; end
        assert(0<=inner && inner<=p.sigma_o && p.sigma_o<=1,'需要 0 ≤ 内环 ≤ 外环 ≤ 1');
        weights = double(rho>=inner-1e-12 & rho<=p.sigma_o+1e-12);
    case 'txt'
        weights(rho>1+1e-12) = 0;
    otherwise
        error('未知光源类型');
end
active = weights>0;
assert(any(active(:)),'单位圆内没有光源点，请检查权重或采样');
weights=weights/max(weights(:));
weights=weights/sum(weights(:));
active=weights>0;
ux = sx(active); uy = sy(active);
scale = p.mag*p.NA/p.wavelength;
out.sx = ux*scale; out.sy = uy*scale;
if strcmp(p.imaging,'scalar')
    out.weights=weights; out.axis=s;
    out.jones=repmat(eye(2),1,1,numel(ux));
    out.jones_ill=repmat(eye(3),1,1,numel(ux));
    out.js=repmat([1 0 0],numel(ux),1);
    out.jx=zeros(ns); out.jy=zeros(ns); out.jz=zeros(ns);
    return
end
phi=atan2(uy,ux); phi(ux==0 & uy==0)=0;
switch lower(p.polarization)
    case 'x', angle = zeros(size(phi));
    case 'y', angle = (pi/2)*ones(size(phi));
    case 's', angle = phi+pi/2;
    case 'p', angle = phi;
    case 'unpolarized'
        % Adjacent incoherent X/Y modes at each physical source point.
        angle=repmat([0;pi/2],numel(phi),1);
        out.sx=repelem(out.sx,2,1); out.sy=repelem(out.sy,2,1);
    case 'linear', angle = (p.pol_deg*pi/180)*ones(size(phi));
    otherwise, error('请选择 X、Y、S、P 或自定义线偏振');
end
% Apply a per-ray 2x2 Jones rotation to [1;0], then Ill_ex to tilt into 3D.
ca=cos(angle); sa=sin(angle);
out.jones = permute(reshape([ca sa -sa ca],[],2,2),[2 3 1]);
jones = [reshape(out.jones(:,1,:),2,[]).' zeros(size(angle))];
out.jones_ill=Jones_Polar_ex(out.sx,out.sy,p.wavelength,1,p.ez_mode);
out.js = rotateRays(out.jones_ill,jones,false);
out.weights = weights; out.axis = s;
components=out.js;
if strcmpi(p.polarization,'unpolarized')
    components=sqrt((abs(out.js(1:2:end,:)).^2+abs(out.js(2:2:end,:)).^2)/2);
end
out.jx = toGrid(active,components(:,1)); out.jy = toGrid(active,components(:,2));
out.jz = toGrid(active,components(:,3));
end

function k = centeredBins(n)
% Match fftshift for either parity, with zero at floor(n/2)+1.
k=(0:n-1)-floor(n/2);
end

function x=cellCenters(n)
x=(0:n-1)-(n-1)/2;
end

function [mask,coord] = makeMask(p)
assert(p.N>=1 && isfinite(p.N) && fix(p.N)==p.N && p.dx>0 && p.mag>0,'请检查 N、dx 和倍率');
coord = cellCenters(p.N)*p.dx/p.mag;
[X,Y] = meshgrid(coord-p.offsetX,coord-p.offsetY);
x = cosd(p.rotation)*X+sind(p.rotation)*Y;
y = -sind(p.rotation)*X+cosd(p.rotation)*Y;
switch p.maskType
    case {'denseLines','isolatedLine'}
        mask = double(lineProfile(p,y) & (p.length==0 | abs(x)<=p.length/2));
    case {'denseHoles','isolatedHole'}
        assert(p.holeX>0 && p.holeY>0,'孔径须为正');
        if strcmp(p.maskType,'denseHoles')
            assert(p.holeX<=p.pitchX && p.holeY<=p.pitch,'孔径不能大于周期');
            x=latticeDistance(x,p.pitchX,p.countX);
            y=latticeDistance(y,p.pitch,p.periods);
        end
        mask=holeProfile(p,x,y);
    case 'custom'
        a = p.rectangles;
        assert(isnumeric(a) && isreal(a) && ~isempty(a) && size(a,2)==5 && ...
            all(isfinite(a(:))) && all(a(:,3)>0 & a(:,4)>0 & a(:,5)>=0 & a(:,5)<=1), ...
            '自定义图元需为 [中心X 中心Y 宽 高 振幅0至1]');
        mask = zeros(p.N);
        for j=1:size(a,1)
            inside = abs(x-a(j,1))<a(j,3)/2 & abs(y-a(j,2))<a(j,4)/2;
            mask(inside) = a(j,5);
        end
    case 'txt'
        a=p.maskData;
        assert(isnumeric(a) && isreal(a) && ismatrix(a) && ~isempty(a) && ...
            all(isfinite(a(:))) && all(a(:)>=0 & a(:)<=1),'掩膜 TXT 需为 0 到 1 的振幅矩阵');
        % Pixel centers, nearest neighbor, with each dimension covering the field.
        col = floor(((0:p.N-1)+.5)*size(a,2)/p.N)+1;
        row = floor(((0:p.N-1)+.5)*size(a,1)/p.N)+1;
        mask = a(row,col);
    otherwise
        error('未知掩膜类型');
end
if p.invert, mask=1-mask; end
end

function local = latticeDistance(pos,pitch,count)
assert(pitch>0 && count>=0 && fix(count)==count,'周期须为正，重复数须为非负整数');
if count==0, local=mod(pos+pitch/2,pitch)-pitch/2; return; end
index = round(pos/pitch+(count-1)/2);
index = min(count-1,max(0,index));
local = pos-(index-(count-1)/2)*pitch;
end

function lines=lineProfile(p,y)
if p.cd==0, p.cd=p.pitch/2; end  % original 50% duty cycle
assert(p.cd>0 && p.length>=0,'检查线宽和线长');
if strcmp(p.maskType,'denseLines')
    assert(p.cd<=p.pitch,'线宽不能大于周期');
    if p.periods==0
        local=mod(y+p.pitch/2,p.pitch)-p.pitch/2;
        lines=local>=-p.cd/2 & local<p.cd/2;
    elseif mod(p.periods,2)==1 && p.cd==p.pitch/2
        % Match All.m half-period ties, including the inner edge of
        % the two outer lines on the 80 nm mask grid.
        lines = mod(round(abs(y)*2/p.pitch),2)==0 & abs(y)<p.pitch*p.periods/2;
    else
        local = latticeDistance(y,p.pitch,p.periods);
        lines = local>=-p.cd/2 & local<p.cd/2;
    end
else
    lines = abs(y)<p.cd/2;
end
end

function [obj,img,pupil,zernike,imported,defocus,apodization]=objective(p,fx,fy)
w=p.wavelength; n0=p.films(1,1);
if strcmp(p.imaging,'scalar')
    obj=repmat(eye(3),1,1,numel(fx)); img=obj;
    ci=sqrt(max(0,1-(w*hypot(fx,fy)/n0).^2));
    co=sqrt(max(0,1-(w*p.mag*hypot(fx,fy)).^2));
else
    [obj,co] = Jones_Polar_ex(fx*p.mag,fy*p.mag,w,1,p.ez_mode);
    [img,ci] = Jones_Polar_ex(fx,fy,w,n0,p.ez_mode);
end
apodization=sqrt(co./ci);
% Rotate the combined wavefront by inverse-mapping pupil coordinates.
ca=cosd(p.waveRotation); sa=sind(p.waveRotation);
u=(ca*fx+sa*fy)*w/p.NA; v=(-sa*fx+ca*fy)*w/p.NA;
zernike = Zernike37(u,v,p.zernike);
imported=zeros(size(zernike));
if ~isempty(p.waveData)
    a=p.waveData;
    assert(isnumeric(a) && isreal(a) && ismatrix(a) && size(a,1)==size(a,2) && ...
        all(isfinite(a(:))),'像差 TXT 需为有限实数方阵，单位 waves');
    if isscalar(a)
        imported(:)=a;
    else
        axisP=2*cellCenters(size(a,1))/size(a,1);
        u=max(axisP(1),min(axisP(end),u)); v=max(axisP(1),min(axisP(end),v));
        imported=reshape(interp2(axisP,axisP,a,u,v,'linear'),[],1);
    end
end
wave=zernike+imported;
defocus=n0*p.defocus*(1-ci)/w;
pupil = apodization.*exp(2i*pi*(defocus+wave));
end

function [obj,img,pupil,fs,fp,zernike,imported,defocus,apodization]=opticalBasis(p,fx,fy)
[obj,img,pupil,zernike,imported,defocus,apodization]=objective(p,fx,fy);
[fs,fp]=filmBasis(p,fx,fy);
end

function [fs,fp]=filmBasis(p,fx,fy)
w=p.wavelength; n0=p.films(1,1);
angle = asin(w*hypot(fx,fy)/n0);
% Scalar boundary conditions give the TE response. fp only preserves the export layout.
fs = E_trans_coeff_eff('s',angle,p.films,w);
if strcmp(p.imaging,'scalar'), fp=fs; else, fp=E_trans_coeff_eff('p',angle,p.films,w); end
end

function mask=holeProfile(p,x,y)
if p.ellipse
    mask = double((2*x/p.holeX).^2+(2*y/p.holeY).^2<=1);
else
    mask = double(abs(x)<p.holeX/2 & abs(y)<p.holeY/2);
end
end

function phase=focusSweep(p,fx,fy,z)
ci=sqrt(max(0,1-((p.wavelength*fx/p.films(1,1)).^2+(p.wavelength*fy/p.films(1,1)).^2)));
phase=exp((2i*pi*p.films(1,1)/p.wavelength)*(1-ci)*z);
end

function r = orderImage(p,r,progress,uniform,reuseAir)
% The source shifts every order in both pupil coordinates.
normal=[-sind(p.rotation),cosd(p.rotation)];
dx=p.dx/p.mag;
holes=~uniform && strcmp(p.maskType,'denseHoles');
if uniform
    % A uniform raster has only the zero order, even for off-grid illumination.
    normal=[0 1]; L=1; ny=1; nx=1;
    profile=r.mask(1); delta=[0 0]; orders=0; bins=1;
elseif holes
    tangent=[normal(2),-normal(1)];
    ny=max(4,2*ceil(p.pitch/(2*dx)-1e-12));
    nx=max(4,2*ceil(p.pitchX/(2*dx)-1e-12));
    [kx,ky]=meshgrid(-nx/2:nx/2-1,-ny/2:ny/2-1);
    offset=[p.offsetX;p.offsetY];
    x=latticeDistance((kx+.5)*p.pitchX/nx-tangent*offset,p.pitchX,0);
    y=latticeDistance((ky+.5)*p.pitch/ny-normal*offset,p.pitch,0);
    profile=holeProfile(p,x,y);
    delta=kx(:)*tangent/p.pitchX+ky(:)*normal/p.pitch;
    orders=(ky(:)+ny/2)*nx+kx(:)+nx/2;
    bins=1+mod(ky(:),ny)+ny*mod(kx(:),nx);
    r.cell_shape=[ny nx];
    L=nx*ny;
else
    span=p.N*dx; L=p.N;
    if strcmp(p.maskType,'denseLines') && p.periods==0 && p.pitch<=span
        span=p.pitch;
        L=max(4,2*ceil(span/(2*dx)-1e-12));
    elseif all(normal)
        span=2*span; L=2*L;
    end
    orders=centeredBins(L).';
    profile=double(lineProfile(p,cellCenters(L).'*span/L-normal*[p.offsetX;p.offsetY]));
    ny=L; nx=1;
    delta=orders*normal/span;
    bins=1+mod(orders,L);
end
if ~uniform && p.invert, profile=1-profile; end
if holes, coeff=fft2(ifftshift(profile))/L; else, coeff=fft(ifftshift(profile))/L; end
coeff=coeff(:);
% Correct the half-sample origin of even spatial grids in the Fourier series.
if holes
    coeff(bins)=coeff(bins).*exp(-1i*pi*(kx(:)/nx+ky(:)/ny));
elseif mod(L,2)==0
    coeff(bins)=coeff(bins).*exp(-1i*pi*orders/L);
end
m=p.m; nz=numel(r.z);
planes=nz*(2-reuseAir)+~reuseAir; total=zeros(L,planes);
nr=size(r.source_rays,1);
records=cell(nr,1);
for i=1:nr
    ray=r.source_rays(i,:);
    f=(ray(1:2)+delta)/p.mag;
    keep=hypot(f(:,1),f(:,2))<=p.NA/p.wavelength*(1+1e-13);
    k=orders(keep); idx=bins(keep);
    fx=f(keep,1); fy=f(keep,2);
    [obj,img,pupil,fs,fp]=opticalBasis(p,fx,fy);
    film=[fs.theta(:,m),fs.kz(:,m),fs.t(:,m),fp.t(:,m),fs.r(:,m),fp.r(:,m)];
    amplitude=pupil.*coeff(idx)*sqrt(ray(3));
    if strcmp(p.imaging,'scalar')
        air=[amplitude zeros(numel(idx),2)];
        sp=air(:,1:2);
        es=filmTransfer(film(:,1),film(:,2),film(:,3),film(:,4),film(:,5),film(:,6),r.z,p.films(m,3));
        if reuseAir, fields=amplitude.*es; else, fields=amplitude.*[ones(size(fx)) focusSweep(p,fx,fy,r.z) es]; end
    else
        field=rotateRays(obj,ray(4:6),true).*amplitude;
        air=rotateRays(img,field,false);
        phi=atan2(fy,fx); sn=sin(phi); c=cos(phi);
        sp=[-sn.*field(:,1)+c.*field(:,2), -c.*field(:,1)-sn.*field(:,2)];
        bulk=lineBulk(phi,sp,film,r.z,p.films(m,3));
        fields=reshape(bulk,[],nz,3);
        if ~reuseAir
            sweep=reshape(air,[],1,3).*focusSweep(p,fx,fy,r.z);
            fields=cat(2,reshape(air,[],1,3),sweep,fields);
        end
    end
    channels=size(fields,3);
    batch=max(1,floor(500000/L));
    for start=1:batch:planes
        b=start:min(planes,start+batch-1);
        freq=complex(zeros(L,channels*numel(b)));
        freq(idx,:)=reshape(fields(:,b,:),numel(idx),[]);
        if holes
            freq=reshape(ifft2(reshape(freq,ny,nx,[])),L,[]);
        else
            freq=ifft(freq,[],1);
        end
        total(:,b)=total(:,b)+sum(reshape(abs(freq*L).^2,L,numel(b),channels),3);
    end
    records{i}=[i*ones(size(k)),k,fx,fy,coeff(idx),air,sp,film];
    if mod(i,10)==0 || i==nr
        progress(sprintf('衍射级次 %d / %d',i,nr),.68*i/nr);
    end
end
% Evaluate the Fourier series at wafer coordinates, including rotated cells.
if holes
    modes=reshape(fft2(reshape(total,ny,nx,[])),L,[])/L;
    r.hole_orders=vertcat(records{:});
else
    modes=fft(total,[],1)/L;
    if uniform, r.uniform_orders=vertcat(records{:}); else, r.line_orders=vertcat(records{:}); end
end
active=hypot(delta(:,1),delta(:,2))<=2*p.NA*p.mag/p.wavelength+1e-12;
modes=modes(bins(active),:);
phase=2i*pi*r.mask_axis(:);
if ~holes && ~all(normal)
    values=real(exp(phase*sum(delta(active,:),2).')*modes);
    out=repmat(reshape(values,p.N,1,[]),1,p.N,1);
    if normal(1), out=permute(out,[2 1 3]); end
else
    ex=exp(phase*delta(active,1).'); ey=exp(phase*delta(active,2).');
    out=zeros(p.N,p.N,planes);
    for h=1:planes
        out(:,:,h)=real((ey.*modes(:,h).')*ex.');
    end
end
r.fft_size=max(nx,ny);
if ~reuseAir
    r.air=r.air_scale*max(out(:,:,1),0);
    r.air3d=r.air_scale*max(out(:,:,2:nz+1),0);
end
r.bulk=r.bulk_scale*max(out(:,:,end-nz+1:end),0);
end

function bulk=lineBulk(phi,sp,f,z,d)
[es,er,ez]=filmTransfer(f(:,1),f(:,2),f(:,3),f(:,4),f(:,5),f(:,6),z,d);
s=es.*sp(:,1);
if isempty(phi), bulk=[s zeros(size(s)) zeros(size(s))]; return; end
radial=er.*sp(:,2);
bulk=[-sin(phi).*s+cos(phi).*radial cos(phi).*s+sin(phi).*radial ez.*sp(:,2)];
end

function fields=orderFields(r,fields)
if isfield(r,'uniform_orders'), orders=r.uniform_orders;
elseif isfield(r,'hole_orders'), orders=r.hole_orders;
else, orders=r.line_orders; end
rows=orders(real(orders(:,1))==fields.source_index,:);
f=real(rows(:,3:4));
fields.frequencies=f;
fields.spectrum=rows(:,5); fields.sp=rows(:,9:10);
phi=atan2(f(:,2),f(:,1));
if isfield(r.params,'imaging') && strcmp(r.params.imaging,'scalar'), phi=[]; end
bulk=lineBulk(phi,fields.sp,rows(:,11:16),fields.z_nm,r.params.films(r.params.m,3));
ex=exp(2i*pi*r.x(:)*f(:,1).'); ey=exp(2i*pi*r.x(:)*f(:,2).');
for j=1:3
    fields.air(:,:,j)=(ey.*rows(:,5+j).')*ex.';
    fields.bulk(:,:,j)=(ey.*bulk(:,j).')*ex.';
end
end

function r = imageFields(p,progress,previous,plan)
reuseSource=~plan.source; reuseMask=~plan.mask; reuseAir=~plan.air;
N = p.N; w = p.wavelength; m = p.m;
n0 = p.films(1,1); d = p.films(m,3);
nz=max(2,ceil(d/p.dz));
r.z=((1:nz)-0.5)*(d/nz);
r.air_defocus=p.defocus+r.z;
r.x = cellCenters(N)*p.dx;
xm = r.x/p.mag;
r.y=r.x; r.mask_axis=xm;
if reuseAir, r.air=previous.air; r.air3d=previous.air3d; end
if reuseMask, r.mask=previous.mask; else, r.mask=makeMask(p); end
if reuseSource
    for key={'source','jones','jones_ill','jx','jy','jz','source_axis','source_rays'}
        r.(key{1})=previous.(key{1});
    end
    sx=r.source_rays(:,1); sy=r.source_rays(:,2); weight=r.source_rays(:,3);
    js=r.source_rays(:,4:6); modes=numel(sx)/nnz(r.source);
else
    illum = illumination(p);
    r.source = illum.weights; r.jones = illum.jones; r.jones_ill=illum.jones_ill;
    r.jx = illum.jx; r.jy = illum.jy; r.jz = illum.jz;
    sx=illum.sx; sy=illum.sy; js=illum.js;
    weight = r.source(r.source>0);
    r.source_axis=illum.axis;
    modes=numel(sx)/numel(weight);
    weight=repelem(weight,modes,1)/modes;
    if p.relative_rc
        % Divide each coherent field by its own zero-order RC via intensity weights.
        q=p.wavelength*hypot(sx,sy);
        weight=weight.*sqrt((1-(q/(p.mag*p.films(1,1))).^2)./(1-q.^2));
    end
    r.source_rays=[sx sy weight js];
end
% A clear mask passes only zero order. Phase cancels and the Jones
% rotations preserve its norm, leaving RC squared for each weighted mode.
rho=p.wavelength*hypot(sx,sy);
gain=sqrt((1-rho.^2)./(1-(rho/(p.mag*n0)).^2));
r.clear_intensity=n0*sum(weight.*gain);
reference=1;
if p.open_frame, reference=r.clear_intensity; end
r.air_scale=n0/reference;
r.bulk_scale=hypot(p.films(m,1),p.films(m,2))/reference;
isLine=p.length==0 && any(strcmp(p.maskType,{'denseLines','isolatedLine'}));
% Diagnostic of the displayed raster, independent of the diffraction orders.
if reuseMask
    r.mask_spectrum=previous.mask_spectrum;
elseif isLine && mod(p.rotation,90)==0
    r.mask_spectrum=zeros(N);
    if mod(p.rotation,180)==0
        r.mask_spectrum(:,floor(N/2)+1)=N*fftshift(fft(r.mask(:,1)));
    else
        r.mask_spectrum(floor(N/2)+1,:)=N*fftshift(fft(r.mask(1,:)));
    end
else
    r.mask_spectrum=fftshift(fft2(r.mask));
end
r.frequency = centeredBins(N)/(N*p.dx);
[ix,iy] = meshgrid(centeredBins(N));
ap = hypot(ix,iy)/(N*p.dx)<=p.NA/w;
ix = ix(ap); iy = iy(ap);
fx = ix/(N*p.dx); fy = iy/(N*p.dx);
if plan.objective || previous.params.N~=N || previous.params.dx~=p.dx
    [obj,img,pupil,zernike,imported,defocus,apodization]=objective(p,fx,fy);
else
    obj=previous.jones_obj; img=previous.jones_img; pupil=previous.pupil(ap);
    zernike=previous.wave_zernike(ap); imported=previous.wave_import(ap);
    defocus=previous.wave_defocus(ap); apodization=previous.apodization(ap);
end
if plan.films
    [fs,fp]=filmBasis(p,fx,fy);
else
    fs=struct('theta',previous.layer_theta,'kz',previous.layer_kz,'alpha',previous.layer_alpha,...
        'a',previous.layer_phase,'t',previous.layer_ts,'r',previous.layer_rs,...
        'interface_t',previous.interface_ts,'interface_r',previous.interface_rs);
    fp=struct('t',previous.layer_tp,'r',previous.layer_rp,...
        'interface_t',previous.interface_tp,'interface_r',previous.interface_rp);
end
phi=atan2(fy,fx); sn=sin(phi); c=cos(phi);
wave=zernike+imported;
r.wave_zernike=toGrid(ap,zernike);
r.wave_import=toGrid(ap,imported);
r.wave_defocus=toGrid(ap,defocus);
r.apodization=toGrid(ap,apodization);
r.wavefront = toGrid(ap,wave);
r.pupil = toGrid(ap,pupil);
r.jones_zx = toGrid(ap,img(3,1,:));
r.theta = toGrid(ap,fs.theta(:,m));
r.alpha = toGrid(ap,fs.alpha(:,m));
r.phase = toGrid(ap,fs.a(:,m));
r.ts = toGrid(ap,fs.t(:,m)); r.rs = toGrid(ap,fs.r(:,m));
r.tp = toGrid(ap,fp.t(:,m)); r.rp = toGrid(ap,fp.r(:,m));

% Compact optical basis in find(ap) order, without a source x volume cube.
r.aperture=ap; r.pupil_rays=[fx fy];
r.jones_obj=obj; r.jones_img=img;
r.interface_rs=fs.interface_r; r.interface_rp=fp.interface_r;
r.interface_ts=fs.interface_t; r.interface_tp=fp.interface_t;
r.layer_theta=fs.theta; r.layer_kz=fs.kz; r.layer_alpha=fs.alpha; r.layer_phase=fs.a;
r.layer_ts=fs.t; r.layer_tp=fp.t; r.layer_rs=fs.r; r.layer_rp=fp.r;
r.kz=toGrid(ap,fs.kz(:,m));
isLattice=strcmp(p.maskType,'denseHoles') && p.countX==0 && p.periods==0 && ...
    max(p.pitch,p.pitchX)<=N*p.dx/p.mag;
uniform=~(isLine || isLattice) && all(r.mask(:)==r.mask(1));
if isLine || isLattice || uniform
    r=orderImage(p,r,progress,uniform,reuseAir);
    return
end
% Reuse 1D FFTs whenever the sampled mask actually has rank one.
[peak,pivot] = max(r.mask(:));
[py,px]=ind2sub(size(r.mask),pivot);
window = r.mask(py,:); stripes = r.mask(:,px).';
if peak>0, stripes=stripes/peak; end
separable = isequal(stripes.'*window,r.mask);
if separable
    % Repeated x/y coordinates in a source grid share the same 1D FFT.
    [ux,~,sourceCol]=unique(sx);
    [uy,~,sourceRow]=unique(sy);
    tx = fft(window.*exp(2i*pi*ux*xm),[],2);
    ty = fft(stripes.*exp(2i*pi*uy*xm),[],2);
end
[es,er,ez]=filmTransfer(fs.theta(:,m),fs.kz(:,m),fs.t(:,m),fp.t(:,m), ...
    fs.r(:,m),fp.r(:,m),r.z,d);
clear fs fp
% Intensity has at most twice the field bandwidth. Find a smooth FFT size.
L = 4*max(ix)+1;
while L<N && any(factor(L)>5), L=L+1; end
if p.dense, L=N; end
fftIdx = 1+mod(iy,L)+L*mod(ix,L);
rows = 1+mod(iy,N); cols = 1+mod(ix,N);
nz = numel(r.z);
batch = max(1,floor(500000/L^2));
if ~reuseAir, focus=focusSweep(p,fx,fy,r.z); air=zeros(L,L,nz); nominal=zeros(L); end
bulk = zeros(L,L,nz);
for i = 1:numel(sx)
    if modes==2 && mod(i,2)==0
        spec=previousSpec;
    elseif separable
        spec = (tx(sourceCol(i),cols).*ty(sourceRow(i),rows)).';
    else
        freq = fft2(r.mask.*exp(2i*pi*(sx(i)*xm+sy(i)*xm.')));
        spec = freq(rows+N*(cols-1));
    end
    if modes==2, previousSpec=spec; end
    spec = spec*sqrt(weight(i));
    if strcmp(p.imaging,'scalar')
        amplitude=pupil.*spec;
        if ~reuseAir, nominal=nominal+intensity(amplitude,fftIdx,L,1); end
        for start=1:batch:nz
            b=start:min(nz,start+batch-1);
            if ~reuseAir, air(:,:,b)=air(:,:,b)+intensity(amplitude.*focus(:,b),fftIdx,L,numel(b)); end
            bulk(:,:,b)=bulk(:,:,b)+intensity(amplitude.*es(:,b),fftIdx,L,numel(b));
        end
    else
        field = rotateRays(obj,js(i,:),true).*(pupil.*spec);
        projected = rotateRays(img,field,false);
        if ~reuseAir, nominal=nominal+intensity(projected,fftIdx,L,1); end
        ps = -sn.*field(:,1)+c.*field(:,2);
        pp = -c.*field(:,1)-sn.*field(:,2);
        for start = 1:batch:nz
            b = start:min(nz,start+batch-1);
            if ~reuseAir
                swept=reshape(reshape(projected,[],1,3).*focus(:,b),[],3*numel(b));
                air(:,:,b)=air(:,:,b)+intensity(swept,fftIdx,L,numel(b));
            end
            sField = es(:,b).*ps;
            radial = er(:,b).*pp;
            fields = [-sn.*sField+c.*radial c.*sField+sn.*radial ez(:,b).*pp];
            bulk(:,:,b) = bulk(:,:,b) + intensity(fields,fftIdx,L,numel(b));
        end
    end
    if mod(i,5)==0 || i==numel(sx)
        progress(sprintf('投影成像 %d / %d',i,numel(sx)),0.68*i/numel(sx));
    end
end
scale = (L/N)^4;
r.fft_size=L;
if ~reuseAir
    r.air3d = r.air_scale*scale*interpolateIntensity(air,N);
    r.air = r.air_scale*scale*interpolateIntensity(nominal,N);
end
r.bulk = r.bulk_scale*scale*interpolateIntensity(bulk,N);
end

function fields = rayFields(r,sourceIndex,zIndex)
% One weighted coherent source. Reconstruct on the full N x N grid.
rays=r.source_rays;
if nargin<2 || isempty(sourceIndex), [~,sourceIndex]=max(rays(:,3)); end
if nargin<3 || isempty(zIndex), zIndex=ceil(numel(r.z)/2); end
assert(isscalar(sourceIndex) && sourceIndex==fix(sourceIndex) && sourceIndex>=1 && ...
    sourceIndex<=size(rays,1) && isscalar(zIndex) && zIndex==fix(zIndex) && ...
    zIndex>=1 && zIndex<=numel(r.z),'光源点或深度编号越界，编号从 1 开始');
ray=rays(sourceIndex,:);
fields.source_index=sourceIndex; fields.z_index=zIndex;
fields.z_nm=r.z(zIndex); fields.weight=ray(3);
if isfield(r,'line_orders') || isfield(r,'hole_orders') || isfield(r,'uniform_orders')
    fields=orderFields(r,fields);
    return
end
x=r.mask_axis(:).';
fields.spectrum=fftshift(fft2(r.mask.*exp(2i*pi*(ray(1)*x+ray(2)*x.'))));
ap=logical(r.aperture);
spec=fields.spectrum(ap)*sqrt(ray(3));
field=rotateRays(r.jones_obj,ray(4:6),true).*(spec.*r.pupil(ap));
img=r.jones_img;
% Legacy B archives stored full SPK matrices.
if ~isfield(r,'jones_ill') && isfield(r.params,'ez_mode') && strcmp(r.params.ez_mode,'B')
    img(:,3,:)=0;
end
fields.air=spatialField(ap,rotateRays(img,field,false));
phi=atan2(r.pupil_rays(:,2),r.pupil_rays(:,1));
sn=sin(phi); c=cos(phi);
ps=-sn.*field(:,1)+c.*field(:,2);
pp=-c.*field(:,1)-sn.*field(:,2);
fields.sp=[ps pp];
[es,er,ez]=filmTransfer(r.theta(ap),r.kz(ap),r.ts(ap),r.tp(ap),r.rs(ap),r.rp(ap), ...
    fields.z_nm,r.params.films(r.params.m,3));
if isfield(r.params,'imaging') && strcmp(r.params.imaging,'scalar')
    fields.sp=field(:,1:2);
    fields.bulk=spatialField(ap,field.*es);
    return
end
sField=es.*ps; radial=er.*pp;
fields.bulk=spatialField(ap,[-sn.*sField+c.*radial c.*sField+sn.*radial ez.*pp]);
end

function field = spatialField(ap,values)
field=complex(zeros([size(ap) 3]));
for j=1:3
    field(:,:,j)=ifft2(ifftshift(toGrid(ap,values(:,j))));
end
end

function [es,er,ez] = filmTransfer(theta,kz,ts,tp,rs,rp,z,d)
% Upgoing distance 2d-z avoids growing exponentials in absorbing films.
down=exp(1i*kz*z);
up=exp(1i*kz*(2*d-z));
es=ts.*(down+rs.*up);
if nargout==1, return; end
er=-cos(theta).*tp.*(down+rp.*up);
ez=sin(theta).*tp.*(down-rp.*up);
end

function a = toGrid(ap,values)
a = zeros(size(ap)); a(ap) = values(:);
end

function I = intensity(fields,idx,L,count)
channels=size(fields,2)/count;
spectrum = complex(zeros(L^2,channels*count));
spectrum(idx,:) = fields;
field = ifft2(reshape(spectrum,L,L,count,channels));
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

function T = develop(rate,h,progress,limit)
% Grouped marching: freeze completed time bands in ascending order.
% Resolve all upwind dependencies inside a band before advancing the front.
sz = size(rate)+2;
T = inf(sz);
T(2:end-1,2:end-1,2)=0;
slow = zeros(sz);
slow(2:end-1,2:end-1,3:end-1)=1./rate(:,:,2:end);
stride = [1 sz(1) sz(1)*sz(2)];
offset = [-stride stride];
[iy,ix]=ndgrid(2:sz(1)-1,1:sz(2)-2);
active=iy(:)+ix(:)*stride(2)+2*stride(3);
axisWeights=1./h.^2;
% Stamp each neighbor with its last list position, avoiding a global sort.
if numel(T)>double(intmax('uint32'))/6
    last=zeros(sz);
else
    last=zeros(sz,'uint32');
end
iter = 0;
band=0;
pending=zeros(0,1);
while ~isempty(active) || ~isempty(pending)
    if isempty(active)
        pending=pending(T(pending)>band);
        if isempty(pending), break; end
        first=min(T(pending));
        band=min(limit,first+max(1,first/4));
        take=T(pending)<=band;
        active=pending(take);
        pending=pending(~take);
        % Previously tentative points now propagate within this band.
        T(active)=Inf;
    end
    iter = iter+1;
    if mod(iter,20)==1
        progress(sprintf('显影迭代 %d · %d 个活动点',iter,numel(active)),0.78);
    end
    lo = min(T(active-stride),T(active+stride));
    % Causality: trials past the requested time cannot drive the front.
    lo(lo>band) = Inf;
    [a,order] = sort(lo,2);
    weights = reshape(axisWeights(order),size(order));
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
    changed = candidate<T(active) & candidate<=limit;
    active = active(changed);
    candidate = candidate(changed);
    % Queue each new later trial once. A better path may pull it forward.
    later = candidate>band & isinf(T(active));
    pending=[pending;active(later)]; %#ok<AGROW>
    T(active) = candidate;
    active = active(candidate<=band);
    if isempty(active), continue; end
    nb = active+offset;
    % Only later arrivals can be decreased by an earlier neighbor.
    next = nb(T(nb)>T(active) & slow(nb)>0);
    next=next(:);
    positions=(1:numel(next)).';
    last(next)=positions;
    active=next(last(next)==positions);
end
T = T(2:end-1,2:end-1,2:end-1);
end

function items = stages()
% Key, label, unit. Complex arrays are retained when saving results.
items = {
    'source',  '01   光源权重',           '归一化'
    'jx',      '01   光源 Jones · X',   'Ex'
    'jy',      '01   光源 Jones · Y',   'Ey'
    'jz',      '01   光源 Jones · Z',   'Ez'
    'mask',    '02   掩模透过率',         '0 / 1'
    'wavefront','03   总像差波前',     'waves'
    'pupil',   '03   投影光瞳 · 振幅',    '|P|'
    'pupil_angle', '03   投影光瞳 · 相位',    'rad'
    'jones_zx','03   Jones 矩阵 · Jzx',   'Jzx'
    'theta',   '04   膜系 · 折射角实部',  'deg'
    'alpha',   '04   膜系 · 轴向衰减系数','1/nm'
    'phase',   '04   膜系 · 单程衰减',    '|a|'
    'ts',      '04   膜系 · s 透射振幅',  '|ts|'
    'tp',      '04   膜系 · p 透射振幅',  '|tp|'
    'rs',      '04   膜系 · s 反射振幅',  '|rs|'
    'rp',      '04   膜系 · p 反射振幅',  '|rp|'
    'air3d',   '05   3D 空间像 · 离焦扫描', '相对光强'
    'air',     '05   空间像 · 设定离焦',             '相对光强'
    'bulk',    '06   胶内光强',           '相对光强'
    'latent',  '07   曝光潜像',           '浓度'
    'peb',     '08   曝光后烘烤',         '浓度'
    'rate',    '09   显影速率',           'nm/s'
    'arrival', '10   显影液到达时间',     's'
    'remaining','11   显影后保留区域',    '0 / 1'
    'height',  '12   剩余胶厚 · 轮廓拟合',           'nm'
    };
end

function v = makeViews(r,key,idx)
% idx is [x y z], one-based. Cut planes have horizontal axis first in name.
p = r.params;
if strcmp(key,'defocus'), key='pupil_angle'; end  % legacy view name
if strcmp(key,'pupil_angle')
    a = angle(r.pupil);
else
    a = r.(key);
end
v.coord = r.x; v.unit = 'nm';
switch key
    case {'source','jx','jy','jz'}
        v.coord = r.source_axis; v.unit = 'sigma';
        if size(a,1)==1, v.coord = 0; end
    case 'mask'
        v.coord = r.x/p.mag;
    case {'wavefront','pupil','pupil_angle','jones_zx','theta','alpha','phase','ts','tp','rs','rp'}
        radius = floor(p.N*p.dx*p.NA/p.wavelength);
        sub = floor(p.N/2)+1+(-radius:radius);
        v.coord = 1000*r.frequency(sub); v.unit = '1/um';
        a = a(sub,sub);
        if strcmp(key,'theta')
            a = real(a)*180/pi;
        elseif ~any(strcmp(key,{'pupil_angle','jones_zx','wavefront'}))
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
if v.volume && ~isempty(p.bulk_data)
    v.xy=repmat(v.xy,p.N./size(v.xy));
    section=reshape(a,p.N,[]).';
    if p.bulk_xz
        v.xz=section; v.yz=repmat(section(:,idx(1)),1,p.N);
    else
        v.yz=section; v.xz=repmat(section(:,idx(2)),1,p.N);
    end
elseif v.volume
    v.xz = double(reshape(a(idx(2),:,:),p.N,[]).');
    v.yz = double(reshape(a(:,idx(1),:),p.N,[]).');
else
    v.xz = v.xy(idx(2),:);
    v.yz = v.xy(:,idx(1)).';
end
vals = [v.xy(:);v.xz(:);v.yz(:)];
if strcmp(key,'arrival') && isfinite(r.timeLimit)
    v.xy(~isfinite(v.xy))=NaN; v.xz(~isfinite(v.xz))=NaN; v.yz(~isfinite(v.yz))=NaN;
    v.range = [0 max(eps,r.timeLimit)];
    return
end
v.range = [min(vals) max(vals)];
if any(strcmp(key,{'mask','remaining'}))
    v.range = [0 1];
elseif v.range(1)==v.range(2)
    v.range = [min(0,v.range(1)) max(1,v.range(2))];
end
end

function fit=fitProfile(x,h,index,d,cdLow,cdHigh,anglePct)
if nargin<5, cdLow=5; end
if nargin<6, cdHigh=15; end
if nargin<7, anglePct=10; end
assert(0<=cdLow && cdLow<cdHigh && cdHigh<=100 && anglePct>=0 && anglePct<=100 && d>0,'无效的轮廓测量高度');
x=x(:); h=h(:); fit=[];
ridge=h(index)>=d/2;
edges=find(diff(h>=d/2));
j=find(edges>=index,1);
if isempty(j) || j==1, return; end
low=d*cdLow/100; high=d*cdHigh/100; target=d*anglePct/100;
levels=linspace(low,high,51).'; walls=zeros(51,2);
for side=1:2
    a=edges(j-2+side); b=a+1;
    direction=sign(h(b)-h(a));
    while a>1 && direction*(h(a)-h(a-1))>0, a=a-1; end
    while b<numel(h) && direction*(h(b+1)-h(b))>0, b=b+1; end
    ids=a:b; if direction<0, ids=fliplr(ids); end
    v=h(ids); u=x(ids);
    if v(1)>min(low,target) || v(end)<max(high,target), return; end
    curve=pchip(v,u);
    walls(:,side)=ppval(curve,levels);
    points(side)=ppval(curve,target);
    k=min(numel(v)-1,find(v<=target,1,'last'));
    slope(side)=polyval(polyder(curve.coefs(k,:)),target-v(k));
    % Two-point Gauss integration is exact on each cubic interval.
    cuts=[low;v(v>low & v<high);high];
    half=diff(cuts)/2; mid=cuts(1:end-1)+half;
    means(side)=sum(half.*(ppval(curve,mid-half/sqrt(3))+ppval(curve,mid+half/sqrt(3))))/(high-low);
end
cd=walls(:,2)-walls(:,1);
if any(cd<=0) || points(1)>=points(2), return; end
fit=struct('ridge',ridge,'levels',levels,'walls',walls,'cd',cd,'mean_cd',diff(means),...
    'tangent',points+(levels-target).*slope,'angle_height',target,'angle_points',points,...
    'angles',atan2d(1,abs(slope)));
end

function fits=cursorProfiles(r,idx)
p=r.params;
args={r.z(end),p.cd_low_pct,p.cd_high_pct,p.angle_pct};
fits={fitProfile(r.x,r.height(idx(2),:),idx(1),args{:}),...
      fitProfile(r.x,r.height(:,idx(1)),idx(2),args{:})};
end

function rate = rateModel(peb,p)
m=min(max(peb,0),1); x=1-m;
if strcmp(p.model,'ENHANCED MACK')
    rate=p.r_base*(1+p.k_enh*x.^p.exponent)./(1+p.k_inh*m.^p.inhibition);
    return
end
n=p.notch;
if strcmp(p.model,'MACK'), n=p.exponent; end
a=(n+1)/(n-1)*(1-p.threshold)^n;
g=x.^n;
switch p.model
    case 'MACK'
        rate=p.r_max*(a+1).*g./(a+g)+p.r_min;
    case 'NORCH'
        rate=p.r_max*x.^p.exponent.*(a+1).*g./(a+g)+p.r_min;
    case 'ENHANCED NORCH'
        G=(a+1).*g./(a+g);
        rate=p.r_max*x.^p.exponent.*G + p.r_min*p.S.^x.*(1-G).^2;
    otherwise
        error('未知显影速率模型');
end
end

function path = exportMat(data,path,portable)
assert(isstruct(data) && isscalar(data) && isfield(data,'params'),'需要仿真结果结构体');
[folder,name,ext]=fileparts(char(path));
assert(~isempty(name) && (isempty(ext) || strcmpi(ext,'.mat')),'请指定 .mat 文件');
if isempty(ext), ext='.mat'; end
if isempty(folder), folder=pwd; end
if ~exist(folder,'dir')
    [ok,msg]=mkdir(folder); assert(ok,'%s',msg);
end
path=fullfile(folder,[name ext]);
assert(~exist(path,'dir'),'目标文件名与目录重名');
tmp=[tempname(folder) '.mat'];
try
    meta=whos('data');
    if exist('OCTAVE_VERSION','builtin')
        save(tmp,'data','-mat-binary');
    elseif nargin>=3 && portable && meta.bytes < 2^31-2^20
        save(tmp,'data','-v6');  % ZIP provides the outer compression
    else
        save(tmp,'data','-v7.3');
    end
    [ok,msg]=movefile(tmp,path,'f'); assert(ok,'%s',msg);
catch err
    if exist(tmp,'file'), delete(tmp); end
    rethrow(err);
end
end

function path = exportZip(r,key,idx,path)
[parent,name,ext]=fileparts(char(path));
assert(~isempty(name) && (isempty(ext) || strcmpi(ext,'.zip')),'请指定 ZIP 文件');
if isempty(parent), parent=pwd; end
if isempty(ext), ext='.zip'; end
if ~exist(parent,'dir')
    [ok,msg]=mkdir(parent); assert(ok,'%s',msg);
end
path=fullfile(parent,[name ext]);
assert(~exist(path,'dir'),'目标文件名与目录重名');
work=tempname;
[ok,msg]=mkdir(work); assert(ok,'%s',msg);
cleanup=onCleanup(@() rmdir(work,'s')); %#ok<NASGU>
if strcmp(key,'defocus'), key='pupil_angle'; end
items=stages();
assert(any(strcmp(key,items(:,1))),'无效显示量');
base=makeViews(r,key);
if isempty(idx), idx=base.idx; end
idx=idx(:).';
assert(numel(idx)==3 && all(idx>=1) && all(idx==fix(idx)) && ...
    all(idx<=[numel(base.coord) numel(base.coord) numel(r.z)]),'无效的截面索引');
exportViews(r,key,idx,work);
writeSupplements(work,r,key,idx);
exportMat(r,fullfile(work,'data.mat'),true);
items=dir(work);
tmp=fullfile(work,'bundle.zip');
zip(tmp,{items(~[items.isdir]).name},work);
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'%s',msg);
end

function writeSupplements(folder,r,key,idx)
p=r.params;
if ~isempty(p.bulk_data)
    section='YZ'; if p.bulk_xz, section='XZ'; end
    info=struct('schema','LithoLab/2','volume_axes','y,x,z','index_base',1,'imported_stage',p.import_stage,'imported_section',section,'grid_yxz',size(r.rate), ...
        'dx_nm',p.dx,'dz_nm',r.z(2)-r.z(1),'solver',r.solver,'cursor_xyz',idx,'view',key);
else
    fields=rayFields(r,[],idx(3));
    % Use a level-5 MAT container inside the ZIP for SciPy interoperability.
    if exist('OCTAVE_VERSION','builtin')
        producer='Octave';
        save(fullfile(folder,'fields.mat'),'fields','-mat-binary');
    else
        producer='MATLAB';
        save(fullfile(folder,'fields.mat'),'fields','-v6');
    end
    rays=r.source_rays;
    info=struct('schema','LithoLab/2','producer',producer,'solver',r.solver, ...
        'elapsed_s',r.elapsed,'model',p.model,'full_development',logical(p.fullDevelopment), ...
        'seconds',p.seconds,'unknown_arrival','Inf','grid_yxz',size(r.rate), ...
        'dx_nm',p.dx,'dz_nm',r.z(2)-r.z(1),'wavelength_nm',p.wavelength,'target_layer',p.m, ...
        'fft_size',r.fft_size,'source_points',nnz(r.source),'source_modes',size(rays,1),'pupil_points',size(r.pupil_rays,1), ...
        'index_base',1,'view',key,'cursor_xyz',idx,'source_index',fields.source_index, ...
        'z_nm',fields.z_nm,'volume_axes','y,x,z','field_axes','y,x,component', ...
        'layer_axes','pupil_ray,medium','ray_order','column-major', ...
        'field_weight','sqrt(weight) included','settings','data.mat/data.params');
end
info.units=struct('length','nm','frequency','1/nm','wavefront','waves','theta','rad', ...
    'kz','rad/nm','alpha','1/nm','rate','nm/s','arrival','s','intensity','relative');
% Match Python scalar names in the manifest. Matrices stay in data.params.
controls=rmfield(p,{'bulk_data','films','sourceData','waveData','maskData','rectangles','zernike','dense','useMex'});
names=fieldnames(controls);
for j=1:numel(names)
    name=parameterName(names{j});
    info.parameters.(name)=controls.(names{j});
end
writeTable(fullfile(folder,'manifest.json'),jsonencode(info),[]);
if any(strcmp(key,{'height','remaining','arrival','rate','peb','latent','bulk','air','air3d','mask'}))
    fits=cursorProfiles(r,idx);
else
    fits=cursorProfiles(r,[1 1]*(floor(p.N/2)+1));
end
axesNames='xy';
for j=1:2
    fit=fits{j};
    if isempty(fit), continue; end
    writeTable(fullfile(folder,['profile_' axesNames(j) '.csv']),...
        'height_nm,left_nm,right_nm,tangent_left_nm,tangent_right_nm,cd_nm,left_deg,right_deg,ridge,mean_cd_nm,angle_height_nm',...
        [fit.levels fit.walls fit.tangent fit.cd repmat([fit.angles fit.ridge fit.mean_cd fit.angle_height],numel(fit.cd),1)]);
end
if isempty(p.bulk_data)
writeTable(fullfile(folder,'sources.csv'),'index,fx_nm_inv,fy_nm_inv,weight,Ex,Ey,Ez', ...
    [(1:size(rays,1)).' rays]);
end
writeTable(fullfile(folder,'films.csv'),'layer,n,kappa,thickness_nm', ...
    [(1:size(p.films,1)).' p.films]);
[~,modes]=Zernike37(0,0,p.zernike);
writeTable(fullfile(folder,'zernike.csv'),'fringe,n,m,waves',[(1:37).' modes p.zernike(:)]);
m=linspace(0,1,1001).';
if isempty(p.bulk_data) || ~strcmp(p.import_stage,'rate')
    writeTable(fullfile(folder,'rate_curve.csv'),'m,rate_nm_s',[m rateModel(m,p)]);
end
summary=zeros(numel(r.z),10);
for j=1:numel(r.z)
    a=NaN; latent=NaN; peb=NaN;
    if isfield(r,'bulk'), a=r.bulk(:,:,j); end
    if isfield(r,'latent'), latent=r.latent(:,:,j); end
    if isfield(r,'peb'), peb=r.peb(:,:,j); end
    t=r.arrival(:,:,j); known=t(isfinite(t));
    summary(j,:)=[r.z(j) min(a(:)) mean(a(:)) max(a(:)) ...
        mean(latent(:)) mean(peb(:)) ...
        mean(reshape(r.rate(:,:,j),[],1)) numel(known)/numel(t) mean(known(:)) ...
        mean(reshape(r.remaining(:,:,j),[],1))];
end
writeTable(fullfile(folder,'depth.csv'), ...
    ['z_nm,bulk_min,bulk_mean,bulk_max,latent_mean,peb_mean,' ...
     'rate_mean_nm_s,arrival_finite_fraction,arrival_finite_mean_s,remaining_fraction'],summary);
end

function writeTable(path,header,a)
fid=fopen(path,'wt');
assert(fid>=0,'无法写入 %s',path);
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',header);
if ~isempty(a)
    fprintf(fid,[repmat('%.17g,',1,size(a,2)-1) '%.17g\n'],a.');
end
assert(isempty(ferror(fid)),'写入失败 %s',path);
end

function count = exportViews(r,key,idx,folder)
items=stages(); base=makeViews(r,key,idx); count=0;
for j=1:size(items,1)
    k=items{j,1};
    if ~isempty(r.params.bulk_data) && ~isfield(r,k), continue; end
    v=makeViews(r,k);
    pos=v.idx; pos(3)=idx(3);
    if strcmp(base.unit,v.unit), pos=idx; end
    v=makeViews(r,k,pos);
    parts={'XY','X','Y'};
    if v.volume, parts={'XY','XZ','YZ'}; end
    for part=1:3
        writePlane(fullfile(folder,[k '_' parts{part} '.txt']),v,k,items{j,3},part,parts{part});
        count=count+1;
    end
end
end

function writePlane(file,v,key,unit,part,name)
fid=fopen(file,'wt'); assert(fid>=0,'无法创建 TXT');
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
planes={v.xy,v.xz,v.yz}; a=planes{part};
% NaN is only a display mask. Keep the simulation sentinel in TXT.
if strcmp(key,'arrival'), a(isnan(a))=Inf; end
switch key
    case {'air','air3d','bulk'}, unit='relative';
    case {'pupil_angle','alpha','theta','rate','arrival','height','wavefront'}
        % Physical units already supplied by stages().
    otherwise, unit='1';
end
step=0; if numel(v.coord)>1, step=v.coord(2)-v.coord(1); end
fprintf(fid,'# %s %s value_unit=%s xy_unit=%s xy_start=%.17g xy_step=%.17g x=%.17g y=%.17g', ...
    key,name,unit,v.unit,v.coord(1),step,v.coord(v.idx(1)),v.coord(v.idx(2)));
if v.volume
    fprintf(fid,' z_nm=%.17g z_start_nm=%.17g dz_nm=%.17g',v.z(v.idx(3)),v.z(1),v.z(2)-v.z(1));
end
fprintf(fid,'\n');
fprintf(fid,[repmat('%.17g ',1,size(a,2)-1) '%.17g\n'],a.');
assert(isempty(ferror(fid)),'写入 TXT 失败');
end

function r = backgroundSimulation(config,previous,queue)
% Keep graphics handles and the nested GUI workspace on the client.
if isempty(queue)
    r=simulate(config,previous);
else
    r=simulate(config,previous,@(msg,fraction) send(queue,{msg,fraction}));
end
end

function restorePlotTarget(fig,previous)
% Octave may select the workbench even with HandleVisibility off.
if isequal(get(0,'CurrentFigure'),fig)
    if isempty(previous) || ~isgraphics(previous) || isequal(previous,fig)
        previous=[];
    end
    set(0,'CurrentFigure',previous);
end
end

function fig = workbench()
bg = [0.946 0.96 0.986]; ink = [0.082 0.145 0.26]; blue = [0.12 0.31 0.74];
muted = [.32 .39 .52]; pale = [.89 .93 1];
priorFigure=get(0,'CurrentFigure');
fig = figure('Name','Litho Lab  ·  计算光刻','NumberTitle','off', ...
    'Units','normalized','Position',[0.03 0.06 0.94 0.87], ...
    'MenuBar','none','ToolBar','none','Color',bg,'Tag','LithoLab', ...
    'WindowStyle','normal','HandleVisibility','off', ...
    'CloseRequestFcn',@(src,~) delete(src));
settingsMenu=uimenu(fig,'Label','仿真参数');
uimenu(settingsMenu,'Label','导入 JSON 并运行','Callback',@(~,~) loadForm(true));
uimenu(settingsMenu,'Label','仅导入 JSON','Callback',@(~,~) loadForm(false));
uimenu(settingsMenu,'Label','导出当前参数 JSON','Callback',@saveForm);
denseMode=false;
job=[]; queue=[]; controls=[];
set(fig,'DeleteFcn',@discardJob);
items = stages(); initial = defaults(false);
result = []; cursor = []; busy = false; cancelled = false; activePage=1;
edits = struct(); captions = struct();
sourceTypes = {'circular','annular','txt'};
maskTypes = {'denseLines','isolatedLine','isolatedHole','denseHoles','custom','txt'};
polarizations = {'x','y','s','p','linear','unpolarized'};
bulkData=[]; waveData=[]; sourceData=[]; maskData=[]; sourceFile='未导入光源'; maskFile='未导入掩膜';
panel = uipanel('Parent',fig,'Units','normalized','Position',[.012 .021 .275 .958], ...
    'BackgroundColor','white','BorderType','none');
label(panel,[.048 .935 .37 .046],'仿真条件',12,ink);
control(panel,'pushbutton',[.42 .932 .25 .05],'快速预览','Callback',@(~,~) preset(false));
control(panel,'pushbutton',[.685 .932 .27 .05],'原始采样','Callback',@(~,~) preset(true));
runOnLoad=control(panel,'checkbox',[.661 .872 .33 .048],'导入后运行', ...
    'Tag','runOnLoad','Value',1,'FontSize',9);
control(panel,'pushbutton',[.04 .872 .30 .049],'导入 JSON', ...
    'Tag','importSettings','Callback',@(~,~) loadForm(logical(get(runOnLoad,'Value'))), ...
    'FontSize',9,'FontWeight','bold','ForegroundColor',blue,'BackgroundColor',pale);
control(panel,'pushbutton',[.35 .872 .30 .049],'导出 JSON', ...
    'Tag','exportSettings','Callback',@saveForm,'FontSize',9,'FontWeight','bold', ...
    'ForegroundColor','white','BackgroundColor',blue);
tabs = cell(1,4); pages = cell(1,4);
tabNames = {'光源','掩膜','物镜','Wafer 侧'};
for k=1:4
    tabs{k}=control(panel,'pushbutton',[.04+.232*(k-1) .812 .224 .049],tabNames{k}, ...
        'Callback',@(~,~) selectPage(k),'Tag',sprintf('tab%d',k));
    pages{k}=uipanel('Parent',panel,'Units','normalized','Position',[.04 .167 .92 .635], ...
        'BackgroundColor','white','BorderType','none','Visible','off');
end

% Source: weights and Jones state are previewed before optical simulation.
page=pages{1};
label(page,[0 .925 .48 .058],'照明分布',10,ink);
label(page,[.52 .925 .48 .058],'偏振状态',10,ink);
sourceKind = control(page,'popupmenu',[0 .844 .48 .08],{'圆形','环形','TXT 权重矩阵'}, ...
    'Value',2,'Tag','sourceType','Callback',@dirty);
pol = control(page,'popupmenu',[.52 .844 .48 .08], ...
    {'X  水平','Y  垂直','S  切向','P  径向','自定义线偏振','无偏振'},'Tag','polarization','Callback',@dirty);
fieldBox(page,'wavelength','波长  / nm',0,.704);
fieldBox(page,'Ns','光源网格  Ns',1,.704);
fieldBox(page,'sigma_i','内环  σ in',0,.563);
fieldBox(page,'sigma_o','外环  σ out',1,.563);
fieldBox(page,'pol_deg','偏振角  / °',0,.422);
control(page,'pushbutton',[.52 .421 .48 .078],'导入光源 TXT','Callback',@(~,~) importFile(true));
imagingBox=control(page,'popupmenu',[0 .332 .48 .074],{'Vector SPK','Vector SP','Abbe 标量'}, ...
    'Tag','imaging','UserData','A','Callback',@dirty);
sigmaGrid=control(page,'checkbox',[.52 .332 .48 .074],'按 ±σ 外环采样', ...
    'Tag','sigma_grid','Callback',@dirty,'TooltipString','关闭时按 ±1 采样');
sourceInfo=label(page,[.52 .332 .48 .074],sourceFile,9,muted);

% Mask geometry is specified at mask scale, before projection.
page=pages{2};
maskKind = control(page,'popupmenu',[0 .908 .62 .084], ...
    {'一维密集线','一维孤立线','二维孤立孔','二维密集孔','自定义矩形组合','TXT 振幅矩阵'}, ...
    'Tag','maskType','Callback',@dirty);
invert = control(page,'checkbox',[.66 .917 .34 .07],'明暗反转','Callback',@dirty,'Tag','invert');
fieldBox(page,'cd','线宽  / nm',0,.783);
fieldBox(page,'length','线长 nm (0 无限)',1,.783);
fieldBox(page,'holeX','孔宽 X  / nm',0,.783);
fieldBox(page,'holeY','孔高 Y  / nm',1,.783);
fieldBox(page,'pitch','周期 Y  / nm',0,.65);
fieldBox(page,'periods','重复数 Y (0 无限)',1,.65);
fieldBox(page,'pitchX','周期 X  / nm',0,.517);
fieldBox(page,'countX','重复数 X (0 无限)',1,.517);
fieldBox(page,'offsetX','中心 X  / nm',0,.384);
fieldBox(page,'offsetY','中心 Y  / nm',1,.384);
fieldBox(page,'rotation','方向角 / °',0,.251);
direction = control(page,'popupmenu',[.52 .25 .48 .073], ...
    {'X 水平','Y 垂直','自定义角度'},'Tag','lineDirection','Callback',@setDirection);
ellipse = control(page,'checkbox',[.52 .25 .48 .073],'椭圆孔','Callback',@dirty,'Tag','ellipse');
set(edits.cd,'String','800');
rectTable = uitable('Parent',page,'Units','normalized','Position',[0 .605 1 .263], ...
    'Data',initial.rectangles,'RowName',[],'ColumnName',{'X','Y','宽','高','振幅'}, ...
    'ColumnEditable',true(1,5),'ColumnWidth',{55 55 55 55 51},'Tag','rectangles','CellEditCallback',@dirty);
addRect = control(page,'pushbutton',[0 .518 .47 .069],'+ 增加矩形','Callback',@(~,~) editRect(1));
delRect = control(page,'pushbutton',[.52 .518 .48 .069],'删除末行','Callback',@(~,~) editRect(-1));
maskImport = control(page,'pushbutton',[0 .747 1 .103],'导入掩膜 TXT','Callback',@(~,~) importFile(false));
maskInfo = label(page,[0 .54 1 .18],maskFile,9,muted);
% Two small, live previews on both design pages.
thumb = cell(2,2);
for k=1:2
    y0 = .067; ht = .209;
    if k==2, ht=.138; end
    thumb{k,1}=axes('Parent',pages{k},'Units','normalized','Position',[.022 y0 .436 ht]);
    thumb{k,2}=axes('Parent',pages{k},'Units','normalized','Position',[.54 y0 .436 ht]);
end

% Objective: coefficient names include radial order and azimuthal sign.
page=pages{3};
fieldBox(page,'mag','缩小倍率',0,.856);
openFrame=control(page,'checkbox',[.52 .916 .48 .07],'OpenFrame 归一化', ...
    'Tag','open_frame','Value',initial.open_frame,'Callback',@dirty,'TooltipString','空间像和体像共用全透掩模像面强度作分母');
relativeRC=control(page,'checkbox',[.52 .846 .48 .07],'相对 RC', ...
    'Tag','relative_rc','Callback',@dirty,'TooltipString','按各光源点零级修正，关闭时使用绝对 RC');
fieldBox(page,'defocus','离焦量  / nm',0,.706);
fieldBox(page,'waveRotation','像差旋转 / °',1,.706);
control(page,'pushbutton',[.62 .608 .38 .065],'清零 Z1–Z37','Callback',@clearWave);
label(page,[0 .603 .6 .063],'Fringe 37 项 / waves',10,ink);
[~,modes] = Zernike37(0,0,initial.zernike);
znames=cell(37,1);
for k=1:37
    znames{k}=sprintf('Z%02d    (%d, %+d)',k,modes(k,1),modes(k,2));
end
zTable=uitable('Parent',page,'Units','normalized','Position',[0 .01 .60 .43], ...
    'Data',initial.zernike,'RowName',znames,'ColumnName',{'系数   / waves'}, ...
    'ColumnEditable',true,'ColumnWidth',{68},'CellEditCallback',@dirty,'Tag','zernike');
control(page,'pushbutton',[0 .52 .6 .075],'导入像差 TXT', 'Callback',@(~,~) waveFile(true));
control(page,'pushbutton',[.62 .52 .38 .075],'移除方阵','Callback',@(~,~) waveFile(false));
waveInfo=label(page,[0 .453 1 .059],'方阵 / waves · 叠加 Z1–Z37',9,muted);
waveAx=axes('Parent',page,'Units','normalized','Position',[.63 .281 .36 .109],'Tag','previewWave');
ampAx=axes('Parent',page,'Units','normalized','Position',[.63 .061 .36 .109],'Tag','previewAmp');

% Wafer: avoid mixing mask coordinates and image-side sampling.
page=pages{4};
waferMode = control(page,'popupmenu',[0 .907 1 .085], ...
    {'采样与膜系','曝光与烘烤','显影速率模型','轮廓测量'},'Tag','waferMode','Callback',@waferPage);
fieldBox(page,'N','掩膜与晶圆网格 N',0,.773);
fieldBox(page,'NA','像方数值孔径 NA',1,.773);
fieldBox(page,'m','胶层序号  m',0,.504);
fieldBox(page,'dx','横向步长  / nm',0,.636);
fieldBox(page,'dz','深度步长  / nm',1,.636);
filmLabel=label(page,[.52 .505 .48 .08],'入射介质 → 基底',9,ink);
films = uitable('Parent',page,'Units','normalized','Position',[0 .268 .71 .22], ...
    'Data',initial.films,'ColumnName',{'n','k','厚度 / nm'},'ColumnEditable',true(1,3), ...
    'ColumnWidth',{49 49 65},'CellEditCallback',@dirty,'Tag','films');
stackPanel=uipanel('Parent',page,'Units','normalized','Position',[.72 .268 .28 .22], ...
    'BorderType','none','BackgroundColor','white');
stackAx=axes('Parent',stackPanel,'Units','normalized','Position',[0 .24 1 .76],'Tag','filmStack');
addFilm=control(page,'pushbutton',[0 .184 .48 .07],'+ 插入底层膜','Callback',@(~,~) editFilm(1));
delFilm=control(page,'pushbutton',[.52 .184 .48 .07],'移除底层膜','Callback',@(~,~) editFilm(-1));
fieldBox(page,'cd_low_pct','CD 高度下限 / %',0,.773);
fieldBox(page,'cd_high_pct','CD 高度上限 / %',1,.773);
fieldBox(page,'angle_pct','侧壁角高度 / %',0,.636);
fieldBox(page,'dose','剂量  / mJ·cm⁻²',0,.773);
fieldBox(page,'C','曝光常数  C',1,.773);
fieldBox(page,'bulk_target','体像目标峰值 (0 关闭)',1,.636);
importKeys={'bulk','latent','peb','rate'};
importNames={'体像','潜像 [0,1]','PEB 烘烤像 [0,1]','显影速率 nm/s'};
importStage=control(page,'popupmenu',[0 .51 1 .08],importNames,'Tag','import_stage','Callback',@(~,~) importBulk(false));
loadBulk=control(page,'pushbutton',[0 .41 .48 .09],'导入 TXT / CSV','Tag','loadBulk','Callback',@(~,~) importBulk(true));
clearBulk=control(page,'pushbutton',[.52 .41 .48 .09],'移除数据','Tag','clearBulk','Callback',@(~,~) importBulk(false));
bulkXZ=control(page,'checkbox',[0 .32 1 .08],'截面为 XZ（默认 YZ）','Tag','bulk_xz','Callback',@dirty);
bulkInfo=label(page,[0 .145 1 .155],'行从胶顶到胶底，列为横向点。按膜厚自动设置 N、dz，保留 dx。',9,muted);
fieldBox(page,'diffusion','扩散长度  / nm',0,.636);
fieldBox(page,'r_max','R max  / nm·s⁻¹',0,.773);
fieldBox(page,'r_min','R min  / nm·s⁻¹',1,.773);
fieldBox(page,'threshold','缺口阈值',0,.636);
fieldBox(page,'exponent','反应指数',1,.636);
fieldBox(page,'notch','缺口指数',0,.499);
fieldBox(page,'S','选择比  S',1,.499);
models={'ENHANCED NORCH','NORCH','MACK','ENHANCED MACK'};
modelBox=control(page,'popupmenu',[0 .367 1 .09],models,'Tag','model','Callback',@changeModel);
fieldBox(page,'r_base','R base / nm·s⁻¹',0,.773);
fieldBox(page,'inhibition','抑制指数',1,.773);
fieldBox(page,'k_enh','增强系数',0,.636);
fieldBox(page,'k_inh','抑制系数',0,.499);
fieldBox(page,'seconds','显影时间  / s',0,.037);
useMex = control(page,'checkbox',[.52 .037 .48 .079],'优先使用 MEX','Value',1,'Callback',@dirty);
fullDev=control(panel,'checkbox',[.047 .102 .91 .05],'计算全胶到达时间场','Value',0, ...
    'Tag','fullDevelopment','Callback',@dirty);
updateNames={};
updateButton=control(panel,'pushbutton',[.287 .022 .18 .066],'更新','Tag','update', ...
    'Callback',@(~,~) runModel(true),'Enable','off','ForegroundColor',blue,'BackgroundColor',pale);
stopButton=control(panel,'pushbutton',[.477 .022 .208 .066],'中止仿真', ...
    'Tag','stop','Enable','off','Callback',@stopModel,'ForegroundColor',[.75 .18 .1]);
control(panel,'pushbutton',[.04 .022 .237 .066],'全量运行','FontWeight','bold', ...
    'BackgroundColor',blue,'ForegroundColor','white','Callback',@(~,~) runModel(false),'Tag','run');
saveButton = control(panel,'pushbutton',[.695 .022 .265 .066],'导出 MAT', ...
    'Callback',@saveResult,'Enable','off');

control(fig,'text',[.309 .921 .19 .051],'Litho Lab','FontSize',18, ...
    'FontWeight','bold','HorizontalAlignment','left','BackgroundColor',bg);
selector = control(fig,'popupmenu',[.458 .925 .285 .052],items(:,2), ...
    'Value',find(strcmp(items(:,1),'bulk')),'Tag','stage','Callback',@switchStage);
mode = control(fig,'popupmenu',[.76 .925 .226 .052],{'正交切片 / 双向剖面','俯视图 / 双角度曲面'}, ...
    'Tag','mode','Callback',@redraw);
control(fig,'pushbutton',[.737 .871 .12 .047],'当前 TXT','Callback',@(~,~) saveText(false));
control(fig,'pushbutton',[.864 .871 .122 .047],'完整 ZIP','TooltipString','仿真结构体、单点复电场、75 份 TXT、5 份 CSV 和清单','Callback',@(~,~) saveText(true));
status = control(fig,'text',[.309 .868 .425 .047],'准备就绪','HorizontalAlignment','left', ...
    'BackgroundColor',bg,'ForegroundColor',blue,'Tag','status');
card = uipanel('Parent',fig,'BorderType','none','BackgroundColor','white', ...
    'Position',[.303 .173 .685 .694],'Units','normalized');
mainAx = axes('Parent',card,'Units','normalized','Position',[.078 .14 .41 .765],'Tag','xy');
topAx = axes('Parent',card,'Units','normalized','Position',[.625 .639 .33 .27],'Tag','xz');
bottomAx = axes('Parent',card,'Units','normalized','Position',[.625 .157 .33 .27],'Tag','yz');
scaleAx = axes('Parent',card,'Units','normalized','Position',[.078 .065 .39 .019]);
set(fig,'Colormap',lithoMap());
bars = cell(1,3); labels = cell(1,3);
for k=1:3
    pos = .31+(k-1)*.228;
    labels{k} = control(fig,'text',[pos .101 .22 .045],'', ...
        'BackgroundColor',bg,'HorizontalAlignment','left','FontWeight','bold');
    bars{k} = control(fig,'slider',[pos .063 .213 .033],'','Callback',@sliderMove, ...
        'Tag',sprintf('slider%d',k));
end
resources=control(fig,'text',[.31 .007 .675 .043],'','Tag','resources', ...
    'BackgroundColor',bg,'HorizontalAlignment','left','ForegroundColor',ink);
if isprop(fig,'WindowKeyReleaseFcn'), set(fig,'WindowKeyReleaseFcn',@dirty); end
inspectMenu=uimenu(fig,'Label','放大查看');
inspectNames={'主图','右上图','右下图','光源','掩膜','像差波前','光瞳振幅','膜层'};
for j=1:numel(inspectNames)
    uimenu(inspectMenu,'Label',inspectNames{j},'Tag',sprintf('inspect%d',j), ...
        'Callback',@(~,~) inspectPlot(j));
end
set(fig,'ResizeFcn',@fitTables);
fitTables();
selectPage(1);
runModel();
restorePlotTarget(fig,priorFigure);

    function fitTables(varargin)
        % Reserve room for row labels and a vertical scrollbar.
        for t=1:3
            tables={zTable,films,rectTable};
            tbl=tables{t};
            box=getpixelposition(get(tbl,'Parent'));
            w=max(1,box(3));
            pos=get(tbl,'Position');
            if t==1
                pos(3)=min(.62,187/w);
                set(tbl,'Position',pos,'ColumnWidth',{max(68,floor(w*pos(3))-115)});
                for a={waveAx,ampAx}
                    ax=a{1}; rect=get(ax,'Position');
                    rect([1 3])=[pos(3)+.025 .965-pos(3)];
                    set(ax,'Position',rect);
                    strip=getappdata(ax,'scaleStrip');
                    if ~isempty(strip) && isgraphics(strip)
                        barPos=get(strip,'Position'); barPos([1 3])=rect([1 3]);
                        set(strip,'Position',barPos);
                    end
                end
            elseif t==2
                pos(3)=min(.72,211/w);
                set(tbl,'Position',pos);
                set(stackPanel,'Position',[pos(3)+.01 .268 .99-pos(3) .22]);
            else
                cw=max(48,floor((w-50)/5));
                set(tbl,'ColumnWidth',repmat({cw},1,5));
            end
        end
    end

    function inspectPlot(idx)
        if idx==4 || idx==5, selectPage(1); end
        if idx==6 || idx==7, selectPage(3); end
        if idx==8, selectPage(4); set(waferMode,'Value',1); waferPage([],[]); end
        plots={mainAx,topAx,bottomAx,thumb{1,1},thumb{1,2},waveAx,ampAx,stackAx};
        src=plots{idx};
        if isempty(get(src,'Children')), return; end
        win=figure('Name',['放大查看 · ' inspectNames{idx}],'NumberTitle','off', ...
            'Color','white','ToolBar','figure','MenuBar','figure','Tag','LithoInspector');
        set(win,'Colormap',get(fig,'Colormap'));
        dest=copyobj(src,win);
        set(dest,'Units','normalized','Position',[.11 .12 .78 .78]);
        set(findall(dest,'-property','ButtonDownFcn'),'ButtonDownFcn',[]);
        if idx<=3 && ~isempty(findobj(dest,'Type','image')), colorbar(dest); end
        if idx>=4
            strip=getappdata(src,'scaleStrip');
            if ~isempty(strip) && isgraphics(strip)
                legendAx=copyobj(strip,win);
                set(legendAx,'Position',[.2 .065 .6 .018]);
            end
        end
        uimenu(win,'Label','放大','Callback',@(~,~) zoom(win,1.5));
        uimenu(win,'Label','缩小','Callback',@(~,~) zoom(win,1/1.5));
        uimenu(win,'Label','平移','Callback',@(~,~) pan(win,'on'));
        set(win,'CurrentAxes',dest); bounds=axis(dest);
        uimenu(win,'Label','复位','Callback',@(~,~) axis(dest,bounds));
    end

    function h = control(parent,style,rect,label,varargin)
        h = uicontrol('Parent',parent,'Style',style,'Units','normalized', ...
            'Position',rect,'String',label,'BackgroundColor','white', ...
            'ForegroundColor',ink,'FontSize',10,varargin{:});
    end

    function h = label(parent,rect,str,sz,color)
        h = control(parent,'text',rect,str,'FontSize',sz,'ForegroundColor',color, ...
            'FontWeight','bold','HorizontalAlignment','left');
    end

    function fieldBox(parent,key,text,col,y)
        x0 = .52*col;
        captions.(key)=label(parent,[x0 y+.069 .48 .052],text,9,muted);
        edits.(key)=control(parent,'edit',[x0 y .48 .069],num2str(initial.(key),15), ...
            'Tag',key,'HorizontalAlignment','left','Callback',@dirty);
    end

    function config = readForm()
        config = defaults(false);
        config.dense=denseMode;
        keys=fieldnames(edits);
        for ii=1:numel(keys)
            config.(keys{ii})=str2double(get(edits.(keys{ii}),'String'));
        end
        idx=get(imagingBox,'Value');
        modelsOpt={'vector','vector','scalar'};
        config.imaging=modelsOpt{idx};
        modesEz={'A','B',get(imagingBox,'UserData')};
        config.ez_mode=modesEz{idx};
        config.model=models{get(modelBox,'Value')};
        config.films = get(films,'Data');
        config.useMex = logical(get(useMex,'Value'));
        config.fullDevelopment = logical(get(fullDev,'Value'));
        config.import_stage=importKeys{get(importStage,'Value')}; config.bulk_data=bulkData; config.bulk_xz=logical(get(bulkXZ,'Value'));
        config.waveData = waveData;
        config.zernike = get(zTable,'Data');
        config.polarization = polarizations{get(pol,'Value')};
        config.open_frame=logical(get(openFrame,'Value'));
        config.relative_rc=logical(get(relativeRC,'Value'));
        config.sigma_grid=logical(get(sigmaGrid,'Value'));
        config.sourceType = sourceTypes{get(sourceKind,'Value')};
        config.sourceData=sourceData;
        config.maskType=maskTypes{get(maskKind,'Value')};
        config.ellipse=logical(get(ellipse,'Value'));
        config.invert=logical(get(invert,'Value'));
        config.rectangles=get(rectTable,'Data');
        config.maskData=maskData;
    end

    function saveForm(varargin)
        [name,folder]=uiputfile('*.json','导出当前参数','litho_settings.json');
        if isequal(name,0), return; end
        try
            exportSettings(readForm(),fullfile(folder,name));
            set(status,'String',['已导出参数 · ' name]);
        catch err
            set(status,'String',['导出失败 · ' err.message]);
        end
    end

    function loadForm(autoRun)
        if busy, set(status,'String','请等待当前仿真结束'); return; end
        [name,folder]=uigetfile('*.json','导入仿真参数');
        if isequal(name,0), return; end
        try
            cfg=importSettings(fullfile(folder,name));
            keys=fieldnames(edits);
            for j=1:numel(keys)
                key=keys{j};
                set(edits.(key),'String',sprintf('%.17g',cfg.(key)));
            end
            denseMode=cfg.dense;
            idx=find(cfg.ez_mode=='AB');
            if strcmp(cfg.imaging,'scalar'), idx=3; end
            set(openFrame,'Value',cfg.open_frame);
            set(relativeRC,'Value',cfg.relative_rc);
            set(sigmaGrid,'Value',cfg.sigma_grid);
            set(imagingBox,'Value',idx,'UserData',cfg.ez_mode);
            set(modelBox,'Value',find(strcmp(cfg.model,models)));
            set(pol,'Value',find(strcmp(cfg.polarization,polarizations)));
            set(sourceKind,'Value',find(strcmp(cfg.sourceType,sourceTypes)));
            set(maskKind,'Value',find(strcmp(cfg.maskType,maskTypes)));
            set(useMex,'Value',cfg.useMex); set(fullDev,'Value',cfg.fullDevelopment);
            set(ellipse,'Value',cfg.ellipse); set(invert,'Value',cfg.invert);
            set(films,'Data',cfg.films); set(rectTable,'Data',cfg.rectangles);
            set(zTable,'Data',cfg.zernike);
            set(importStage,'Value',find(strcmp(importKeys,cfg.import_stage))); bulkData=cfg.bulk_data; set(bulkXZ,'Value',cfg.bulk_xz); bulkLabel();
            waveData=cfg.waveData; sourceData=cfg.sourceData; maskData=cfg.maskData;
            sourceFile='未导入光源'; maskFile='未导入掩膜';
            if ~isempty(sourceData), sourceFile=sprintf('JSON · %d × %d',size(sourceData)); end
            if ~isempty(maskData), maskFile=sprintf('JSON · %d × %d',size(maskData)); end
            set(waveInfo,'String','方阵 / waves · 叠加 Z1–Z37');
            if ~isempty(waveData), set(waveInfo,'String',sprintf('JSON · %d × %d waves + Z',size(waveData))); end
            waferPage(); dirty();
            set(status,'String','已载入参数，右侧仍为上次运行结果');
            if autoRun, runModel(); end
        catch err
            set(status,'String',['导入失败 · ' err.message]);
        end
    end

    function toggleFields(keys,enabled)
        for ii=1:numel(keys)
            show(edits.(keys{ii}),enabled);
            show(captions.(keys{ii}),enabled);
        end
    end

    function show(h,yes)
        if yes, set(h,'Visible','on'); else, set(h,'Visible','off'); end
    end

    function selectPage(number)
        activePage=number;
        for ii=1:4
            show(pages{ii},ii==number);
            if ii==number
                set(tabs{ii},'BackgroundColor',pale,'ForegroundColor',blue,'FontWeight','bold');
            else
                set(tabs{ii},'BackgroundColor','white','ForegroundColor',muted,'FontWeight','normal');
            end
        end
        waferPage();
        refreshForm();
    end

    function waferPage(varargin)
        num=get(waferMode,'Value');
        toggleFields({'N','NA','m','dx','dz'},num==1);
        show(stackPanel,num==1); show(films,num==1); show(filmLabel,num==1); show(addFilm,num==1); show(delFilm,num==1);
        show([importStage loadBulk clearBulk bulkXZ bulkInfo],num==2);
        toggleFields({'dose','C','diffusion','bulk_target'},num==2);
        toggleFields({'cd_low_pct','cd_high_pct','angle_pct'},num==4);
        show(modelBox,num==3);
        model=get(modelBox,'Value');
        toggleFields({'exponent'},num==3);
        toggleFields({'r_max','r_min','threshold'},num==3 && model~=4);
        toggleFields({'notch'},num==3 && model<=2);
        toggleFields({'S'},num==3 && model==1);
        toggleFields({'r_base','inhibition','k_enh','k_inh'},num==3 && model==4);
    end

    function changeModel(varargin)
        waferPage(); dirty();
    end

    function changed=previewChanged(ax,cfg,keys)
        sig=cellfun(@(k) cfg.(k),keys,'UniformOutput',false);
        changed=~isequal(getappdata(ax,'previewInputs'),sig);
        if changed
            setappdata(ax,'previewInputs',sig);
            strip=getappdata(ax,'scaleStrip');
            if ~isempty(strip) && isgraphics(strip), cla(strip); end
        end
    end

    function previewScale(ax,range,map)
        % A separate true-colour strip avoids resizing the image on each edit.
        strip=getappdata(ax,'scaleStrip');
        if isempty(strip) || ~isgraphics(strip)
            pos=get(ax,'Position');
            gap=.022; ht=.012;
            if isequal(ax,stackAx), gap=.085; ht=.055; end
            strip=axes('Parent',get(ax,'Parent'),'Units','normalized',...
                'Position',[pos(1) pos(2)-gap pos(3) ht],'Tag','previewColorbar');
            setappdata(ax,'scaleStrip',strip);
        end
        if range(1)==range(2)
            if range(1)==0, range=[-1 1]; else, range=sort([0 range(1)]); end
        end
        set(ax,'CLim',range);
        image(strip,reshape(map,1,[],3)); axis(strip,'off');
        set(strip,'Tag','previewColorbar');
        for jj=1:2
            align={'left','right'};
            text(strip,jj-1,-.15,sprintf('%.3g',range(jj)),'Units','normalized',...
                'HorizontalAlignment',align{jj},'VerticalAlignment','top','FontSize',7,'Color',muted);
        end
    end

    function refreshForm()
        previousPlot=get(0,'CurrentFigure');
        config=readForm();
        ns=get(sourceKind,'Value'); kind=get(maskKind,'Value');
        toggleFields({'Ns','sigma_o'},ns~=3);
        toggleFields({'sigma_i'},ns==2);
        vector=strcmp(config.imaging,'vector');
        toggleFields({'pol_deg'},vector && get(pol,'Value')==5);
        if vector, set(pol,'Enable','on'); else, set(pol,'Enable','off'); end
        toggleFields({'cd','length'},kind<=2);
        toggleFields({'holeX','holeY'},kind==3 || kind==4);
        toggleFields({'periods'},kind==1 || kind==4);
        toggleFields({'pitch'},kind<=2 || kind==4);
        toggleFields({'pitchX','countX'},kind==4);
        toggleFields({'offsetX','offsetY','rotation'},kind~=6);
        show(direction,kind<=2);
        angle=str2double(get(edits.rotation,'String'));
        choice=3;
        if angle==0, choice=1; elseif angle==90, choice=2; end
        set(direction,'Value',choice);
        show(ellipse,kind==3 || kind==4);
        show(rectTable,kind==5); show(addRect,kind==5); show(delRect,kind==5);
        show(maskImport,kind==6); show(maskInfo,kind==6);
        set(maskInfo,'String',{maskFile,'0–1 振幅矩阵，按网格最近邻采样'});
        show(sigmaGrid,ns~=3); show(sourceInfo,ns==3);
        set(sourceInfo,'String',sourceFile);
        if config.fullDevelopment
            set(fullDev,'String','计算全胶到达时间场');
        else
            set(fullDev,'String',sprintf('仅计算至 %.5g s    ·    勾选恢复全量',config.seconds));
        end
        updateSize(config);
        if activePage==4
            if previewChanged(stackAx,config,{'films','m'}), drawStack(config); end
            restorePlotTarget(fig,previousPlot);
            return
        elseif activePage==3
            config.incidentIndex=config.films(1,1);
            if previewChanged(waveAx,config,[objectiveKeys(config) {'incidentIndex'}])
                drawObjective(config);
            end
            restorePlotTarget(fig,previousPlot);
            return
        end
        sa=thumb{activePage,1}; ma=thumb{activePage,2};
        if previewChanged(sa,config,sourceKeys(config))
        try
            src=illumination(config);
            imagesc(sa,src.weights); axis(sa,'image'); axis(sa,'off');
            [vy,vx]=find(src.weights>0);
            step=max(1,ceil(numel(vx)/100));
            ii=1:step:numel(vx);
            len=max(1,numel(src.axis)/12);
            hold(sa,'on');
            dx=len*src.js(ii,1); dy=len*src.js(ii,2);
            if vector && ~strcmp(config.polarization,'unpolarized'), quiver(sa,vx(ii)-dx/2,vy(ii)-dy/2,dx,dy,0,'Color',[.17 .31 .61],'LineWidth',1); end
            hold(sa,'off');
            previewScale(sa,[0 max(src.weights(:))],lithoMap());
            title(sa,sprintf('权重 · %d 点',numel(vx)),'FontSize',9);
        catch
            cla(sa); axis(sa,'off'); title(sa,'请检查光源','FontSize',9);
        end
        end
        if previewChanged(ma,config,maskKeys(config))
        try
            mask=makeMask(config);
            imagesc(ma,mask,[0 1]); axis(ma,'image'); axis(ma,'off');
            previewScale(ma,[0 1],lithoMap());
            title(ma,'掩膜 · 振幅','FontSize',9);
        catch
            cla(ma); axis(ma,'off'); title(ma,'请检查掩膜','FontSize',9);
        end
        end
        restorePlotTarget(fig,previousPlot);
    end

    function updateSize(config)
        try
            layers=max(2,ceil(config.films(config.m,3)/config.dz));
            mib=config.N^2*(49*layers+8)/1024^2;
            if ~isempty(config.bulk_data)
                layers=size(config.bulk_data,1);
                mib=(config.N*(41*layers)+8*config.N^2)/1024^2;
                set(resources,'String',sprintf('导入截面 %d × %d · %.1f MiB · 跳过光学计算',layers,size(config.bulk_data,2),mib));
                return
            end
            assert(isfinite(mib) && mib>0);
            color=muted;
            if mib>=1024, color=[.72 .33 .05]; end
            set(resources,'String',sprintf('%d 层采样 · 主要体数据约 %.1f MiB，另需计算缓存 · 修改条件后请重新运行',layers,mib), ...
                'ForegroundColor',color);
        catch
            set(resources,'String','请检查膜层和采样参数');
        end
    end

    function drawObjective(config)
        try
            [u,v]=meshgrid(2*cellCenters(101)/101);
            disk=hypot(u,v)<=1;
            fc=config.NA/config.wavelength;
            [~,~,~,fringe,imported,focus,amp]=objective(config,u(disk)*fc,v(disk)*fc);
            wave=fringe+imported+focus;
            assert(all(isfinite(wave)) && all(isfinite(amp)));
            maps={wave,amp}; axs={waveAx,ampAx};
            names={sprintf('含离焦 PV %.3g λ',max(wave)-min(wave)),sprintf('振幅峰 %.3g',max(amp))};
            for j=1:2
                ax=axs{j}; values=maps{j};
                img=nan(size(u)); img(disk)=values;
                imagesc(ax,img,'AlphaData',double(disk)); axis(ax,'image'); axis(ax,'off');
                range=[min(values) max(values)];
                if j==2, range(1)=0; end
                previewScale(ax,range,lithoMap());
                title(ax,names{j},'FontSize',8);
            end
        catch
            cla(waveAx); cla(ampAx); title(waveAx,'检查物镜参数','FontSize',8);
        end
    end

    function drawStack(config)
        n=config.films(:,1); count=numel(n);
        cla(stackAx); axis(stackAx,'off');
        if isempty(n) || any(~isfinite(n) | n<=0), return; end
        t=(n-min(n))/max(eps,max(n)-min(n));
        ramp=lithoMap();
        colors=ramp(1+round(255*t),:);
        if min(n)==max(n), ramp=repmat(ramp(1,:),256,1); end
        previewScale(stackAx,[min(n) max(n)],ramp);
        d=max(0,config.films(:,3));
        edges=[0;cumsum(d)];
        total=edges(end);
        if ~isfinite(total) || total<=0, return; end
        set(stackAx,'YDir','reverse','XLim',[0 1],'YLim',[0 total]);
        for j=1:count
            if d(j)<=0, continue; end
            edge='none';
            if j==config.m, edge=[1 .5 .1]; end
            patch('Parent',stackAx,'XData',[0 1 1 0], ...
                'YData',edges(j)+[0 0 d(j) d(j)], ...
                'FaceColor',colors(j,:),'EdgeColor',edge,'LineWidth',2,'Tag',sprintf('layer%d',j));
            if d(j)/total>=.18
                color=ink; if colors(j,:)*[.299;.587;.114]<.5, color=[1 1 1]; end
                text(stackAx,.5,edges(j)+d(j)/2,sprintf('n %.4g',n(j)),'HorizontalAlignment','center','Color',color,'FontSize',8);
            end
        end
    end

    function setDirection(varargin)
        choice=get(direction,'Value');
        if choice<3
            set(edits.rotation,'String',num2str((choice-1)*90));
            dirty();
        else
            uicontrol(edits.rotation);
        end
    end

    function dirty(varargin)
        if busy, return; end
        refreshForm();
        if ~isempty(result) && ~isequal(readForm(),result.params)
            set(status,'String','参数已修改，右侧仍为上次运行结果');
        end
    end

    function preset(fullGrid)
        config = defaults(fullGrid);
        for key={'N','Ns','dx','dz'}
            set(edits.(key{1}),'String',num2str(config.(key{1})));
        end
        dirty();
    end

    function clearWave(varargin)
        set(zTable,'Data',zeros(37,1)); dirty();
    end

    function editRect(direction)
        a=get(rectTable,'Data');
        if direction>0
            a(end+1,:)=[0 0 800 800 1];
        elseif size(a,1)>1
            a(end,:)=[];
        end
        set(rectTable,'Data',a); dirty();
    end

    function waveFile(loadFile)
        if loadFile
            [file,folder]=uigetfile('*.txt','像差方阵 / waves');
            if isequal(file,0), return; end
            try
                a=readMatrix(fullfile(folder,file));
                assert(size(a,1)==size(a,2),'像差 TXT 需为方阵');
                waveData=a;
                set(waveInfo,'String',sprintf('%d × %d · %.4g 至 %.4g waves + Z',size(a,1),size(a,2),min(a(:)),max(a(:))));
            catch err
                set(status,'String',['导入失败 · ' err.message]); return
            end
        else
            waveData=[]; set(waveInfo,'String','方阵 / waves · 叠加 Z1–Z37');
        end
        dirty();
    end

    function bulkLabel()
        if isempty(bulkData)
            set(bulkInfo,'String','行从胶顶到胶底，列为横向点。按膜厚自动设置 N、dz，保留 dx。');
        else
            set(bulkInfo,'String',sprintf('已导入 %d × %d · 峰值 %.8g · 正交方向恒定，首层 T=0',size(bulkData,1),size(bulkData,2),max(bulkData(:))));
        end
    end

    function importBulk(loadFile)
        if loadFile
            [file,folder]=uigetfile({'*.txt;*.csv','仿真矩阵 TXT / CSV'});
            if isequal(file,0), return; end
            try
                a=readMatrix(fullfile(folder,file));
                cfg=readForm(); d=cfg.films(cfg.m,3);
                assert(min(size(a))>=2 && min(a(:))>=0 && isfinite(d) && d>0,'请设置胶厚并导入至少 2×2 的非负截面');
                checkInput(a,cfg.import_stage);
                set(edits.N,'String',num2str(size(a,2)));
                set(edits.dz,'String',num2str(d/size(a,1),17));
                set(edits.bulk_target,'String','0'); bulkData=a;
            catch err
                set(status,'String',err.message); return
            end
        else
            bulkData=[];
        end
        bulkLabel(); dirty();
    end

    function importFile(isSource)
        [file,folder]=uigetfile({'*.txt','TXT 矩阵'},'选择数值矩阵');
        if isequal(file,0), return; end
        try
            a=readMatrix(fullfile(folder,file));
            config=readForm();
            name=sprintf('%d × %d · %.4g 至 %.4g · %s',size(a,1),size(a,2),min(a(:)),max(a(:)),file);
            if isSource
                config.sourceType='txt'; config.sourceData=a;
                illumination(config);
                sourceData=a; sourceFile=name; set(sourceKind,'Value',3);
            else
                config.maskType='txt'; config.maskData=a;
                makeMask(config);
                maskData=a; maskFile=name; set(maskKind,'Value',6);
            end
            dirty();
        catch err
            set(status,'String',['导入失败 · ' err.message]);
        end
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

    function discardJob(varargin)
        if ~isempty(queue), delete(queue); queue=[]; end
        if ~isempty(job)
            pending=job; job=[];
            cancel(pending);
        end
    end

    function receiveProgress(update)
        if isgraphics(fig) && busy && ~cancelled
            set(status,'String',sprintf('%3.0f%%    %s',100*update{2},update{1}));
        end
    end

    function stopModel(varargin)
        cancelled=true;
        set(stopButton,'Enable','off');
        set(status,'String','正在中止…');
        if ~isempty(job)
            discardJob();
            set(status,'String','仿真已中止');
            unlockForm();
        end
    end

    function showProgress(msg,fraction)
        if ~ishandle(fig), error('LithoLab:closed','窗口已关闭'); end
        set(status,'String',sprintf('%3.0f%%    %s',100*fraction,msg));
        drawnow;
        if ~isgraphics(fig), error('LithoLab:closed','窗口已关闭'); end
        if cancelled, error('LithoLab:cancelled','仿真已中止'); end
    end

    function runModel(incremental)
        if busy, return; end
        busy = true;
        controls = findall(panel,'Type','uicontrol');
        set(controls,'Enable','off');
        cancelled=false; set(stopButton,'Enable','on');
        set(zTable,'ColumnEditable',false);
        set(rectTable,'ColumnEditable',false(1,5));
        set(films,'ColumnEditable',false(1,3));
        try
            config = readForm();
            prior=[]; updateNames={};
            if nargin>0 && incremental && ~isempty(result)
                prior=result; keys=fieldnames(config);
                updateNames=keys(~cellfun(@(k) isequal(config.(k),result.params.(k)),keys));
                if isempty(updateNames)
                    set(status,'String','参数未变化，沿用上次结果'); unlockForm(); return
                end
            end
            showProgress('准备计算',0);
            if exist('backgroundPool','file') || exist('backgroundPool','builtin')
                try
                    if exist('parallel.pool.DataQueue','class')
                        try
                            queue=parallel.pool.DataQueue;
                            afterEach(queue,@receiveProgress);
                        catch
                            % Background execution also works without progress messages.
                            queue=[];
                        end
                    end
                    job=parfeval(backgroundPool,@backgroundSimulation,1,config,prior,queue);
                    afterEach(job,@finishJob,0,'PassFuture',true);
                    return
                catch setupError
                    discardJob();
                    warning('LithoLab:background','后台不可用，改用前台计算。%s',setupError.message);
                end
            end
            next=simulate(config,prior,@showProgress);
            publish(next);
        catch err
            reportFailure(err);
        end
        unlockForm();
    end

    function finishJob(done)
        if ~isgraphics(fig) || isempty(job) || ~isequal(done,job), return; end
        job=[];
        if ~isempty(queue), delete(queue); queue=[]; end
        try
            publish(fetchOutputs(done));
        catch err
            reportFailure(err);
        end
        unlockForm();
    end

    function publish(next)
        if ~isgraphics(fig), return; end
        result=next;
        config=result.params;
        previousKey=items{get(selector,'Value'),1};
        items=stages();
        if strcmp(config.imaging,'scalar')
            items(ismember(items(:,1),{'jx','jy','jz','jones_zx','tp','rp'}),:)=[];
            items{strcmp(items(:,1),'ts'),2}='04   标量透射振幅（TE 近似）';
            items{strcmp(items(:,1),'rs'),2}='04   标量反射振幅（TE 近似）';
        elseif strcmp(config.polarization,'unpolarized')
            items(2:4,2)={'01   Ex 均方根';'01   Ey 均方根';'01   Ez 均方根'};
        end
        if ~isempty(config.bulk_data), items=items(ismember(items(:,1),fieldnames(result)),:); end
        selected=find(strcmp(items(:,1),previousKey),1);
        if isempty(selected), selected=1; end
        set(selector,'Value',1);
        set(selector,'String',items(:,2),'Value',selected);
        setappdata(fig,'result',result);
        if isempty(updateNames), cursor=[]; end
        redraw();
        if config.fullDevelopment, scope='全量'; else, scope=sprintf('限时 %.5g s',config.seconds); end
        if ~isempty(config.bulk_data)
            section='YZ'; if config.bulk_xz, section='XZ'; end
            set(status,'String',sprintf('导入 %s · 峰值 %.8g · %s · %.3f s',[config.import_stage ' ' section],max(config.bulk_data(:)),scope,result.elapsed));
        else
        set(status,'String',sprintf('%d × %d × %d    ·    %d 个光源点    ·    %s    ·    %s    ·    %.3f s', ...
            config.N,config.N,numel(result.z),nnz(result.source),scope,result.solver,result.timing.total));
        end
        if ~isempty(updateNames) && isempty(config.bulk_data)
            set(status,'String',sprintf('已修改 %s · 从%s更新 · %.3f s',strjoin(updateNames,', '),result.updateStage,result.timing.total));
        end
        if config.bulk_target>0
            set(status,'String',sprintf('体像归一化 %.7g × %.7g = %.7g',result.raw_bulk_peak,result.bulk_factor,config.bulk_target));
        end
    end

    function reportFailure(err)
        if ~isgraphics(fig), return; end
        if strcmp(err.identifier,'LithoLab:cancelled')
            set(status,'String','仿真已中止');
        else
            set(status,'String',['运行失败 · ' err.message]);
            warning('LithoLab:run','%s',err.message);
        end
    end

    function unlockForm()
        if ~isgraphics(fig), return; end
        set(controls,'Enable','on'); set(stopButton,'Enable','off');
        if get(imagingBox,'Value')==3, set(pol,'Enable','off'); end
        set(zTable,'ColumnEditable',true);
        set(rectTable,'ColumnEditable',true(1,5));
        set(films,'ColumnEditable',true(1,3));
        busy = false;
        if isempty(result), set([saveButton updateButton],'Enable','off'); end
    end

    function saveText(allViews)
        if isempty(result) || busy, return; end
        j=get(selector,'Value'); key=items{j,1};
        try
            if allViews
                [file,folder]=uiputfile('*.zip','完整仿真归档','litho_views.zip');
                if isequal(file,0), return; end
                set(status,'String','正在打包完整仿真结果…'); drawnow;
                path=exportZip(result,key,cursor,fullfile(folder,file));
            else
                v=makeViews(result,key,cursor);
                parts={'XY','X','Y'};
                if v.volume, parts={'XY','XZ','YZ'}; end
                part=listdlg('ListString',parts,'SelectionMode','single','PromptString','选择导出平面或剖面');
                if isempty(part), return; end
                [file,folder]=uiputfile('*.txt','导出当前 TXT',[key '_' parts{part} '.txt']);
                if isequal(file,0), return; end
                path=fullfile(folder,file);
                writePlane(path,v,key,items{j,3},part,parts{part});
            end
            set(status,'String',['已导出 ' path]);
        catch err
            set(status,'String',['导出失败 ' err.message]);
        end
    end

    function saveResult(varargin)
        if isempty(result) || busy, return; end
        [file,folder] = uiputfile('*.mat','保存仿真结果','litho_result.mat');
        if isequal(file,0), return; end
        try
            path=exportMat(result,fullfile(folder,file));
            set(status,'String',['已保存   ' path]);
        catch err
            set(status,'String',['保存失败   ' err.message]);
        end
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
        previousPlot=get(0,'CurrentFigure');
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
        if strcmp(key,'source') && strcmp(result.params.imaging,'vector') && ~strcmp(result.params.polarization,'unpolarized')
            [yy,xx]=find(result.source>0);
            take=1:max(1,ceil(numel(xx)/240)):numel(xx);
            ind=sub2ind(size(result.source),yy(take),xx(take));
            len=max(.08,1/max(1,numel(xy)-1));
            if numel(xy)>1, len=len*max(xy)*numel(xy)/(numel(xy)-1); end
            ux=len*result.jx(ind); uy=len*result.jy(ind);
            hold(mainAx,'on');
            quiver(mainAx,reshape(xy(xx(take)),[],1)-ux(:)/2, ...
                reshape(xy(yy(take)),[],1)-uy(:)/2,ux(:),uy(:),0, ...
                'Color',[.55 .38 .95],'LineWidth',1.2,'HitTest','off');
            hold(mainAx,'off');
        end
        mark(mainAx,px,py);
        xlabel(mainAx,['X / ' v.unit]); ylabel(mainAx,['Y / ' v.unit]);
        if strcmp(key,'arrival') && isfinite(result.timeLimit)
            unit='s · 灰色为未到达';
        end
        if strcmp(key,'air3d')
            unit=sprintf('%s · 离焦 %.5g nm',unit,result.air_defocus(cursor(3)));
        end
        if any(strcmp(key,{'air','air3d'}))
            if strcmp(result.params.imaging,'scalar'), unit=[unit ' · Abbe']; elseif strcmp(result.params.ez_mode,'A'), unit=[unit ' · A SPK']; else, unit=[unit ' · B SP']; end
        end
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
            if strcmp(key,'height')
                fits=cursorProfiles(result,cursor);
                drawFit(topAx,fits{1},'X'); drawFit(bottomAx,fits{2},'Y');
                setappdata(fig,'profileFits',fits);
            end
        end
        setappdata(fig,'cursor',cursor);
        restorePlotTarget(fig,previousPlot);
    end
end

function showImage(ax,x,y,a,limits,callback)
cla(ax);
if any(isnan(a(:)))
    % Draw unreached samples in grey even in renderers without AlphaData.
    palette = [lithoMap(); .78 .81 .86];
    index = 1+round(255*(a-limits(1))/diff(limits));
    index(isnan(a))=257;
    rgb = reshape(palette(index(:),:),[size(a),3]);
    im = image(ax,x,y,rgb);
else
    im = imagesc(ax,x,y,a);
end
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

function drawFit(ax,fit,label)
if isempty(fit)
    title(ax,[label ' · 无双侧轮廓或测量高度未覆盖']); return
end
for side=1:2
    line(ax,fit.walls(:,side),fit.levels,'Color',[0 .52 .42],'LineWidth',2);
    line(ax,fit.angle_points(side),fit.angle_height,'Color',[0 .52 .42],...
        'LineStyle','none','Marker','o');
end
kind='开口'; if fit.ridge, kind='胶线'; end
title(ax,{sprintf('%s · %s   左/右侧壁角 %.2f° / %.2f°',label,kind,fit.angles),...
    sprintf('CD %.4g nm (%.4g–%.4g nm) · 角度位置 %.4g nm',fit.mean_cd,fit.levels(1),fit.levels(end),fit.angle_height)},'FontSize',9);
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
map = jet(256);
end

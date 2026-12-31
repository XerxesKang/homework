function sections=checkSampling640()
% Optional output: 441-source YZ sections with coordinates, indexed as (z,y).
sections=struct();
% Check the scalar endpoint audit without changing LithoLab's grid defaults.
% Use the same 640-point mask for all wafer grids. Lines are invariant in X.
base=fileparts(fileparts(mfilename('fullpath')));
p=LithoLab('importsettings',fullfile(base,'examples','slitho-365nm-scalar-441.json'));
assert(strcmp(p.imaging,'scalar') && p.open_frame && ~p.relative_rc && ~p.bulk_target);
p.useMex=false;
fid=fopen(fullfile(base,'docs','sampling-640.csv'),'rt');
assert(fid>=0,'Missing sampling-640.csv');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
names=strsplit(fgetl(fid),',');
heights=dlmread(fullfile(base,'docs','sampling-640-heights.csv'),',',1,0);
profiles={'mid','start','end','both_step','both_count'};
count=0; err=0;
while true
    line=fgetl(fid);
    if ~ischar(line), break; end
    row=cell2struct(strsplit(line,','),names,2);
    p.sigma_grid=str2double(row.sources)==1257;
    y=linspace(str2double(row.y0_nm),str2double(row.y1_nm),str2double(row.ny));
    z=linspace(str2double(row.z0_nm),str2double(row.z1_nm),str2double(row.nz));
    [air,bulk,clearI]=section(p,y,z);
    if nargout && ~p.sigma_grid
        key=['Y_' row.y_grid '_Z_' row.z_grid];
        sections.(key)=struct('y',y,'z',z,'bulk',bulk.');
    end
    % Resume at exposure using the actual Z coordinates, not the import
    % dialog's cell-center convention. Only one copy along X is needed.
    q=p; q.N=numel(y); q.dx=y(2)-y(1); q.dz=z(2)-z(1);
    previous.params=q; previous.params.dose=0;
    previous.z=z; previous.x=y; previous.y=y;
    previous.bulk=reshape(bulk,numel(y),1,numel(z));
    r=LithoLab('simulate',q,previous);
    fit=LithoLab('fitprofile',y,r.height,ceil(numel(y)/2),z(end), ...
        p.cd_low_pct,p.cd_high_pct,p.angle_pct);
    if ~p.sigma_grid && strcmp(row.y_grid,'mid')
        if strcmp(row.z_grid,'mid'), mid=r; end
        j=find(strcmp(profiles,row.z_grid),1);
        assert(max(abs(y(:)-heights(:,1)))<1e-9);
        assert(max(abs(r.height-heights(:,j+1)))<1e-9);
    end
    if ~p.sigma_grid && strcmp(row.y_grid,'both_step') && strcmp(row.z_grid,'both_step')
        direct=r;
    end
    keys={'open_frame','air_max','bulk_max','bulk_min','latent_min','latent_max', ...
        'peb_min','peb_max','rate_max_nm_s', ...
        'earliest_last_plane_s','height_max_nm','cd_nm','left_deg','right_deg'};
    actual=[clearI max(air) max(bulk(:)) min(bulk(:)) min(r.latent(:)) max(r.latent(:)) ...
        min(r.peb(:)) max(r.peb(:)) max(r.rate(:)) ...
        min(r.arrival(:,1,end)) max(r.height) fit.mean_cd fit.angles];
    expected=cellfun(@(k) str2double(row.(k)),keys);
    [delta,idx]=max(abs(actual-expected));
    assert(all(isfinite(actual)) && delta<1e-8,'Mismatch: %s %s %s %s', ...
        row.sources,row.y_grid,row.z_grid,keys{idx});
    err=max(err,delta); count=count+1;
end
assert(count==26);
checkNodes(base,mid,direct);
fprintf('PASS  %d sampling cases, max absolute difference %.3g\n',count,err);
end

function [air,bulk,clearI]=section(p,y,z)
s=LithoLab('source',p);
mask=LithoLab('mask',p);
% All nonzero even orders vanish at 50 percent duty, orders beyond +/-4
% are outside the pupil. Keep even orders here to check the sampled mask.
k=-4:4;
coord=((1:p.N)-(p.N+1)/2)/p.N;
coeff=(exp(-2i*pi*k(:)*coord)*mask(:,1)).'/p.N;
q=p.wavelength*hypot(s.sx,s.sy+k/p.pitch)/p.mag;
keep=q<=p.NA*(1+1e-13);
amp=zeros(size(q));
amp(keep)=((1-(p.mag*q(keep)).^2)./(1-q(keep).^2)).^.25;
amp=amp.*sqrt(s.weights(s.weights>0));
clearI=sum(amp(:,k==0).^2);
amp=amp.*coeff/sqrt(clearI);
waves=exp(2i*pi*k(:)*y/(p.pitch*p.mag));
intensity=@(f) real(sum(conj(waves).*((f'*f)*waves),1));
air=intensity(amp);
film=LithoLab('film','s',asin(q(keep)),p.films,p.wavelength);
d=p.films(p.m,3); kz=film.kz(:,p.m);
down=amp(keep).*film.t(:,p.m);
up=down.*film.r(:,p.m);
bulk=zeros(numel(y),numel(z));
f=zeros(size(amp));
for j=1:numel(z)
    f(keep)=down.*exp(1i*kz*z(j))+up.*exp(1i*kz*(2*d-z(j)));
    bulk(:,j)=intensity(f).';
end
bulk=bulk*hypot(p.films(p.m,1),p.films(p.m,2));
end

function checkNodes(base,mid,direct)
% Switch from cell centers to nodes at three different stages. Feed the
% chosen section to the incremental solver and recompute only later stages.
fid=fopen(fullfile(base,'docs','sampling-640-nodes.csv'),'rt');
assert(fid>=0,'Missing sampling-640-nodes.csv');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
rows=textscan(fid,'%s%f%f%f%f%f%f','Delimiter',',','HeaderLines',1);
p=direct.params;
assert(numel(rows{1})==4);
for j=1:4
    stage=rows{1}{j};
    if strcmp(stage,'direct')
        r=direct;
    else
        v=squeeze(mid.(stage));
        a=v([1 1:end end],[1 1:end end]);
        nodes=(a(1:end-1,1:end-1)+a(1:end-1,2:end)+a(2:end,1:end-1)+a(2:end,2:end))/4;
        prev=struct('params',p,'z',direct.z,'x',direct.x,'y',direct.y);
        prev.(stage)=reshape(nodes,641,1,281);
        switch stage
            case 'latent', prev.params.diffusion=0;
            case 'peb', prev.params.exponent=1;
            case 'rate', prev.params.seconds=0; prev.peb=mid.peb;
        end
        r=LithoLab('simulate',p,prev);
    end
    fit=LithoLab('fitprofile',r.y,r.height,321,700,p.cd_low_pct,p.cd_high_pct,p.angle_pct);
    actual=[min(r.peb(:)) max(r.peb(:)) max(r.rate(:)) min(r.arrival(:,1,end)) fit.mean_cd fit.angles(1)];
    expected=cellfun(@(col) col(j),rows(2:end));
    assert(max(abs(actual-expected))<1e-8,'Rate grid mismatch: %s',stage);
end
disp('PASS  4 development grid checks (281 x 641)');
end

% All.m 鈥斺�� 鐢� picture/ 涓� 11 寮犲睆骞曠収鐗� OCR 骞堕�愯鏍℃牳鎭㈠
% 鍓� 10 寮犱负 total_physical_model\All.m锛�1鈥�555 琛岋級锛岀 11 寮犱负浣撳儚\All.m 鐨勬柊鐗� PEB 娈点��
% 宸插悎骞舵柊鐗� PEB 娈碉紝骞跺仛鏈�灏忎竴鑷存�у鐞嗭細FMM 缃戞牸鎸� nm 鎹㈢畻銆佸垹闄ら噸澶嶇殑
% gaussian_kernel_3d 瀹氫箟銆佺粺涓� yq_gp 澶у皬鍐欍��
% 鏈悎骞舵柊鐗� PEB 鐨勫墠 10 寮犵増鏈鍚岀洰褰� All_original.m銆�
%
% 鐢卞厜鐬冲嚱鏁伴噰鏍峰弽鎺ㄧ墿鍍忛潰
clear; clc;
tic;
% 鍏夋簮鏁版嵁
lambda = 365e-9;
N = 512;
% image
NA_obj_img = 0.9;
magni = 1/4;
R = 1/magni;
sigma_i = 0.5;
sigma_o = 0.8;
n_m = 1;
n_w = 1.0;
delta = 0;%-400e-9;
% 鍏夌灣灞炴��
dx_w = 20e-9;
dx_m = R*dx_w;
df = 1/dx_m/N;
fc_m = NA_obj_img/lambda/R;
fx_m = (-N/2:N/2-1)*df;
[FX_m,FY_m] = meshgrid(fx_m);
fc_w = fc_m*R;
fx_w = fx_m*R;
[FX_w,FY_w] = meshgrid(fx_w);
% source
fc_s = fc_m;
Ns = 41;
fx_s = linspace(-fc_s,fc_s,Ns);
fy_s = fx_s;
[FX_s,FY_s] = meshgrid(fx_s);
fre_source = double((hypot(FX_s,FY_s)<=fc_m*sigma_o) & (hypot(FX_s,FY_s)>=fc_m*sigma_i));
[rowIdx, colIdx] = find(fre_source == 1);
M = numel(rowIdx);
rowVals = fx_s(rowIdx);
colVals = fy_s(colIdx);
A = [rowVals',colVals',1/M*ones(M,1)];
% Pol
Jx_s = [1;0;0];%source,鐓ф槑绯荤粺鍑虹灣鍓嶇殑鍏ュ皠鐞兼柉, X鍋忔尟;
% 鎴棰戠巼婊ゆ尝
p_a = double((hypot(FX_m,FY_m)<=fc_m));
% 杈愬皠淇鍥犲瓙
RC = ((1-lambda^2*(FX_w.^2+FY_w.^2)*magni^2/n_m^2)./(1-lambda^2*(FX_w.^2+FY_w.^2)/n_w^2)).^0.25;
phase_defocus = 1/lambda*n_w*delta*(1-sqrt(1-(FX_w.*p_a*lambda/n_w).^2-(FY_w.*p_a*lambda/n_w).^2));
phase = phase_defocus;
% phase = phase_zernike + phase_defocus;
Pupil = p_a.*RC.*exp(1i*2*pi*phase);
% 澶氬眰鑶�
n_panbo = [1.0 0 Inf
    1.7200 0.0240 700
    1.6300 0.3100 200
    6.5220 2.7050 Inf];
n_total = n_panbo(:,1);
k_total = n_panbo(:,2);
d_total = n_panbo(:,3)*1e-9;
m = 2; % resist
dz = 10e-9;
Z = 0:dz:d_total(m);
% 娼滃儚
C = 0.008;
Does = 220;
% 鍏夌灣鍙嶆帹鎺╂ā闈�
x = (-N/2+1:N/2) * dx_m;
y = x;
[X,Y] = meshgrid(x,y);
px = 1600e-9;
py = 8000e-9;
N_p = 3;
tm = zeros(N);
mask_x = (mod(round(x/(px/2)), 2)==0) & (abs(x)<px*N_p/2);
mask_y = (y >= -py/2) & (y<=py/2);
rowMask = logical(mask_x)';
colMask = logical(mask_y);
tm(rowMask, colMask) = 1;

% Jones
% 鐗╅暅鍏ョ灣
[N11,N12,N13,N21,N22,N23,N31,N32,N33] = Jones_Polar_ex(FX_m.*p_a,FY_m.*p_a, lambda, n_w);
% 鐗╅暅鍑虹灣
[R11,R12,R13,R21,R22,R23,R31,R32,R33] = Jones_Polar_ex(FX_w.*p_a,FY_w.*p_a,lambda, n_w);
[Q11,Q12,Q13,Q21,Q22,Q23,Q31,Q32,Q33] = sp2xyz(FX_w.*p_a, FY_w.*p_a, lambda, n_total(m));
[P11,P12,P13,P21,P22,P23,P31,P32,P33] = sp2xyz_R(FX_w.*p_a, FY_w.*p_a, lambda, n_total(m));
[R_xy2sp11,R_xy2sp12,R_xy2sp21,R_xy2sp22] = xy2sp(FX_w.*p_a, FY_w.*p_a);
[R_sp2xy11,R_sp2xy12,R_sp2xy21,R_sp2xy22] = sp2xy(FX_w.*p_a, FY_w.*p_a);
[ts,rs,as,Thetas] = aerial_bulk('s', FX_w.*p_a, FY_w.*p_a, lambda, n_total, k_total, d_total, m);
[tp,rp,ap,Thetap] = aerial_bulk('p', FX_w.*p_a, FY_w.*p_a, lambda, n_total, k_total, d_total, m);
[Theta_o, Phi_o] = m2_angle(FX_w.*p_a, FY_w.*p_a, lambda, n_total(2));
% f = px*py*sinc(2*pi*FX*px/2).*sinc(FY*2*pi*py/2);
I_air = zeros(N);
I_bulk = zeros(N,N,length(Z));
I_latent = zeros(N,N,length(Z));
% I_PEB = zeros(N,N,length(Z));
number = 0;
for i=1:M
    fx = A(i,1);
    fy = A(i,2);
    Es = A(i,3);
    theta = asin(lambda*hypot(fx,fy));
    phi = atan2(fy,fx);
    % 鐓ф槑鍑虹灣
    Ill_ex = [sin(phi)^2 + cos(theta)*cos(phi)^2, -sin(phi)*cos(phi) + cos(theta)*cos(phi)*sin(phi), sin(theta)*cos(phi);
        -sin(phi)*cos(phi) + cos(theta)*cos(phi)*sin(phi), cos(phi)^2 + cos(theta)*sin(phi)^2, sin(theta)*sin(phi);
        -sin(theta)*cos(phi), -sin(theta)*sin(phi), cos(theta)];
    Js_s = Ill_ex * Jx_s;
    TX = fftshift(fft2(tm.*(Js_s(1)*exp(1i*2*pi*(fx*X+fy*Y)))));
    TY = fftshift(fft2(tm.*(Js_s(2)*exp(1i*2*pi*(fx*X+fy*Y)))));
    TZ = fftshift(fft2(tm.*(Js_s(3)*exp(1i*2*pi*(fx*X+fy*Y)))));
    % 鐗╅暅鍏ョ灣
    TJX = N11.*TX + N21.*TY + N31.*TZ;
    TJY = N12.*TX + N22.*TY + N32.*TZ;
    TJZ = N13.*TX + N23.*TY + N33.*TZ;
    PX = Pupil.*TJX;
    PY = Pupil.*TJY;
    PZ = Pupil.*TJZ;
    % 鐗╅暅鍑虹灣鍙樻崲
    PJX = R11.*PX + R12.*PY + R13.*PZ;
    PJY = R21.*PX + R22.*PY + R23.*PZ;
    PJZ = R31.*PX + R32.*PY + R33.*PZ;
    % 鍏夋簮姣忎釜绌洪棿棰戠巼鐨勫厜缁忚繃鎺╂ā琛嶅皠鍜岀墿闀滃厜鐬冲嚱鏁扮殑璋冨埗鍚庯紝鍏舵瘡涓灏勭骇娆＄殑鍏夐兘鍙互鍧囧寑鐓у皠鍦ㄥ儚闈紝鍏ㄩ儴琛嶅皠鍏変箣闂磋繘琛屽畬鍏ㄧ浉骞插共娑夈��
    EX = ifft2(ifftshift(PJX));
    EY = ifft2(ifftshift(PJY));
    EZ = ifft2(ifftshift(PJZ));
    % %
    I_air_x = Es*abs(EX).^2*n_w;
    I_air_y = Es*abs(EY).^2*n_w;
    I_air_z = Es*abs(EZ).^2*n_w;
    I_air = I_air + I_air_x + I_air_y + I_air_z;
    PS = R_xy2sp11.*PX + R_xy2sp12.*PY;
    PP = R_xy2sp21.*PX + R_xy2sp22.*PY;
    sample = 1;
    for j = Z
        PBS_I = PS.*ts.*exp(1i*2*pi*(n_total(m)+k_total(m)*1i)*j*cos(Thetas)/lambda);
        PBS_R = PS.*ts.*rs.*as.^2.*exp(-1i*2*pi*(n_total(m)+k_total(m)*1i)*j*cos(Thetas)/lambda);
        PBP_I = PP.*tp.*exp(1i*2*pi*(n_total(m)+k_total(m)*1i)*j*cos(Thetap)/lambda);
        PBP_R = -PP.*tp.*rp.*ap.^2.*exp(-1i*2*pi*(n_total(m)+k_total(m)*1i)*j*cos(Thetap)/lambda);
        % 甯冮瞾鏂壒瑙掑乏鍙崇浉浣嶅樊涓簆i锛屽彲浠ヨ�冭檻淇鎴栬�呮牴鎹厜鍒昏兌澶氬眰鑶滅殑鎶樺皠鐜囪繘琛屽垽瀹氭槸鍚﹂渶瑕佷慨姝ｃ��
        PBX = Q11.*PBS_I + Q12.*PBP_I + P11.*PBS_R + P12.*PBP_R;
        PBY = Q21.*PBS_I + Q22.*PBP_I + P21.*PBS_R + P22.*PBP_R;
        PBZ = Q31.*PBS_I + Q32.*PBP_I + P31.*PBS_R + P32.*PBP_R;
        EBX = ifft2(ifftshift(PBX));
        EBY = ifft2(ifftshift(PBY));
        EBZ = ifft2(ifftshift(PBZ));
        I_bulk_x = Es*abs(EBX).^2*abs(n_total(m)+k_total(m)*1i);
        I_bulk_y = Es*abs(EBY).^2*abs(n_total(m)+k_total(m)*1i);
        I_bulk_z = Es*abs(EBZ).^2*abs(n_total(m)+k_total(m)*1i);
        I_bulk(:,:,sample) = I_bulk(:,:,sample) + I_bulk_x + I_bulk_y + I_bulk_z;
        I_latent(:,:,sample) = exp(-C*Does*I_bulk(:,:,sample));
        sample = sample + 1;
    end
    number = number + 1;
end
% PEB
sigma_iso = 36.2;
dy_w = dx_w;
dd = [dx_w,dy_w,dz]*1e9;   % 鎹㈢畻鍒� nm锛屼笌 sigma_iso 涓�鑷�
% 楂樻柉鏍稿昂瀵革紙寤鸿涓� sigma 鐨� 6 鍊嶄互涓婏紝浠ヤ繚璇佹埅鏂宸彲蹇界暐锛夛紝绂绘暎閲囨牱闂撮殧涓虹綉鏍煎昂瀵�
sigma_scale = sigma_iso./dd;
kernel_size = 2*ceil(3*sigma_scale) + 1;
G = gaussian_kernel_3d(sigma_scale, kernel_size);

I_PEB = imfilter(I_latent, G, 'symmetric', 'conv'); % replicate circular symmetric
R_max = 115.6;
R_min = 0.036;
m_th_notch = 0.65;
n = 1.97;
n_notch = 20.67;
S = 201.6;
a = ((n_notch+1)/(n_notch-1))*(1-m_th_notch)^n_notch;
rate = R_max * (1-I_PEB).^n .* (((a+1)*(1-I_PEB).^n_notch)./(a+(1-I_PEB).^n_notch)) + R_min * (S./S.^I_PEB);
tStart = tic;
% ================ 0. 鍙傛暟锛堟寜瀹為檯宸ヨ壓淇敼锛� ================
pixel_nm = dx_w*1e9;      % xy 鏂瑰悜浣撶礌灏哄 (nm)
dz_nm = dz*1e9;           % z 鏂瑰悜浣撶礌灏哄 (nm)
tDev = 60;                % 鏄惧奖鏃堕棿 (s)
verbose = true;
xg = (0:N-1)*pixel_nm; yg = (0:N-1)*pixel_nm; zg = (0:length(Z)-1)*dz_nm;
resist = true(N, N, length(Z));

if any(rate(resist) <= 0)
    error('rate 鍦ㄥ厜鍒昏兌鍐呭繀椤诲叏閮ㄤ负姝ｃ��');
end
fprintf('缃戞牸: %d x %d x %d, 浣撶礌 %g x %g x %g nm^3, 鑳朵綋绱� %d\n', ...
    N, N, length(Z), pixel_nm, pixel_nm, dz_nm, nnz(resist));
% =============== 2. 3D FMM 姹傝В鍒拌揪鏃堕棿鍦� ==============
T = fmm3d_develop(resist, rate, [pixel_nm pixel_nm dz_nm], verbose);
T(~resist) = NaN;
fprintf('FMM 瀹屾垚锛岀敤鏃� %.1f s\n', toc(tStart));

thesis = 700;
range = 1 - [0.15, 0.05];
L_S = 1;
Mask_CD = [1600, 8000];
R = 4;
Mask_shift = [0, 0];
EL = 0.1;


%% 瀛愬嚱鏁�
function [x,y] = smooth_profile(profile)
[nRow, nCol] = size(profile);
x = 1:nCol;
y = nan(1, nCol);
for j = 1:nCol
    r = find(profile(:, j), 1, 'first')-1;
    if ~isempty(r)
        y(j) = r;
    else
        y(j) = nRow;
    end
end
end

function [yq_gp, gprMdl] = nihequxian(x_index, y_index, BW, dz, s)
% 杈撳叆鍥惧舰锛屾嫙鍚堟洸绾匡紝杩斿洖鏇茬嚎鍙傛暟
xq = linspace(y_index(1),y_index(end),(length(y_index)-1)*dz+1);
% 鎻愬彇鍏夊埢鑳惰竟缂樻暟鍊�: y_index, rows;绛夋晥涓烘í绾靛潗鏍�
rows = nan(numel(y_index), 1);
for k = 1:numel(y_index)
    if strcmp(s, 'left')
        idx = find(BW(y_index(k), x_index) == 0, 1, 'first'); % 鏈�鍚庝竴涓�0鐨勮鍙�
    else
        idx = find(BW(y_index(k), x_index) == 0, 1, 'last');
    end
    if ~isempty(idx)
        rows(k) = idx + x_index(1) - 1;
    else
        rows(k) = x_index(end);       % 璇ュ垪鏃�0鍒欎繚鎸丯aN
    end
end
% 楂樻柉杩囩▼鐐规彃鍊�
gprMdl = fitrgp(y_index', rows, ...
    'KernelFunction', 'squaredexponential', ...
    'FitMethod', 'exact', ...
    'PredictMethod', 'exact', ...
    'Sigma', 1e-2, ...
    'SigmaLowerBound', 1e-8);
[yq_gp, ysd] = predict(gprMdl, xq');


% plot(rows, x_index, 'o')
% plot(yq_pchip, xq, 's')
plot(yq_gp, xq, 'LineWidth', 1, 'Color', 'r');
end

function T = fmm3d_develop(resist, rate, h, verbose)
% 涓夌淮蹇�熸帹杩涙硶: |grad T| = 1/R, 椤堕儴鏁撮潰涓烘簮
[nx, ny, nz] = size(resist);
dx = h(1); dy = h(2); dz = h(3);
mask = logical(resist);
state = zeros(nx, ny, nz, 'uint8');   % 0=far 1=narrow 2=frozen
T = inf(nx, ny, nz);

% 婧愰潰: 鏈�椤跺眰鍚兌鐨剒灞傦紝鏁村眰鑳朵綋绱� T=0
srcZ = 1;
for k = 1:nz
    if any(mask(:,:,k)), srcZ = k; break; end
end
seed = false(nx, ny, nz);
seed(:,:,srcZ) = mask(:,:,srcZ);
if ~any(seed(:)), error('椤堕潰娌℃湁鍙樉褰卞厜鍒昏兌銆�'); end
T(seed) = 0;
state(seed) = 2;
frozen = nnz(seed);
total = nnz(mask);

% 浜屽弶鏈�灏忓爢锛堥敭=鍒拌揪鏃堕棿锛�
totalBand = max(total, 1);
hKey = zeros(totalBand, 1);
hNode = zeros(totalBand, 1, 'int32');
hPos = zeros(nx, ny, nz, 'int32');
hSize = 0;

% 鍒濆绐勫甫锛氬喕缁撴簮鐐圭殑鏈喕缁撹兌閭诲眳
idx = find(seed);
for n = 1:numel(idx)
    [i, j, k] = ind2sub([nx ny nz], idx(n));
    nb = [i-1 j k; i+1 j k; i j-1 k; i j+1 k; i j k-1; i j k+1];
    for m = 1:6
        [T, state, hKey, hNode, hPos, hSize] = relax( ...
            T, state, hKey, hNode, hPos, hSize, mask, rate, ...
            nb(m,1), nb(m,2), nb(m,3), nx, ny, nz, dx, dy, dz);
    end
end
if verbose
    fprintf('FMM: 鍐荤粨婧� %d, 鍒濆绐勫甫 %d\n', frozen, hSize);
end

% 涓诲惊鐜�
while hSize > 0
    [id, hKey, hNode, hPos, hSize] = heap_pop(hKey, hNode, hPos, hSize);
    [i, j, k] = id2sub(id, nx, ny);
    if state(i,j,k) == 2, continue; end    % 鎯版�у垹闄よ繃鏈熷爢椤�
    state(i,j,k) = 2;
    frozen = frozen + 1;
    if verbose && mod(frozen, 500000) == 0
        fprintf('  宸插喕缁� %d / %d (%.0f%%)\n', frozen, total, 100*frozen/total);
    end
    nb = [i-1 j k; i+1 j k; i j-1 k; i j+1 k; i j k-1; i j k+1];
    for m = 1:6
        [T, state, hKey, hNode, hPos, hSize] = relax( ...
            T, state, hKey, hNode, hPos, hSize, mask, rate, ...
            nb(m,1), nb(m,2), nb(m,3), nx, ny, nz, dx, dy, dz);
    end
end
end

%% ------------------------------------------------------------------------
function [T, state, hKey, hNode, hPos, hSize] = relax( ...
    T, state, hKey, hNode, hPos, hSize, mask, rate, a, b, c, nx, ny, nz, dx, dy, dz)
% 灏濊瘯鐢ㄥ喕缁撻偦灞呮洿鏂� (a,b,c)
if a < 1 || a > nx || b < 1 || b > ny || c < 1 || c > nz, return; end
if ~mask(a,b,c) || state(a,b,c) == 2, return; end
tNew = solve_upwind(T, mask, rate, a, b, c, dx, dy, dz);
if tNew < T(a,b,c)
    T(a,b,c) = tNew;
    if state(a,b,c) == 0
        state(a,b,c) = 1;
        [hKey, hNode, hPos, hSize] = heap_push(hKey, hNode, hPos, hSize, ...
            sub2id(a, b, c, nx, ny), tNew);
    else
        [hKey, hNode, hPos] = heap_decrease(hKey, hNode, hPos, ...
            sub2id(a, b, c, nx, ny), tNew);
    end
end
end

%% ------------------------------------------------------------------------
function t = solve_upwind(T, mask, rate, i, j, k, dx, dy, dz)
% Godunov 杩庨绂绘暎 |grad T| = 1/R 鐨勫眬閮ㄨВ
nx = size(T, 1); ny = size(T, 2); nz = size(T, 3);
F = 1 / rate(i, j, k);

% 鍚勮酱鍚戝凡鍐荤粨閭诲眳鐨勬渶灏忔椂闂�
px = inf; py = inf; pz = inf;
if i > 1 && mask(i-1,j,k) && T(i-1,j,k) < px, px = T(i-1,j,k); end
if i < nx && mask(i+1,j,k) && T(i+1,j,k) < px, px = T(i+1,j,k); end
if j > 1 && mask(i,j-1,k) && T(i,j-1,k) < py, py = T(i,j-1,k); end
if j < ny && mask(i,j+1,k) && T(i,j+1,k) < py, py = T(i,j+1,k); end
if k > 1 && mask(i,j,k-1) && T(i,j,k-1) < pz, pz = T(i,j,k-1); end
if k < nz && mask(i,j,k+1) && T(i,j,k+1) < pz, pz = T(i,j,k+1); end

p = [px py pz];
h = [dx dy dz];
[d, ~] = sortrows([p(:) h(:)], 1);  % 鎸夐偦灞呮椂闂村崌搴�
p = d(:,1);
h = d(:,2);

% 渚濇灏濊瘯 1 涓� / 2 涓� / 3 涓渶蹇柟鍚戝弬涓�
a = 1/h(1)^2;
b = -2*p(1)/h(1)^2;
c = p(1)^2/h(1)^2 - F^2;
disc = b^2 - 4*a*c;
if disc >= 0
    t = (-b + sqrt(disc)) / (2*a);
    if t <= p(2), return; end
end

a = a + 1/h(2)^2;
b = b - 2*p(2)/h(2)^2;
c = c + p(2)^2/h(2)^2;
disc = b^2 - 4*a*c;
if disc >= 0
    t = (-b + sqrt(disc)) / (2*a);
    if t <= p(3), return; end
end

a = a + 1/h(3)^2;
b = b - 2*p(3)/h(3)^2;
c = c + p(3)^2/h(3)^2;
t = (-b + sqrt(b^2 - 4*a*c)) / (2*a);
end

function id = sub2id(i, j, k, nx, ny)
id = int32(i) + int32(j-1)*int32(nx) + int32(k-1)*int32(nx)*int32(ny);
end

function [i, j, k] = id2sub(id, nx, ny)
r = double(id) - 1;
i = mod(r, nx) + 1;
j = mod(floor(r / nx), ny) + 1;
k = floor(r / (nx*ny)) + 1;
end

function [hKey, hNode, hPos, hSize] = heap_push(hKey, hNode, hPos, hSize, id, key)
hSize = hSize + 1;
hKey(hSize) = key;
hNode(hSize) = id;
hPos(id) = int32(hSize);
c = hSize;
while c > 1
    p = floor(c/2);
    if hKey(p) <= hKey(c), break; end
    tmpK = hKey(p); hKey(p) = hKey(c); hKey(c) = tmpK;
    tmpN = hNode(p); hNode(p) = hNode(c); hNode(c) = tmpN;
    hPos(hNode(p)) = int32(p);
    hPos(hNode(c)) = int32(c);
    c = p;
end
end

function [id, hKey, hNode, hPos, hSize] = heap_pop(hKey, hNode, hPos, hSize)
id = hNode(1);
lastId = hNode(hSize);
hSize = hSize - 1;
hPos(id) = int32(0);
if hSize >= 1
    hNode(1) = lastId;
    hKey(1) = hKey(hSize+1);
    hPos(lastId) = int32(1);
    c = 1;
    while true
        l = 2*c; r = l + 1; m = c;
        if l <= hSize && hKey(l) < hKey(m), m = l; end
        if r <= hSize && hKey(r) < hKey(m), m = r; end
        if m == c, break; end
        tmpK = hKey(m); hKey(m) = hKey(c); hKey(c) = tmpK;
        tmpN = hNode(m); hNode(m) = hNode(c); hNode(c) = tmpN;
        hPos(hNode(m)) = int32(m);
        hPos(hNode(c)) = int32(c);
        c = m;
    end
end
end

function [hKey, hNode, hPos] = heap_decrease(hKey, hNode, hPos, id, key)
c = double(hPos(id));
if c == 0, return; end
hKey(c) = key;
while c > 1
    p = floor(c/2);
    if hKey(p) <= hKey(c), break; end
    tmpK = hKey(p); hKey(p) = hKey(c); hKey(c) = tmpK;
    tmpN = hNode(p); hNode(p) = hNode(c); hNode(c) = tmpN;
    hPos(hNode(p)) = int32(p);
    hPos(hNode(c)) = int32(c);
    c = p;
end
end

% --------------------------------------------------------------
function [resist, rate, xg, yg, zg] = make_demo_data()
% 鐢熸垚婕旂ず鏁版嵁: 鑳跺帤 67 灞�, 搴曢儴 4 灞傚熀搴�:
% 鏇濆厜鍥炬涓哄瓧姣� "H" + 鍦嗙洏, 閫熺巼闅忔繁搴︽寚鏁拌“鍑�
nx = 512; ny = 512; nz = 71;
pixel = 20; dz = 10;                % nm

resist = true(nx, ny, nz);
resist(:, :, 68:71) = false;        % 鍩哄簳涓嶅彲鏄惧奖

% 鏇濆厜鍓傞噺鍥炬
[X, Y] = ndgrid(1:nx, 1:ny);
pat = false(nx, ny);
pat = pat | (X>=150 & X<=200 & Y>=150 & Y<=360);   % 绔栨潯 1
pat = pat | (X>=312 & X<=362 & Y>=150 & Y<=360);   % 绔栨潯 2
pat = pat | (X>=150 & X<=362 & Y>=240 & Y<=290);   % 妯
pat = pat | ((X-430).^2 + (Y-430).^2 <= 60^2);     % 鍦嗙洏

depth = reshape(1:nz, 1, 1, nz);
dose = double(pat) .* exp(-(depth-1)/30);         % 娣卞害琛板噺
rate = 2 * (1 + 24 * dose);                       % 2 ~ 50 nm/s

xg = ((1:nx)-0.5)*pixel;
yg = ((1:ny)-0.5)*pixel;
zg = ((1:nz)-0.5)*dz;
fprintf('婕旂ず鏁版嵁: 鍥炬鍖洪�熺巼绾� %.0f nm/s, 闈炲浘妗堝尯 %.0f nm/s\n', ...
    2*(1+24*exp(0)), 2);
end

function G = gaussian_kernel_3d(sigma, ksize)
half = (ksize-1)/2;
[x,y,z] = ndgrid(-half(1):half(1), -half(2):half(2), -half(3):half(3));
% G = exp(-(x.^2 + y.^2 + z.^2)/(2*sigma^2));
G = exp(-(x.^2)/(2*sigma(1)^2)) .* exp(-(y.^2)/(2*sigma(2)^2)) .* exp(-(z.^2)/(2*sigma(3)^2));
G = G / sum(G(:));
end

function [t,r,a,Theta] = aerial_bulk(polarization, FX, FY, lambda, n_total, k_total, d_total, m)
theta = asin(lambda*hypot(FX,FY)/n_total(1));
[t,r,a,Theta] = E_trans_coeff_eff(polarization, theta, n_total, k_total, d_total, m, lambda);
end

function [R11,R12,R13,R21,R22,R23,R31,R32,R33] = sp2xyz_R(FX, FY, lambda, n)
N = length(FX);
Theta = pi - asin(lambda*hypot(FX,FY)/n);
Phi = atan2(FY,FX);

R11 = -sin(Phi);
R12 = -cos(Theta).*cos(Phi);
R13 = sin(Theta).*cos(Phi);
R21 = cos(Phi);
R22 = -cos(Theta).*sin(Phi);
R23 = sin(Theta).*sin(Phi);
R31 = zeros(N);
R32 = sin(Theta);
R33 = cos(Theta);
end

function [R11,R12,R13,R21,R22,R23,R31,R32,R33] = sp2xyz(FX, FY, lambda, n)
N = length(FX);
Theta = asin(lambda*hypot(FX,FY)/n);
Phi = atan2(FY,FX);

R11 = -sin(Phi);
R12 = -cos(Theta).*cos(Phi);
R13 = sin(Theta).*cos(Phi);
R21 = cos(Phi);
R22 = -cos(Theta).*sin(Phi);
R23 = sin(Theta).*sin(Phi);
R31 = zeros(N);
R32 = sin(Theta);
R33 = cos(Theta);
end

function [R11,R12,R13,R21,R22,R23,R31,R32,R33] = xyz2sp(FX, FY, lambda, n)
N = length(FX);
Theta = asin(lambda*hypot(FX,FY)/n);
Phi = atan2(FY,FX);
R11 = -sin(Phi);
R12 = cos(Phi);
R13 = zeros(N);
R21 = -cos(Theta).*cos(Phi);
R22 = -cos(Theta).*sin(Phi);
R23 = sin(Theta);
R31 = sin(Theta).*cos(Phi);
R32 = sin(Theta).*sin(Phi);
R33 = cos(Theta);
end

function [Theta, Phi] = m2_angle(FX, FY, lambda, n)
Theta = asin(lambda*hypot(FX,FY)/n);
Phi = atan2(FY,FX);
end

function [R11,R12,R21,R22] = xy2sp(FX, FY)
Phi = atan2(FY,FX);
R11 = -sin(Phi);
R12 = cos(Phi);
R21 = -cos(Phi);
R22 = -sin(Phi);
end

function [R11,R12,R21,R22] = sp2xy(FX, FY)
Phi = atan2(FY,FX);
R11 = -sin(Phi);
R12 = -cos(Phi);
R21 = cos(Phi);
R22 = -sin(Phi);
end

function g = gaussian1d(sigma, k)
if nargin < 2, k = 2*ceil(3*sigma) + 1; end
x = -(k-1)/2 : (k-1)/2;
g = exp(-x.^2 / (2*sigma^2));
g = g / sum(g);            % 褰掍竴鍖栵紝淇濊瘉 DC 澧炵泭 = 1
end

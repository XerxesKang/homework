function stats=checkOriginalAir()
% Compare All.m lines 11-86,95,99-133 against the SPK workbench.
% Only aerial imaging is tested. Minimize downstream depth and development work.
p=LithoLab('full'); p.length=8000; p.periods=3; p.polarization='x';
p.dz=350; p.seconds=0; p.fullDevelopment=false; p.useMex=false;
r=LithoLab('simulate',p);
[raw,mask0,count]=referenceAir(false);
[matched,mask1,count1]=referenceAir(true);
fprintf('Sources %d / %d / %d, openings %d / %d / %d\n',count,count1,nnz(r.source),nnz(mask0),nnz(mask1),nnz(r.mask));
assert(isequal(mask1,r.mask) && count1==nnz(r.source));
stats=[compare('original indices',raw,r.air);compare('matched grid',matched,r.air)];
% Isolate rasterization: use the original binary mask in the current engine.
% The origin offset adds a constant phase per incoherent source only.
p.maskType='txt'; p.maskData=mask0;
legacy=LithoLab('simulate',p);
assert(isequal(legacy.mask,mask0));
stats(3,:)=compare('original raster',raw,legacy.air);
assert(all(stats(2:3,3)<1e-11));
end

function row=compare(label,a,b)
d=a-b;
row=[max(a(:)),max(b(:)),max(abs(d(:))),sqrt(mean(d(:).^2)),norm(d(:))/norm(a(:))];
fprintf('%s: original %.16g current %.16g maxAbs %.6g RMSE %.6g relativeL2 %.6g\n',label,row);
end

function [I_air,tm,M]=referenceAir(centered)
% Original SI units, frequency grid, annular source and finite mask.
lambda = 365e-9;
N = 512;
NA_obj_img = 0.9;
magni = 1/4;
R = 1/magni;
sigma_i = 0.5;
sigma_o = 0.8;
n_m = 1;
n_w = 1.0;
delta = 0;
dx_w = 20e-9;
dx_m = R*dx_w;
df = 1/dx_m/N;
fc_m = NA_obj_img/lambda/R;
fx_m = (-N/2:N/2-1)*df;
[FX_m,FY_m] = meshgrid(fx_m);
fc_w = fc_m*R;
fx_w = fx_m*R;
[FX_w,FY_w] = meshgrid(fx_w);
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
Jx_s = [1;0;0];
p_a = double((hypot(FX_m,FY_m)<=fc_m));
RC = ((1-lambda^2*(FX_w.^2+FY_w.^2)*magni^2/n_m^2)./(1-lambda^2*(FX_w.^2+FY_w.^2)/n_w^2)).^0.25;
phase_defocus = 1/lambda*n_w*delta*(1-sqrt(1-(FX_w.*p_a*lambda/n_w).^2-(FY_w.*p_a*lambda/n_w).^2));
phase = phase_defocus;
Pupil = p_a.*RC.*exp(1i*2*pi*phase);
x = (-N/2+1:N/2) * dx_m;
if centered, x=((-N/2:N/2-1)+0.5)*dx_m; end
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
[N11,N12,N13,N21,N22,N23,N31,N32,N33] = Jones_Polar_ex(FX_m.*p_a,FY_m.*p_a, lambda, n_w);
[R11,R12,R13,R21,R22,R23,R31,R32,R33] = Jones_Polar_ex(FX_w.*p_a,FY_w.*p_a,lambda, n_w);
I_air = zeros(N);
for i=1:M
    fx = A(i,1);
    fy = A(i,2);
    Es = A(i,3);
    theta = asin(lambda*hypot(fx,fy));
    phi = atan2(fy,fx);
    Ill_ex = [sin(phi)^2 + cos(theta)*cos(phi)^2, -sin(phi)*cos(phi) + cos(theta)*cos(phi)*sin(phi), sin(theta)*cos(phi);
        -sin(phi)*cos(phi) + cos(theta)*cos(phi)*sin(phi), cos(phi)^2 + cos(theta)*sin(phi)^2, sin(theta)*sin(phi);
        -sin(theta)*cos(phi), -sin(theta)*sin(phi), cos(theta)];
    Js_s = Ill_ex * Jx_s;
    TX = fftshift(fft2(tm.*(Js_s(1)*exp(1i*2*pi*(fx*X+fy*Y)))));
    TY = fftshift(fft2(tm.*(Js_s(2)*exp(1i*2*pi*(fx*X+fy*Y)))));
    TZ = fftshift(fft2(tm.*(Js_s(3)*exp(1i*2*pi*(fx*X+fy*Y)))));
    TJX = N11.*TX + N21.*TY + N31.*TZ;
    TJY = N12.*TX + N22.*TY + N32.*TZ;
    TJZ = N13.*TX + N23.*TY + N33.*TZ;
    PX = Pupil.*TJX;
    PY = Pupil.*TJY;
    PZ = Pupil.*TJZ;
    PJX = R11.*PX + R12.*PY + R13.*PZ;
    PJY = R21.*PX + R22.*PY + R23.*PZ;
    PJZ = R31.*PX + R32.*PY + R33.*PZ;
    EX = ifft2(ifftshift(PJX));
    EY = ifft2(ifftshift(PJY));
    EZ = ifft2(ifftshift(PJZ));
    I_air_x = Es*abs(EX).^2*n_w;
    I_air_y = Es*abs(EY).^2*n_w;
    I_air_z = Es*abs(EZ).^2*n_w;
    I_air = I_air + I_air_x + I_air_y + I_air_z;
end
end

function [A,B,C,D,E,F,G,H,I]=Jones_Polar_ex(fx,fy,w,n)
% Missing in All.m. Expand its explicit Ill_ex (107-109) independently.
theta=asin(w*hypot(fx,fy)/n); phi=atan2(fy,fx);
c=cos(theta); s=sin(theta); u=cos(phi); v=sin(phi);
A=v.^2+c.*u.^2; B=(c-1).*u.*v; C=s.*u;
D=B; E=u.^2+c.*v.^2; F=s.*v;
G=-C; H=-F; I=c;
end

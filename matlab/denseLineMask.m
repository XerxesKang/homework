function [t,u,fftGrid,mask2D] = denseLineMask(p)
% DENSELINEMASK 生成无限长密集线的二元振幅掩模，无需 LithoLab 或工具箱。
%   [t,u] = denseLineMask();               % 默认 240 点、3 个周期
%   [t,u,g,M] = denseLineMask(struct('rotation',90,'invert',false));
%   stairs(u,t); ylim([-0.1 1.1]); xlabel('Mask coordinate (nm)')
%
% p 可传入部分字段，也可使用 LithoLab 的一维密集线参数结构体。
%   N, dx, mag       晶圆采样数、晶圆步长 (nm)、成像倍率
%   cd, pitch        掩模侧线宽、周期 (nm)，cd=0 表示半周期
%   rotation         线条相对 X 轴的角度 (度)，0 为水平线，90 为竖线
%   offsetX, offsetY 掩模侧图案平移量 (nm)
%   invert, periods  true 为暗线，false 为亮线，重复数 0 表示无限重复
% t 为沿线条法向的 N×1 透射振幅，u 为对应的掩模侧格心坐标 (nm)。
% fftGrid.t、fftGrid.u、fftGrid.span 为一维 FFT 的输入、坐标、窗口宽度。
% mask2D 为可选的 N×N 预览，行列分别对应 Y、X，坐标均为 u。

if nargin==0, p=struct(); end
assert(isstruct(p) && isscalar(p),'请传入标量参数结构体');
defaults=struct('N',240,'dx',20,'mag',0.25,'cd',0,'pitch',6400, ...
    'rotation',0,'offsetX',0,'offsetY',0,'invert',true,'periods',0,'length',0);
for name=fieldnames(defaults).'
    key=name{1};
    if ~isfield(p,key), p.(key)=defaults.(key); end
    validateattributes(p.(key),{'numeric','logical'},{'scalar','real','finite'},mfilename,key);
    p.(key)=double(p.(key));
end
assert(p.N>=1 && fix(p.N)==p.N && p.dx>0 && p.mag>0,'检查采样数、步长和倍率');
assert(p.pitch>0 && p.cd>=0 && p.cd<=p.pitch,'周期须为正，线宽须在 0 到周期之间');
assert(p.periods>=0 && fix(p.periods)==p.periods,'重复数须为非负整数');
assert(p.length==0,'一维模型要求线条无限长，请设置 length=0');
assert(p.invert==0 || p.invert==1,'invert 须为 true 或 false');
if p.cd==0, p.cd=p.pitch/2; end

% 线条法向为 (-sin(theta), cos(theta))，沿线平移不改变无限长线条。
normal=[-sind(p.rotation),cosd(p.rotation)];
offset=normal*[p.offsetX;p.offsetY];
u=((0:p.N-1).'-(p.N-1)/2)*p.dx/p.mag;
t=transmission(u-offset);

if nargout>=3
    % 与 LithoLab 的 orderImage 一致。无限重复且能容纳完整周期时只采一个周期。
    dx=p.dx/p.mag;
    span=p.N*dx;
    L=p.N;
    if p.periods==0 && p.pitch<=span
        span=p.pitch;
        L=max(4,2*ceil(span/(2*dx)-1e-12));
    elseif all(normal)
        span=2*span;
        L=2*L;
    end
    fftGrid.span=span;
    fftGrid.u=((0:L-1).'-(L-1)/2)*span/L;
    fftGrid.t=transmission(fftGrid.u-offset);
end
if nargout>=4
    mask2D=transmission(normal(1)*(u.'-p.offsetX)+normal(2)*(u-p.offsetY));
end

    function amplitude=transmission(pos)
        % 无限周期时将坐标折回中心周期，线宽区间左闭右开。
        if p.periods==0
            local=mod(pos+p.pitch/2,p.pitch)-p.pitch/2;
        elseif mod(p.periods,2)==1 && p.cd==p.pitch/2
            % 保留原 All.m 对有限奇数条、半占空比掩模的边界判定。
            inside=mod(round(abs(pos)*2/p.pitch),2)==0 & abs(pos)<p.pitch*p.periods/2;
            amplitude=double(xor(inside,p.invert));
            return
        else
            center=(p.periods-1)/2;
            index=min(p.periods-1,max(0,round(pos/p.pitch+center)));
            local=pos-(index-center)*p.pitch;
        end
        inside=local>=-p.cd/2 & local<p.cd/2;
        amplitude=double(xor(inside,p.invert));
    end
end

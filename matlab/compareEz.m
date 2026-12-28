function result=compareEz(p)
% Compare both local pupil Ez choices without changing the caller's settings.
% Run result=compareEz() for the matched-media example, or pass your own p.
if nargin==0
    p=LithoLab('defaults');
    p.maskType='isolatedHole';
    p.defocus=100;
    p.films=[1 0 0;1 0 700;1 0 0];
    p.fullDevelopment=false;
end
p.ez_mode='A';
a=LithoLab('simulate',p);
p.ez_mode='B';
b=LithoLab('simulate',p,a);
result=struct('A',a,'B',b,'difference',a.air-b.air);
fprintf('Peak A %.12g, peak B %.12g, max |A-B| %.12g, max bulk difference %.12g\n', ...
    max(a.air(:)),max(b.air(:)),max(abs(result.difference(:))),max(abs(a.bulk(:)-b.bulk(:))));
if nargout==0
    figure('Name','Local pupil Ez comparison','NumberTitle','off');
    values={a.air,b.air,result.difference};
    names={'A · 保留局部 Ez','B · 置零局部 Ez','A − B'};
    peak=max([max(a.air(:)),max(b.air(:)),eps]);
    for j=1:3
        subplot(1,3,j);
        imagesc(a.x,a.y,values{j}); axis image;
        if j<3, caxis([0 peak]); end
        colorbar; title(names{j}); xlabel('x / nm'); ylabel('y / nm');
    end
    clear result
end
end

% 1) uniform film, oblique incidence, both polarisations: Airy formula
n1 = 1.2; n = 2.1; n2 = 1.5; d = 0.37; lam = 0.8; th = 0.5; c1 = cos(th); c = sqrt(1-(n1*sin(th)/n)^2); c2 = sqrt(1-(n1*sin(th)/n2)^2);
s = struct('a',0.6,'M',1,'eps1',n1^2,'eps2',n2^2,'theta',th,'phi',0.7,'layers',{{struct('d',d,'eps',n^2)}});
for j = 1:2
    if j == 1, y = [n1*c1 n*c n2*c2]; else, y = [n1/c1 n/c n2/c2]; end
    r1 = (y(1)-y(2))/(y(1)+y(2)); r2 = (y(2)-y(3))/(y(2)+y(3)); e = exp(4i*pi*n*c*d/lam); R = abs((r1+r2*e)/(1+r1*r2*e))^2;
    s.pol = [j == 1, j == 2]; o = rcwa(s,lam); assert(abs(o.R-R) < 1e-7 && abs(o.R+o.T-1) < 1e-7,'film, pol %d',j);
end
% 2) silicon pillars in oxide: transmission stored in 2022 from an independent RCWA
%    code (grcwa, 3 x 3 supercell of the same crystal), away from the sharp resonance
lam = [0.40 0.42 0.44 0.46 0.48 0.52 0.54 0.56 0.58 0.60]; ref = [0.86755 0.88074 0.90408 0.91911 0.98194 0.98923 0.99556 0.99646 0.99657 0.99647];
s = struct('a',0.33,'M',7,'eps1',1.45^2,'eps2',1.45^2,'layers',{{struct('d',0.13,'eps',1.45^2,'rods',[0 0 0.05 3.45^2])}}); o = rcwa(s,lam);
assert(max(abs(o.R+o.T-1)) < 1e-6,'energy'); assert(max(abs(o.T-ref)) < 0.01,'against grcwa: %.4f',max(abs(o.T-ref)));
% 3) one thick layer = two thin ones; sampled grid = analytic circle; absorption
s.M = 3; a = rcwa(s,0.55); L = s.layers{1}; L.d = 0.065; s.layers = {L,L}; assert(abs(a.T-getfield(rcwa(s,0.55),'T')) < 1e-7,'layer splitting');
x = ((0:999)/1000-0.5)*0.33; [Y,X] = meshgrid(x); e = 1.45^2+(3.45^2-1.45^2)*(hypot(X,Y) < 0.05); s.layers = {struct('d',0.13,'grid',e)};
assert(abs(a.T-getfield(rcwa(s,0.55),'T')) < 2e-3,'grid'); s.layers = {struct('d',0.13,'eps',1.45^2,'rods',[0 0 0.05 3.45^2+0.2i])}; b = rcwa(s,0.5); assert(b.R+b.T < 1 && b.R+b.T > 0,'absorption sign');
disp('PASS rcwa-photonic-crystal-slab');

function o = rcwa(s,lambda)
%RCWA  Reflection and transmission of layered, 2D-periodic (square cell) structures.
%   Rigorous coupled-wave analysis with scattering matrices.
%   s.a       period along x and y           s.M  harmonics -M..M per axis (default 4)
%   s.eps1, s.eps2  permittivity of the incidence and exit half-spaces
%   s.theta, s.phi  incidence angles (rad, default 0),  s.pol [TE TM] amplitudes ([1 0])
%   s.layers  cell array, light enters at layer 1; each layer is a struct with d and
%             eps   (uniform layer), or
%             rods  [x y r eps; ...] non-overlapping circles in background eps, or
%             grid  n x n permittivity samples (rows x, columns y)
%   Loss is imag(eps) > 0. Lengths share one unit.
%   o.R, o.T total power;  o.r0, o.t0 zero-order [Ex;Ey] amplitudes;
%   o.Rm, o.Tm power per diffraction order (columns: wavelengths), o.orders
if ~isfield(s,'M'), s.M = 4; end
if ~isfield(s,'theta'), s.theta = 0; end
if ~isfield(s,'phi'), s.phi = 0; end
if ~isfield(s,'pol'), s.pol = [1 0]; end
[my,mx] = meshgrid(-s.M:s.M); mx = mx(:); my = my(:); n = numel(mx); I = eye(n); I2 = eye(2*n); z0 = (n+1)/2;
nl = numel(s.layers); E = cell(1,nl); for j = 1:nl, E{j} = convmat(s.layers{j},s.a,mx,my); end
o.orders = [mx my]; o.R = zeros(size(lambda)); o.T = o.R; o.r0 = zeros(2,numel(lambda)); o.t0 = o.r0; o.Rm = zeros(n,numel(lambda)); o.Tm = o.Rm;
for il = 1:numel(lambda)
    lam = lambda(il)*(1+1e-9); k0 = 2*pi/lam; n1 = sqrt(s.eps1); ki = n1*[sin(s.theta)*cos(s.phi) sin(s.theta)*sin(s.phi) cos(s.theta)];
    kx = ki(1)+mx*lam/s.a; ky = ki(2)+my*lam/s.a; Kx = diag(kx); Ky = diag(ky);
    V0 = vhom(kx,ky,1); V1 = vhom(kx,ky,s.eps1); V2 = vhom(kx,ky,s.eps2);
    iV0 = inv(V0); A = I2+iV0*V1; B = I2-iV0*V1; iA = inv(A);                      %#ok<*MINV>
    S = {-iA*B, 2*iA, 0.5*(A-B*iA*B), B*iA};
    for j = 1:nl
        L = s.layers{j};
        if isscalar(E{j}), W = I2; [V,q] = vhom(kx,ky,E{j});
        else
            e = E{j}; ie = inv(e); P = [Kx*ie*Ky, I-Kx*ie*Kx; Ky*ie*Ky-I, -Ky*ie*Kx]; Q = [Kx*Ky, e-Kx*Kx; Ky*Ky-e, -Ky*Kx];
            [W,q] = eig(P*Q,'vector'); q = root(q); V = Q*W./q.';
        end
        A = W\I2+V\V0; B = W\I2-V\V0; X = exp(-q*k0*L.d); iA = inv(A); XB = X.*B; XA = X.*A;
        D = A-XB*iA*XB; S11 = D\(XB*iA*XA-B); S12 = D\(X.*(A-B*iA*B)); S = star(S,{S11,S12,S12,S11},I2);
    end
    A = I2+iV0*V2; B = I2-iV0*V2; iA = inv(A); S = star(S,{B*iA, 0.5*(A-B*iA*B), 2*iA, -iA*B},I2);
    if abs(sin(s.theta)) < 1e-12, te = [-sin(s.phi) cos(s.phi) 0]; else, te = cross(ki/n1,[0 0 -1]); te = te/norm(te); end
    p = s.pol(1)*te+s.pol(2)*cross(te,ki/n1); p = p/norm(p); c = zeros(2*n,1); c([z0 z0+n]) = p(1:2);
    r = S{1}*c; t = S{3}*c; k1 = -1i*0+kz(kx,ky,s.eps1); k2 = kz(kx,ky,s.eps2);
    rz = -(kx.*r(1:n)+ky.*r(n+1:end))./k1; tz = -(kx.*t(1:n)+ky.*t(n+1:end))./k2;
    o.Rm(:,il) = real(k1)/ki(3).*(abs(r(1:n)).^2+abs(r(n+1:end)).^2+abs(rz).^2); o.Tm(:,il) = real(k2)/ki(3).*(abs(t(1:n)).^2+abs(t(n+1:end)).^2+abs(tz).^2);
    o.R(il) = sum(o.Rm(:,il)); o.T(il) = sum(o.Tm(:,il)); o.r0(:,il) = r([z0 z0+n]); o.t0(:,il) = t([z0 z0+n]);
end
end
function k = kz(kx,ky,e), k = 1i*root(kx.^2+ky.^2-e); end
function q = root(q2)      % exp(-q z): decaying, or exp(+i kz z) for propagating waves
q = sqrt(q2); f = abs(real(q)) < 1e-9*abs(q) & imag(q) > 0; q(f) = -q(f); q(real(q) < 0) = -q(real(q) < 0 );
end
function [V,q] = vhom(kx,ky,e)
g = root(kx.^2+ky.^2-e); q = [g;g]; V = [diag(kx.*ky./g) diag((e-kx.^2)./g); diag((ky.^2-e)./g) diag(-kx.*ky./g)];
end
function C = star(A,B,I)   % Redheffer star product, order {S11,S12,S21,S22}
D = A{2}/(I-B{1}*A{4}); F = B{3}/(I-A{4}*B{1});
C = {A{1}+D*B{1}*A{3}, D*B{2}, F*A{3}, B{4}+F*A{4}*B{2}};
end
function E = convmat(L,a,mx,my)
if isfield(L,'grid')
    n = size(L.grid,1); f = fft2(L.grid)/n^2; ix = mod(mx-mx.',n)+1; iy = mod(my-my.',n)+1; E = f(ix+(iy-1)*n);
elseif isfield(L,'rods')
    gx = 2*pi/a*(mx-mx.'); gy = 2*pi/a*(my-my.'); g = hypot(gx,gy); E = L.eps*eye(numel(mx));
    for c = L.rods.'
        x = g*c(3); J = ones(size(x)); q = x > 1e-9; J(q) = 2*besselj(1,x(q))./x(q);
        E = E+(c(4)-L.eps)*pi*c(3)^2/a^2*J.*exp(-1i*(gx*c(1)+gy*c(2)));
    end
else, E = L.eps; end
end

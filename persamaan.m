function dy = persamaan(t, y, p)
  z = y(1);  u = y(2);
  vp = 0;
  if t >= 0 && t <= p.T, vp = pi*p.S/(2*p.T) * sin(pi*t/p.T); end
  vj = vp * (p.D_p/p.d_n)^2;
  dp = p.C * 0.5 * p.rho_a * vj^2;
  zc = min(z, p.h);  ell = p.s + zc;
  keluar = (z >= p.h) && (u > 0);
  B = 32 * p.mu_l * ell / p.d_t^2;  Dk = 0.5 * p.rho_l * (1 + p.K);
  du = (dp - p.rho_l*p.g*zc - Dk*u*abs(u) - B*u) / (p.rho_l*ell);
  dz = u * (~keluar);
  dy = [dz; du; pi*p.d_t^2/4 * u * keluar];
end

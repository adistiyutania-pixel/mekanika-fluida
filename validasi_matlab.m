% validasi_matlab.m -- Validasi independen data Python (RK4) dengan ode45.
% Persamaan gerak ditulis ulang di sini; TIDAK memakai kode Python.
% Kompatibel dengan MATLAB dan GNU Octave.  Jalankan:  octave --no-gui validasi_matlab.m
clear; clc;

P.rho_a = 1.204; P.rho_l = 998;   P.mu_l = 1.002e-3;  P.g = 9.81;
P.D_p = 35e-3;   P.S = 0.20;      P.T = 0.50;       P.d_n = 3.5e-3;
P.d_t = 1.0e-3;  P.s = 0.02;      P.h = 0.04;       P.K = 0.8;   P.C = 1.0;
KRITERIA = 1e-3;                     % batas lulus selisih relatif maks. u dan V
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'MaxStep', 2e-4);

kasus = { 'acuan',    'd_n', 3.5e-3, 'Acuan'; ...
          'var_dn_0', 'd_n', 3.0e-3, '$d_n = 3{,}0$ mm'; ...
          'var_dn_2', 'd_n', 4.0e-3, '$d_n = 4{,}0$ mm'; ...
          'var_h_0',  'h',   0.02,   '$h = 2$ cm'; ...
          'var_h_2',  'h',   0.06,   '$h = 6$ cm'; ...
          'var_T_0',  'T',   0.30,   '$T = 0{,}30$ s'; ...
          'var_T_2',  'T',   0.80,   '$T = 0{,}80$ s' };

fid = fopen('tab_validasi.tex', 'w');
semua_lulus = true;  maks_du = 0;  maks_dV = 0;
for k = 1:size(kasus, 1)
  p = P;  p.(kasus{k,2}) = kasus{k,3};
  D = load(['data/' kasus{k,1} '.dat']);       % kolom: t vj dp z u Q V
  t = D(:,1);
  [~, Y] = ode45(@(tt, y) persamaan(tt, y, p), t, [0; 0; 0], opts);
  u_m = Y(:,2);  V_m = Y(:,3) * 1e6;
  du = max(abs(D(:,5) - u_m)) / max(abs(u_m));
  dV = abs(D(end,7) - V_m(end)) / V_m(end);
  lulus = (du < KRITERIA) && (dV < KRITERIA);
  semua_lulus = semua_lulus && lulus;
  maks_du = max(maks_du, du);  maks_dV = max(maks_dV, dV);
  if strcmp(kasus{k,1}, 'acuan')
    out = [t, (D(:,5) - u_m)];
    save('-ascii', 'data/selisih_acuan.dat', 'out');
  end
  status = 'Lulus'; if ~lulus, status = 'Gagal'; end
  printf_ = @(varargin) fprintf(varargin{:});
  printf_('%-9s  du_rel=%.3e  dV_rel=%.3e  V_py=%.4f  V_m=%.4f  %s\n', ...
          kasus{k,1}, du, dV, D(end,7), V_m(end), status);
  fprintf(fid, '%s & $%s$ & $%s$ & %s & %s & %s \\\\\n', kasus{k,4}, ...
          sci(du), sci(dV), koma(D(end,7)), koma(V_m(end)), status);
end
fclose(fid);

% uji tambahan: ode45 terhadap solusi analitik (kolom penuh, v_j = 50 m/s)
dp0 = P.C * 0.5 * P.rho_a * 50^2;  L = P.s + P.h;
B = 32 * P.mu_l * L / P.d_t^2;  Dk = 0.5 * P.rho_l * (1 + P.K);  Ar = dp0 - P.rho_l * P.g * P.h;
ta = linspace(0, 0.2, 201)';
[~, Ua] = ode45(@(tt, u) (Ar - Dk*u*abs(u) - B*u) / (P.rho_l*L), ta, 0, opts);
up = (-B + sqrt(B^2 + 4*Dk*Ar)) / (2*Dk);  um = (-B - sqrt(B^2 + 4*Dk*Ar)) / (2*Dk);
r = (up/um) * exp(-Dk*(up - um)/(P.rho_l*L) * ta);
e_an = max(abs(Ua - (up - r*um) ./ (1 - r)));
fid = fopen('validasi_ringkas.tex', 'w');
fprintf(fid, '\\newcommand{\\OdeAnalitik}{%s}\n', sci(e_an));
fprintf(fid, '\\newcommand{\\OctVer}{%s}\n', version());
fprintf(fid, '\\newcommand{\\ValMaksU}{%s}\n', sci(maks_du));
fprintf(fid, '\\newcommand{\\ValMaksV}{%s}\n', sci(maks_dV));
fclose(fid);
fprintf('ode45 vs analitik: galat maks = %.3e m/s\n', e_an);
if semua_lulus, fprintf('SEMUA KASUS LULUS\n'); else, error('ADA KASUS GAGAL'); end


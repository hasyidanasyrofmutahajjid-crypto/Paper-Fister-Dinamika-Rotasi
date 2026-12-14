% Validasi Lintas-Solver (Cross-Solver Verification) menggunakan MATLAB ode45
% Membandingkan keluaran Python RK4 (src/simulasi_pendulum.py) dengan MATLAB R2025a.
% Jalankan dari root proyek: matlab -batch "run('matlab/validasi_ode45.m')"

clear; clc;

rootDir = fileparts(fileparts(mfilename('fullpath')));
cfgPath = fullfile(rootDir, 'config_kasus.json');
outDir  = fullfile(rootDir, 'output');

cfg = jsondecode(fileread(cfgPath));

M     = cfg.batang.massa_M_kg;
uM    = cfg.batang.u_M_kg;
L     = cfg.batang.panjang_L_m;
uL    = cfg.batang.u_L_m;
gRef  = cfg.lingkungan.g_ref_m_s2;
zeta  = cfg.simulasi.koef_redaman_rasio_zeta;
dUji  = cfg.simulasi.d_uji_deret_waktu_m;

I_geom = (1/12) * M * L^2;
k_sq   = I_geom / M;
omega0_sq = (gRef * dUji) / (k_sq + dUji^2);
omega0    = sqrt(omega0_sq);

opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

%% 1. Validasi Deret Waktu theta(t) pada theta0 = 45 deg, d = 0.20 m
tsData = readmatrix(fullfile(outDir, 'deret_waktu_theta.dat'), 'FileType', 'text', 'CommentStyle', '#');
t_py       = tsData(:, 1);
th_py_nl   = tsData(:, 3);
th_py_damp = tsData(:, 4);

theta0_rad = deg2rad(cfg.simulasi.theta0_uji_deret_waktu_deg);
tSpan = [t_py(1), t_py(end)];

ode_nl   = @(t, y) [y(2); -omega0_sq * sin(y(1))];
ode_damp = @(t, y) [y(2); -2*zeta*omega0*y(2) - omega0_sq*sin(y(1))];

sol_nl   = ode45(ode_nl,   tSpan, [theta0_rad; 0], opts);
sol_damp = ode45(ode_damp, tSpan, [theta0_rad; 0], opts);

y_nl_mat   = deval(sol_nl,   t_py);
y_damp_mat = deval(sol_damp, t_py);

th_mat_nl   = rad2deg(y_nl_mat(1, :))';
th_mat_damp = rad2deg(y_damp_mat(1, :))';

err_nl   = th_py_nl   - th_mat_nl;
err_damp = th_py_damp - th_mat_damp;

rmse_nl   = sqrt(mean(err_nl.^2));
mae_nl    = mean(abs(err_nl));
max_nl    = max(abs(err_nl));
nrmse_nl  = 100 * rmse_nl / (max(th_mat_nl) - min(th_mat_nl));

rmse_damp  = sqrt(mean(err_damp.^2));
mae_damp   = mean(abs(err_damp));
max_damp   = max(abs(err_damp));
nrmse_damp = 100 * rmse_damp / (max(th_mat_damp) - min(th_mat_damp));

fid = fopen(fullfile(outDir, 'validasi_matlab_deret_waktu.dat'), 'w');
fprintf(fid, '# t_s  py_nl_deg  matlab_nl_deg  selisih_nl_deg  py_damp_deg  matlab_damp_deg  selisih_damp_deg\n');
for i = 1:length(t_py)
    fprintf(fid, '%.4f  %.6f  %.6f  %+.6e  %.6f  %.6f  %+.6e\n', ...
        t_py(i), th_py_nl(i), th_mat_nl(i), err_nl(i), th_py_damp(i), th_mat_damp(i), err_damp(i));
end
fclose(fid);

%% 2. Validasi Periode Non-Linear T(theta0) dengan ode45 Events
perData = readmatrix(fullfile(outDir, 'validasi_sudut_besar.dat'), 'FileType', 'text', 'CommentStyle', '#');
theta0_list = perData(:, 1);
T_py_list   = perData(:, 4);
T_mat_list  = zeros(size(theta0_list));

optsEvt = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'Events', @eventZeroCross);

fid2 = fopen(fullfile(outDir, 'validasi_matlab_periode.dat'), 'w');
fprintf(fid2, '# theta0_deg  T_python_rk4_s  T_matlab_ode45_s  selisih_abs_s  selisih_rel_persen\n');
for idx = 1:length(theta0_list)
    th0_r = deg2rad(theta0_list(idx));
    [~, ~, te, ~, ~] = ode45(ode_nl, [0, 3.0], [th0_r; 0], optsEvt);
    % te(1) dan te(2) adalah dua lintasan nol menurun berturut-turut -> 1 periode penuh
    T_mat_list(idx) = te(2) - te(1);
    diffAbs = abs(T_py_list(idx) - T_mat_list(idx));
    diffPct = 100 * diffAbs / T_mat_list(idx);
    fprintf(fid2, '%.1f  %.7f  %.7f  %.3e  %.3e\n', ...
        theta0_list(idx), T_py_list(idx), T_mat_list(idx), diffAbs, diffPct);
end
fclose(fid2);

%% 3. Validasi Regresi Linearisasi K-5 (polyfit + kovarians)
realCsv = fullfile(rootDir, cfg.data_eksperimen.file_csv_nyata);
if isfile(realCsv)
    csvPath = realCsv;
else
    csvPath = fullfile(rootDir, cfg.data_eksperimen.file_csv_uji_sintetik);
end

tbl = readtable(csvPath, 'CommentStyle', '#');
[G, d_vals] = findgroups(round(tbl.d_m, 6));
T_means = splitapply(@mean, tbl.periode_s, G);

x_reg = d_vals.^2;
y_reg = (T_means.^2) .* d_vals;

[p, S] = polyfit(x_reg, y_reg, 1);
Rinv = inv(S.R);
covMat = (Rinv * Rinv') * (S.normr^2 / S.df);
m_mat = p(1);
c_mat = p(2);
um_mat = sqrt(covMat(1, 1));
uc_mat = sqrt(covMat(2, 2));
cov_mc_mat = covMat(1, 2);

g_mat = (4 * pi^2) / m_mat;
ug_mat = (4 * pi^2 / m_mat^2) * um_mat;

k2_mat = c_mat / m_mat;
var_k2_mat = (1/m_mat)^2 * uc_mat^2 + (c_mat/m_mat^2)^2 * um_mat^2 ...
    - 2 * (c_mat / m_mat^3) * cov_mc_mat;
uk2_mat = sqrt(max(var_k2_mat, 0));

I_mat = M * k2_mat;
uI_mat = I_mat * sqrt((uM/M)^2 + (uk2_mat/k2_mat)^2);

%% Cetak & Simpan Ringkasan
lines = {
    '============================================================'
    'VALIDASI LINTAS-SOLVER: PYTHON RK4 vs MATLAB R2025a (ode45)'
    '------------------------------------------------------------'
    sprintf('1. Deret waktu theta(t) [45 deg, tak teredam, 0..8 s]:')
    sprintf('   RMSE = %.3e deg | MAE = %.3e deg | Max = %.3e deg | NRMSE = %.3e %%', ...
        rmse_nl, mae_nl, max_nl, nrmse_nl)
    sprintf('2. Deret waktu theta(t) [45 deg, teredam zeta=0.015, 0..8 s]:')
    sprintf('   RMSE = %.3e deg | MAE = %.3e deg | Max = %.3e deg | NRMSE = %.3e %%', ...
        rmse_damp, mae_damp, max_damp, nrmse_damp)
    sprintf('3. Periode T(theta0) [5..60 deg]:')
    sprintf('   Selisih maks |T_py - T_mat| = %.3e s (%.3e %%)', ...
        max(abs(T_py_list - T_mat_list)), max(100 * abs(T_py_list - T_mat_list) ./ T_mat_list))
    sprintf('4. Regresi K-5 polyfit MATLAB:')
    sprintf('   m = (%.5f +/- %.5f) s^2/m, c = (%.6f +/- %.6f) s^2.m', m_mat, um_mat, c_mat, uc_mat)
    sprintf('   g_matlab    = (%.4f +/- %.4f) m/s^2', g_mat, ug_mat)
    sprintf('   I_cm_matlab = (%.6f +/- %.6f) kg.m^2', I_mat, uI_mat)
    '============================================================'
};

txt = strjoin(lines, newline);
fid3 = fopen(fullfile(outDir, 'ringkasan_validasi_matlab.txt'), 'w');
fprintf(fid3, '%s\n', txt);
fclose(fid3);
disp(txt);

function [value, isterminal, direction] = eventZeroCross(~, y)
    value = y(1);       % theta == 0
    isterminal = 0;     % lanjutkan integrasi
    direction = -1;     % lintasan menurun (theta' < 0)
end

%% analysis_glucose_v3_gather.m
% Gathers per-wavelength results from parallel workers and produces
% the combined .mat file.
%
% V3: Full spectrum 400–1800 nm at 1 nm (1401 wavelengths), 13M photons.
%
% Usage:  matlab -batch "analysis_glucose_v3_gather"

%% Paths
thisDir  = fileparts(mfilename('fullpath'));          % .../hpc/v3/
repoRoot = fullfile(thisDir, '..', '..');               % repo root
addpath(repoRoot);
addpath(thisDir);                                       % config_glucose_v3.m
setup_paths();

set(0, 'DefaultFigureVisible', 'off');

%% ========  LOAD SHARED CONFIG  ========
cfg = config_glucose_v3();

% Unpack frequently used fields for readability
BODY_SITE          = cfg.BODY_SITE;
lambdaVec          = cfg.lambdaVec;
P_W                = cfg.P_W;
VAD                = cfg.VAD;
SpO2               = cfg.SpO2;
W_dermis           = cfg.W_dermis;
F_dermis           = cfg.F_dermis;
DeltaC_glu         = cfg.DeltaC_glu;
mua_pert_frac      = cfg.mua_pert_frac;
musp_pert_frac     = cfg.musp_pert_frac;
alpha_glu          = cfg.alpha_glu;
Delta_musp_rel_glu = cfg.Delta_musp_rel_glu;
sensorGap_cm       = cfg.sensorGap_cm;
thickness_cm       = cfg.thickness_cm;

%% Baseline spectra (for post-processing)
nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 ...
           1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 ...
           1600 1650 1700 1750 1800];
eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 ...
           0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 ...
           0.20 0.22 0.35 0.28 0.15];
Delta_mua_glu = (DeltaC_glu / 1000) .* interp1(nm_glu, eps_glu, lambdaVec, 'pchip', 'extrap');

nm_Hb = [400 420 450 500 532 550 570 585 600 630 660 700 750 800 850 900 ...
         950 1000 1050 1100 1200 1300 1400 1500 1600 1700 1800];
mua_HbO2_tab = [90.8 244.8 52.0 21.2 28.0 36.4 41.2 25.2 3.2  0.46 0.32 0.52 ...
               0.76 0.84 0.76 0.64 0.68 0.68 0.64 0.56 0.48 0.44 0.36 0.32 0.30 0.28 0.26];
mua_Hb_tab   = [120.0 180.0 76.0 11.6 6.0  12.8 38.0 33.6 16.0 2.6  3.2  0.80 ...
               0.52 0.64 0.68 0.64 0.60 0.56 0.52 0.48 0.42 0.38 0.34 0.30 0.28 0.26 0.24];
nm_w = [400 450 500 550 600 650 700 750 800 850 900 950 1000 1050 1100 1150 ...
        1200 1250 1300 1350 1400 1450 1500 1550 1600 1650 1700 1750 1800];
mua_water_tab = [0.00058 0.00030 0.00025 0.00040 0.0024 0.0032 0.0058 0.026 ...
                0.021 0.042 0.070 0.28 0.48 0.56 0.38 0.62 1.10 1.38 1.22 ...
                1.60 12.0 32.0 22.0 10.2 7.2 5.8 8.0 13.0 22.0];
nm_fat = [400 500 600 700 800 900 930 1000 1100 1200 1210 1300 1400 1500 1600 1700 1720 1750 1800];
mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3 0.2 0.4 0.5 0.3 0.3 0.4 0.5 1.2 1.6 1.3 0.8];

mua_blood_base = SpO2 .* interp1(nm_Hb, mua_HbO2_tab, lambdaVec, 'pchip','extrap') + ...
                (1-SpO2) .* interp1(nm_Hb, mua_Hb_tab,   lambdaVec, 'pchip','extrap');
mua_water_base = interp1(nm_w, mua_water_tab, lambdaVec, 'pchip','extrap');
mua_fat_base   = interp1(nm_fat, mua_fat_tab,   lambdaVec, 'pchip','extrap');
mua_baseline_tissue = 0.1;

mua_derma_baseline = VAD .* mua_blood_base + W_dermis .* mua_water_base + ...
                     F_dermis .* mua_fat_base + mua_baseline_tissue;
Delta_mua_pert = mua_pert_frac .* mua_derma_baseline;

w_tab_scat = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.60 1.45 1.34 1.10 0.85 0.68 0.56];
musp_derma_baseline = 10 .* interp1(w_tab_scat, musp_derm_mm, lambdaVec, 'pchip','extrap');
Delta_musp_glu = musp_derma_baseline .* Delta_musp_rel_glu;

%% ============================================================
%%  GATHER per-wavelength results
%% ============================================================
nLambda = numel(lambdaVec);
reflFrac_base = zeros(1, nLambda);
reflFrac_mua  = zeros(1, nLambda);
reflFrac_mus  = zeros(1, nLambda);
totalWorkerTime = 0;

fprintf('\n=== Gathering %d worker results (v3 full-spectrum) ===\n', nLambda);
missing = [];
for iL = 1:nLambda
    wlFile = fullfile(thisDir, sprintf('glucose_v3_wl%04d.mat', iL));
    if ~exist(wlFile, 'file')
        fprintf('  WARNING: missing %s\n', wlFile);
        missing = [missing, iL]; %#ok<AGROW>
        continue;
    end
    wr = load(wlFile);
    reflFrac_base(iL) = wr.reflFrac_base;
    reflFrac_mua(iL)  = wr.reflFrac_mua;
    reflFrac_mus(iL)  = wr.reflFrac_mus;
    totalWorkerTime = totalWorkerTime + wr.workerTime_s;
    if mod(iL, 50) == 0 || iL == nLambda
        fprintf('  [%4d/%4d] %4d nm: base=%.4e  mua=%.4e  mus=%.4e  (%.1fs)\n', ...
            iL, nLambda, wr.lambda_nm, wr.reflFrac_base, wr.reflFrac_mua, wr.reflFrac_mus, wr.workerTime_s);
    end
end

if ~isempty(missing)
    error('Missing results for %d wavelength indices. Re-run those workers.', numel(missing));
end

%% ============================================================
%%  POST-PROCESSING (same as sequential version)
%% ============================================================
validIdx = reflFrac_base > 0 & reflFrac_mua > 0 & reflFrac_mus > 0;

L_derma_cm = zeros(size(lambdaVec));
L_derma_cm(validIdx) = -log(reflFrac_mua(validIdx) ./ reflFrac_base(validIdx)) ...
                        ./ Delta_mua_pert(validIdx);
L_derma_cm(~validIdx) = NaN;

S_musp = zeros(size(lambdaVec));
S_musp(validIdx) = log(reflFrac_mus(validIdx) ./ reflFrac_base(validIdx)) ...
                    ./ musp_pert_frac;
S_musp(~validIdx) = NaN;

relDeltaR_abs   = -Delta_mua_glu .* L_derma_cm;
relDeltaR_scat  = S_musp .* Delta_musp_rel_glu;
relDeltaR_total = relDeltaR_abs + relDeltaR_scat;

deltaP_abs_W   = P_W .* reflFrac_base .* relDeltaR_abs;
deltaP_scat_W  = P_W .* reflFrac_base .* relDeltaR_scat;
deltaP_total_W = P_W .* reflFrac_base .* relDeltaR_total;

%% Print summary table (every 10 nm to keep output manageable)
fprintf('\n=== GLUCOSE SENSING FEASIBILITY v3 (full-spectrum, absorption + scattering) ===\n');
fprintf('Site: %s | Gap: %.1f mm | DeltaC: %d->%d mM (%d mM)\n', ...
  BODY_SITE, sensorGap_cm*10, cfg.C_glu_low, cfg.C_glu_high, DeltaC_glu);
fprintf('Glucose Delta_mu_s''/mu_s'' = %.4f%% | alpha = %.2e RIU/mM\n', Delta_musp_rel_glu*100, alpha_glu);
fprintf('%6s  %10s  %10s  %10s  %10s  %12s  %12s  %12s  %10s\n', ...
  'lam', 'mua_derm', 'musp_derm', 'Dmua_glu', 'Dmusp_glu', ...
  'DR/R_abs%', 'DR/R_sca%', 'DR/R_tot%', 'DP_tot[nW]');
printIdx = 1:10:numel(lambdaVec);  % every 10 nm for readability
for iL = printIdx
  fprintf('%6.0f  %10.4f  %10.2f  %10.2e  %10.4f  %12.6f  %12.6f  %12.6f  %10.4f\n', ...
    lambdaVec(iL), mua_derma_baseline(iL), musp_derma_baseline(iL), ...
    Delta_mua_glu(iL), Delta_musp_glu(iL), ...
    relDeltaR_abs(iL)*100, relDeltaR_scat(iL)*100, relDeltaR_total(iL)*100, ...
    deltaP_total_W(iL)*1e9);
end

%% ============================================================
%%  SAVE COMBINED RESULTS
%% ============================================================
outFile = fullfile(thisDir, sprintf('glucose_v3_results_%s.mat', BODY_SITE));

results = struct();
results.cfg             = cfg;   % store entire config for reproducibility
results.BODY_SITE       = BODY_SITE;
results.P_W             = P_W;
results.VAD             = VAD;
results.SpO2            = SpO2;
results.W_dermis        = W_dermis;
results.F_dermis        = F_dermis;
results.C_glu_low       = cfg.C_glu_low;
results.C_glu_high      = cfg.C_glu_high;
results.DeltaC_glu      = DeltaC_glu;
results.sensorGap_cm    = sensorGap_cm;
results.sensorSide_cm   = cfg.sensorSide_cm;
results.emitterHalfX_cm = cfg.emitterHalfX_cm;
results.emitterHalfY_cm = cfg.emitterHalfY_cm;
results.thickness_cm    = thickness_cm;
results.mua_pert_frac   = mua_pert_frac;
results.musp_pert_frac  = musp_pert_frac;
results.alpha_glu       = alpha_glu;
results.n_collagen      = cfg.n_collagen;
results.n_ISF           = cfg.n_ISF;
results.Delta_musp_rel_glu = Delta_musp_rel_glu;
results.nPhotonsPerLambda  = cfg.nPhotonsPerLambda;
results.lambdaVec          = lambdaVec;
results.mua_derma_baseline = mua_derma_baseline;
results.musp_derma_baseline= musp_derma_baseline;
results.Delta_mua_glu      = Delta_mua_glu;
results.Delta_musp_glu     = Delta_musp_glu;
results.Delta_mua_pert     = Delta_mua_pert;
results.reflFrac_base = reflFrac_base;
results.reflFrac_mua  = reflFrac_mua;
results.reflFrac_mus  = reflFrac_mus;
results.L_derma_cm      = L_derma_cm;
results.S_musp          = S_musp;
results.relDeltaR_abs   = relDeltaR_abs;
results.relDeltaR_scat  = relDeltaR_scat;
results.relDeltaR_total = relDeltaR_total;
results.deltaP_abs_W    = deltaP_abs_W;
results.deltaP_scat_W   = deltaP_scat_W;
results.deltaP_total_W  = deltaP_total_W;
results.totalWorkerTime_s = totalWorkerTime;
results.parallel        = true;
results.timestamp       = datestr(now, 'yyyy-mm-dd HH:MM:SS');

save(outFile, '-struct', 'results');
fprintf('\nCombined results saved to:\n  %s\n', outFile);
fprintf('Total worker CPU time: %.1f hours (but ran in parallel!)\n', totalWorkerTime/3600);
fprintf('Download this file and run analysis_glucose_v3_plot.m locally.\n');

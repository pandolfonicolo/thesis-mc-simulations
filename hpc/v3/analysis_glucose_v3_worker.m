%% analysis_glucose_v3_worker.m
% Parallel worker: runs 3 MC simulations for ONE wavelength.
% Called by the LSF job array — receives wavelength index via environment variable.
%
% V3: Full spectrum 400–1800 nm at 1 nm, 13M photons.
%
% Usage:  matlab -batch "analysis_glucose_v3_worker"
%   (LSB_JOBINDEX env var selects which wavelength to simulate)

%% Get wavelength index from LSF job array
idxStr = getenv('LSB_JOBINDEX');
if isempty(idxStr)
    error('LSB_JOBINDEX not set. This script must be run as part of an LSF job array.');
end
iL = str2double(idxStr);
fprintf('Worker started: wavelength index = %d\n', iL);

%% Paths
thisDir  = fileparts(mfilename('fullpath'));          % .../hpc/v3/
repoRoot = fullfile(thisDir, '..', '..');               % repo root
addpath(repoRoot);
addpath(thisDir);                                       % config_glucose_v3.m
setup_paths();

set(0, 'DefaultFigureVisible', 'off');

%% ========  LOAD SHARED CONFIG  ========
cfg = config_glucose_v3();

%% Validate index
if iL < 1 || iL > cfg.nLambda
    error('Wavelength index %d out of range [1, %d]', iL, cfg.nLambda);
end
lam = cfg.lambdaVec(iL);
fprintf('Processing wavelength = %d nm (index %d/%d)\n', lam, iL, cfg.nLambda);

%% ============================================================
%%  3 MC RUNS for this wavelength
%% ============================================================
reflFrac = zeros(1,3);  % [baseline, mua_pert, mus_pert]

tStart = tic;
for iRun = 1:3
  switch iRun
    case 1, pertFrac_mua = 0;                    pertFrac_mus = 0;                    labelRun = 'BASELINE';
    case 2, pertFrac_mua = cfg.mua_pert_frac;    pertFrac_mus = 0;                    labelRun = sprintf('mu_a +%.0f%%', cfg.mua_pert_frac*100);
    case 3, pertFrac_mua = 0;                    pertFrac_mus = cfg.musp_pert_frac;   labelRun = sprintf('mu_s'' %.0f%%', cfg.musp_pert_frac*100);
  end
  fprintf('  Run %d/3: %s at %d nm\n', iRun, labelRun, lam);

  mdl = MCmatlab.model;
  mdl.G.nx = cfg.nx;  mdl.G.ny = cfg.ny;  mdl.G.nz = cfg.nz;
  mdl.G.Lx = cfg.Lx;  mdl.G.Ly = cfg.Ly;  mdl.G.Lz = cfg.Lz;
  mdl.G.mediaPropertiesFunc = @mediaPropertiesFunc_v3;
  mdl.G.geomFunc            = @geometryDefinition;
  mdl.G.geomFuncParams      = {cfg.thickness_cm};

  mdl.MC.simulationTimeRequested = 5;
  mdl.MC.nPhotonsRequested       = cfg.nPhotonsPerLambda;
  mdl.MC.matchedInterfaces       = true;
  mdl.MC.boundaryType            = 1;
  mdl.MC.wavelength              = lam;
  mdl.MC.P                       = cfg.P_W;
  mdl.G.mediaPropParams = {cfg.thickness_cm, lam, cfg.VAD, cfg.SpO2, cfg.W_dermis, 0, ...
                           pertFrac_mua, cfg.F_dermis, pertFrac_mus};

  mdl.MC.lightSource.sourceType  = 5;
  mdl.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0;
  mdl.MC.lightSource.focalPlaneIntensityDistribution.XWidth = cfg.emitterHalfX_cm;
  mdl.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0;
  mdl.MC.lightSource.focalPlaneIntensityDistribution.YWidth = cfg.emitterHalfY_cm;
  mdl.MC.lightSource.angularIntensityDistribution.XDistr    = 2;
  mdl.MC.lightSource.angularIntensityDistribution.YDistr    = 2;
  mdl.MC.lightSource.xFocus = 0;
  mdl.MC.lightSource.yFocus = 0;
  mdl.MC.lightSource.zFocus = cfg.zAir_cm;
  mdl.MC.lightSource.theta  = 0;
  mdl.MC.lightSource.phi    = 0;
  mdl.MC.lightSource.psi    = 0;

  mdl = runMonteCarlo(mdl);

  NIz = mdl.MC.normalizedIrradiance_zneg;
  dx  = mdl.G.dx;  dy = mdl.G.dy;
  xC = linspace(-mdl.G.Lx/2+dx/2, mdl.G.Lx/2-dx/2, mdl.G.nx);
  yC = linspace(-mdl.G.Ly/2+dy/2, mdl.G.Ly/2-dy/2, mdl.G.ny);
  [Xc, Yc] = ndgrid(xC, yC);

  if ndims(NIz) == 3, NIxy = sum(NIz,3); else, NIxy = NIz; end

  mask = abs(Xc - cfg.sensorCenterX_cm) <= cfg.sensorHalf_cm & ...
         abs(Yc)                       <= cfg.sensorHalf_cm;
  reflFrac(iRun) = sum(NIxy(mask)) * dx * dy;

  fprintf('    frac = %.4e (%.1f s elapsed)\n', reflFrac(iRun), toc(tStart));
end

workerTime_s = toc(tStart);
fprintf('Worker %d done: %.1f s for 3 runs at %d nm\n', iL, workerTime_s, lam);

%% Save per-wavelength result (4-digit index for 1401 wavelengths)
outFile = fullfile(thisDir, sprintf('glucose_v3_wl%04d.mat', iL));
worker_result = struct();
worker_result.iL              = iL;
worker_result.lambda_nm       = lam;
worker_result.reflFrac_base   = reflFrac(1);
worker_result.reflFrac_mua    = reflFrac(2);
worker_result.reflFrac_mus    = reflFrac(3);
worker_result.workerTime_s    = workerTime_s;
worker_result.timestamp       = datestr(now, 'yyyy-mm-dd HH:MM:SS');
save(outFile, '-struct', 'worker_result');
fprintf('Saved: %s\n', outFile);

%% ============  LOCAL FUNCTIONS  ============

function M = geometryDefinition(X,Y,Z,parameters)
  zAir = 0.0020;
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));
  M(Z > zAir)       = 2;
  M(Z > zEpidermis) = 3;
end

function mediaProperties = mediaPropertiesFunc_v3(parameters)
  mediaProperties = MCmatlab.mediumProperties;

  VAD            = parameters{3};
  SpO2           = parameters{4};
  W_dermis       = parameters{5};
  C_glu_mM       = parameters{6};
  mua_pert_frac  = parameters{7};
  F_dermis       = parameters{8};
  mus_pert_frac  = parameters{9};

  nm_Hb = [400 420 450 500 532 550 570 585 600 630 660 700 750 800 850 900 950 1000 1050 1100 1200 1300 1400 1500 1600 1700 1800];
  mua_HbO2_tab = [90.8 244.8 52.0 21.2 28.0 36.4 41.2 25.2 3.2  0.46 0.32 0.52 0.76 0.84 0.76 0.64 0.68 0.68 0.64 0.56 0.48 0.44 0.36 0.32 0.30 0.28 0.26];
  mua_Hb_tab   = [120.0 180.0 76.0 11.6 6.0  12.8 38.0 33.6 16.0 2.6  3.2  0.80 0.52 0.64 0.68 0.64 0.60 0.56 0.52 0.48 0.42 0.38 0.34 0.30 0.28 0.26 0.24];
  mua_blood_func = @(w) SpO2 .* interp1(nm_Hb, mua_HbO2_tab, w, 'pchip','extrap') + ...
                       (1-SpO2) .* interp1(nm_Hb, mua_Hb_tab, w, 'pchip','extrap');

  nm_w = [400 450 500 550 600 650 700 750 800 850 900 950 1000 1050 1100 1150 1200 1250 1300 1350 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  mua_water_tab = [0.00058 0.00030 0.00025 0.00040 0.0024 0.0032 0.0058 0.026 0.021 0.042 0.070 0.28 0.48 0.56 0.38 0.62 1.10 1.38 1.22 1.60 12.0 32.0 22.0 10.2 7.2 5.8 8.0 13.0 22.0];
  mua_water_func = @(w) interp1(nm_w, mua_water_tab, w, 'pchip','extrap');

  nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 0.20 0.22 0.35 0.28 0.15];
  mua_glu_func = @(w) (C_glu_mM / 1000) .* interp1(nm_glu, eps_glu, w, 'pchip', 'extrap');

  nm_fat = [400 500 600 700 800 900 930 1000 1100 1200 1210 1300 1400 1500 1600 1700 1720 1750 1800];
  mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3 0.2 0.4 0.5 0.3 0.3 0.4 0.5 1.2 1.6 1.3 0.8];
  mua_fat_func = @(w) interp1(nm_fat, mua_fat_tab, w, 'pchip', 'extrap');

  mua_baseline_tissue = 0.1;

  w_tab_scat = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  musp_epi_mm  = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.30 3.17 2.85 2.40 1.90 1.55 1.30];
  musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.60 1.45 1.34 1.10 0.85 0.68 0.56];

  w_tab_epi_a = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.22 0.17 0.13 0.10 0.08 0.07 0.06];

  g_func = @(w) min(max(0.62 + 0.00029.*w, 0.0), 0.99);

  mua_epi_func  = @(w) 10 .* interp1(w_tab_epi_a, mua_epi_mm,  w, 'pchip', 'extrap');
  musp_epi_func = @(w) 10 .* interp1(w_tab_scat,  musp_epi_mm, w, 'pchip', 'extrap');
  mus_epi_func  = @(w) musp_epi_func(w) ./ (1 - g_func(w));

  musp_der_func = @(w) (1 + mus_pert_frac) .* 10 .* interp1(w_tab_scat, musp_derm_mm, w, 'pchip', 'extrap');
  mus_der_func  = @(w) musp_der_func(w) ./ (1 - g_func(w));

  mua_der_func  = @(w) max((1 + mua_pert_frac) .* (VAD .* mua_blood_func(w) + ...
                           W_dermis .* mua_water_func(w) + ...
                           F_dermis .* mua_fat_func(w) + ...
                           mua_baseline_tissue) + ...
                           mua_glu_func(w), 1e-8);

  j=1;
  mediaProperties(j).name = 'air';
  mediaProperties(j).mua  = 1e-8;
  mediaProperties(j).mus  = 1e-8;
  mediaProperties(j).g    = 1;

  j=2;
  mediaProperties(j).name = 'epidermis';
  mediaProperties(j).mua  = mua_epi_func;
  mediaProperties(j).mus  = mus_epi_func;
  mediaProperties(j).g    = g_func;

  j=3;
  mediaProperties(j).name = 'dermis';
  mediaProperties(j).mua  = mua_der_func;
  mediaProperties(j).mus  = mus_der_func;
  mediaProperties(j).g    = g_func;
end

%% Description
% Generic reflected-light analysis with FLAT broadband spectrum (400-1100 nm).
% Purpose: determine how much optical power a 1x1 mm sensor collects
% as a function of emitter-sensor gap, independent of any specific LED.
%
% The emitter has P = 1 W so that results read directly as "fraction of
% emitted power" — multiply by your actual LED radiant flux to get Watts.
%
% Dermis optical properties incorporate blood via VAD (vessel area density)
% using hemoglobin extinction spectra from spectralLIB.mat (Jacques 2013).
%
% Outputs:
%   1) Reflected power fraction on sensor vs gap distance
%   2) Layer contribution bar chart (Air / Epidermis / Dermis)

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

MCmatlab.closeMCmatlabFigures();
model = MCmatlab.model;

%% ========  USER PARAMETERS (edit here)  ========
P_W             = 1.0;        % Emitter power [W] — set to 1 so results = fraction
emitterHalfX_cm = 0.05;      % Emitter half-width X [cm] (1.0 mm side)
emitterHalfY_cm = 0.05;      % Emitter half-width Y [cm] (1.0 mm side)
sensorSide_cm   = 0.1;        % Sensor side [cm] (1 mm)
BODY_SITE       = 'Temple';   % Ankle / Fingertip / External_wrist / Internal_wrist / Earlobe / Temple
USE_AVG_THICKNESS = false;    % true = average of all sites

% --- Blood / VAD parameters ---
% VAD measured per site (OCT data, mean values in %).
% Set USE_SITE_VAD = true to pick from the map; false to use VAD_MANUAL.
USE_SITE_VAD    = true;
VAD_MANUAL      = 0.05;       % Used only when USE_SITE_VAD = false
VAD_pct_map = struct( ...
  'Ankle',           17.43, ...
  'Fingertip',       36.40, ...
  'External_wrist',  22.57, ...
  'Internal_wrist',  20.46, ...
  'Earlobe',         40.05, ...
  'Temple',          32.80);
if USE_SITE_VAD
  VAD = VAD_pct_map.(BODY_SITE) / 100;  % convert % → fraction
else
  VAD = VAD_MANUAL;
end

% SpO2: at 0–2 mm depth we are in the subpapillary plexus
% (capillaries + post-capillary venules), typical SpO2 ≈ 0.60–0.70.
SpO2            = 0.65;
W_dermis        = 0.65;       % Water volume fraction in dermis (Jacques 2013 typical)
F_dermis        = 0.05;       % Fat/lipid volume fraction in dermis (Jacques 2013: 0.02-0.15)
fprintf('Site: %s — VAD = %.2f%%, SpO2 = %.2f, W = %.2f, F = %.2f\n', ...
  BODY_SITE, VAD*100, SpO2, W_dermis, F_dermis);
%% ================================================

%% Tissue thickness
thickness_um_map = struct( ...
  'Ankle',153.648, 'Fingertip',229.636, 'External_wrist',168.872, ...
  'Internal_wrist',146.828, 'Earlobe',154.264, 'Temple',117.172);
if USE_AVG_THICKNESS
  all_um = [thickness_um_map.Ankle thickness_um_map.Fingertip ...
            thickness_um_map.External_wrist thickness_um_map.Internal_wrist ...
            thickness_um_map.Earlobe thickness_um_map.Temple];
  thickness_cm = mean(all_um) * 1e-4;
else
  thickness_cm = thickness_um_map.(BODY_SITE) * 1e-4;
end
zAir_cm       = 0.0020;
zEpidermis_cm = zAir_cm + thickness_cm;

%% Geometry — coarse grid for speed
model.G.nx = 81;
model.G.ny = 81;
model.G.nz = 120;
model.G.Lx = 0.60;   % [cm]
model.G.Ly = 0.60;   % [cm]
model.G.Lz = 0.20;   % [cm]

model.G.mediaPropertiesFunc = @mediaPropertiesFunc;
model.G.geomFunc            = @geometryDefinition;
model.G.geomFuncParams      = {thickness_cm};

%% Monte Carlo — flat spectrum, fast
model.MC.simulationTimeRequested = 0.1;  % [min]
model.MC.matchedInterfaces       = true;
model.MC.boundaryType            = 1;
model.MC.wavelength              = linspace(400,1100,15); % 15 bins, broad
model.MC.spectrumFunc            = @Sfunc;                % flat
model.MC.P                       = P_W;
model.G.mediaPropParams          = {thickness_cm, model.MC.wavelength, VAD, SpO2, W_dermis, F_dermis};

model = plot(model,'G');

% Generic square Lambertian surface source
model.MC.lightSource.sourceType  = 5;
model.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0;
model.MC.lightSource.focalPlaneIntensityDistribution.XWidth = emitterHalfX_cm;
model.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0;
model.MC.lightSource.focalPlaneIntensityDistribution.YWidth = emitterHalfY_cm;
model.MC.lightSource.angularIntensityDistribution.XDistr    = 2; % Lambertian
model.MC.lightSource.angularIntensityDistribution.YDistr    = 2;
model.MC.lightSource.xFocus = 0;
model.MC.lightSource.yFocus = 0;
model.MC.lightSource.zFocus = zAir_cm;
model.MC.lightSource.theta  = 0;
model.MC.lightSource.phi    = 0;
model.MC.lightSource.psi    = 0;

baseModel = model;

%% Sensor sweep
sensorHalf_cm  = sensorSide_cm / 2;
sensorArea_cm2 = sensorSide_cm^2;

gapSweep_cm = linspace(0, 0.25, 11);  % 11 points, 0-2.5 mm
sensorCenterX_sweep_cm = emitterHalfX_cm + sensorHalf_cm + gapSweep_cm;
sensorCenterY_cm = 0;

%% Run MC and compute reflected power vs distance
model = runMonteCarlo(baseModel);
model = plot(model,'MC');

NIz = model.MC.normalizedIrradiance_zneg;
dx  = model.G.dx;
dy  = model.G.dy;
xCenters = linspace(-model.G.Lx/2 + dx/2, model.G.Lx/2 - dx/2, model.G.nx);
yCenters = linspace(-model.G.Ly/2 + dy/2, model.G.Ly/2 - dy/2, model.G.ny);
[Xc, Yc] = ndgrid(xCenters, yCenters);

if ndims(NIz) == 3
  NIxy = sum(NIz, 3);
else
  NIxy = NIz;
end

sensorFractionSweep = zeros(size(gapSweep_cm));
for i = 1:numel(gapSweep_cm)
  mask = abs(Xc - sensorCenterX_sweep_cm(i)) <= sensorHalf_cm & ...
         abs(Yc - sensorCenterY_cm)          <= sensorHalf_cm;
  sensorFractionSweep(i) = sum(NIxy(mask)) * dx * dy;
end
sensorPowerSweep_W = P_W * sensorFractionSweep;

fprintf('\n--- Reflected power on 1x1 mm sensor (P_emit = %.3f W) ---\n', P_W);
for i = 1:numel(gapSweep_cm)
  fprintf('  gap = %4.1f mm  ->  fraction = %.4e   P_sensor = %.4e W\n', ...
    gapSweep_cm(i)*10, sensorFractionSweep(i), sensorPowerSweep_W(i));
end
fprintf('-------------------------------------------------------------\n\n');

%% Plots: reflected power / fraction vs gap
figure('Name','Reflected power vs gap');
plot(gapSweep_cm*10, sensorPowerSweep_W, 'o-', 'LineWidth', 2);
xlabel('Gap emitter–sensor [mm]');
ylabel('Reflected power on sensor [W]');
title(sprintf('Reflected power (P_{emit} = %.2f W, flat 400–1100 nm)', P_W));
grid on;

figure('Name','Reflected fraction vs gap');
semilogy(gapSweep_cm*10, sensorFractionSweep, 'o-', 'LineWidth', 2);
xlabel('Gap emitter–sensor [mm]');
ylabel('Reflected fraction [-]');
title('Collected reflected fraction (flat 400–1100 nm)');
grid on;

%% Irradiance map with sensor positions
figure('Name','Top-boundary irradiance map');
imagesc(xCenters, yCenters, NIxy.');
axis image; set(gca,'YDir','normal');
xlabel('x [cm]'); ylabel('y [cm]');
title('normalizedIrradiance\_zneg (summed over \lambda)');
colorbar; hold on;
rectangle('Position',[-emitterHalfX_cm,-emitterHalfY_cm, ...
  2*emitterHalfX_cm,2*emitterHalfY_cm], 'EdgeColor','c','LineWidth',1.5,'LineStyle','--');
idxShow = unique([1 round(numel(gapSweep_cm)/2) numel(gapSweep_cm)]);
cols = [1 1 0; 0 1 0; 1 0 1];
for k = 1:numel(idxShow)
  rectangle('Position',[sensorCenterX_sweep_cm(idxShow(k))-sensorHalf_cm, ...
    sensorCenterY_cm-sensorHalf_cm, sensorSide_cm, sensorSide_cm], ...
    'EdgeColor',cols(k,:),'LineWidth',1.2);
end
hLE = plot(nan,nan,'c--','LineWidth',1.5);
hL1 = plot(nan,nan,'-','Color',cols(1,:),'LineWidth',1.2);
hL2 = plot(nan,nan,'-','Color',cols(2,:),'LineWidth',1.2);
hL3 = plot(nan,nan,'-','Color',cols(3,:),'LineWidth',1.2);
legend([hLE hL1 hL2 hL3],{'Emitter','Sensor near','Sensor mid','Sensor far'},'Location','best');
hold off;

%% Depth / layer-origin analysis
% 5 gap values, 2M photons each.
depthGapSweep_cm     = linspace(0, 0.20, 5);  % 0 to 2 mm, 5 points
depthPhotonsRequested = 2e6;
sensorDiamEq_cm = 2*sqrt(sensorArea_cm2/pi);

maxGap = model.G.Lx/2 - (emitterHalfX_cm + sensorHalf_cm);
depthGapSweep_cm = depthGapSweep_cm(depthGapSweep_cm <= maxGap);
nGaps = numel(depthGapSweep_cm);

zCenters_cm   = linspace(model.G.dz/2, model.G.Lz - model.G.dz/2, model.G.nz);
depthProfiles = zeros(nGaps, model.G.nz);
depthPower_W  = zeros(1, nGaps);
nCollected    = zeros(1, nGaps);
meanDepth_cm  = zeros(1, nGaps);  % mean interaction depth of collected photons

fprintf('\nLayer-origin analysis (%d gaps, %g photons each — please wait):\n', nGaps, depthPhotonsRequested);
tStart = tic;
for i = 1:nGaps
  dm = baseModel;
  dm.MC.nPhotonsRequested       = depthPhotonsRequested;
  dm.MC.simulationTimeRequested = 5; % generous time-out [min]
  dm.MC.useLightCollector       = true;
  dm.MC.calcNormalizedFluenceRate = true;

  dm.MC.lightCollector.x         = emitterHalfX_cm + sensorHalf_cm + depthGapSweep_cm(i);
  dm.MC.lightCollector.y         = sensorCenterY_cm;
  dm.MC.lightCollector.z         = -1e-4;   % slightly above z=0
  dm.MC.lightCollector.theta     = 0;
  dm.MC.lightCollector.phi       = pi/2;
  dm.MC.lightCollector.f         = Inf;
  dm.MC.lightCollector.diam      = sensorDiamEq_cm;
  dm.MC.lightCollector.fieldSize = sensorSide_cm;
  dm.MC.lightCollector.NA        = 1.0;
  dm.MC.lightCollector.res       = 1;

  dm.MC.depositionCriteria.onlyCollected          = true;
  dm.MC.depositionCriteria.evaluateOnlyAtEndOfLife = true;

  dm = runMonteCarlo(dm);

  nCollected(i) = dm.MC.nPhotonsCollected;
  collFrac = sum(dm.MC.lightCollector.image(:));
  depthPower_W(i) = P_W * collFrac;

  NFR = dm.MC.normalizedFluenceRate;
  if numel(NFR) > 1
    if ndims(NFR) == 4
      prof = squeeze(sum(sum(NFR,1),2));
      if isvector(prof), profZ = reshape(prof,1,[]); else, profZ = sum(prof,2).'; end
    else
      profZ = squeeze(sum(sum(NFR,1),2)).';
    end
    profZ = max(profZ,0);
    if sum(profZ) > 0
      depthProfiles(i,:) = profZ ./ sum(profZ);
      meanDepth_cm(i) = sum(depthProfiles(i,:) .* zCenters_cm);
    end
  end

  elapsed = toc(tStart);
  eta = elapsed/i * (nGaps - i);
  fprintf('  [%2d/%d] gap=%4.1f mm  collected=%5d  P=%.2e W  (elapsed %.0fs, ETA %.0fs)\n', ...
    i, nGaps, depthGapSweep_cm(i)*10, nCollected(i), depthPower_W(i), elapsed, eta);
end
fprintf('  Total time: %.1f min\n\n', toc(tStart)/60);

%% Layer contributions (continuous curves)
isAir       = zCenters_cm <= zAir_cm;
isEpidermis = zCenters_cm > zAir_cm & zCenters_cm <= zEpidermis_cm;
isDermis    = zCenters_cm > zEpidermis_cm;
layerPct = 100 * [sum(depthProfiles(:,isAir),2), ...
                  sum(depthProfiles(:,isEpidermis),2), ...
                  sum(depthProfiles(:,isDermis),2)];

fprintf('Layer contributions of collected photons:\n');
for i = 1:nGaps
  fprintf('  gap = %4.1f mm -> Air: %5.2f%%  Epidermis: %5.2f%%  Dermis: %5.2f%%  (n=%d, mean depth=%.0f um)\n', ...
    depthGapSweep_cm(i)*10, layerPct(i,1), layerPct(i,2), layerPct(i,3), nCollected(i), meanDepth_cm(i)*1e4);
end

%% Save results
savePath = fullfile(thisDir, 'gap_sweep_results.mat');
save(savePath, 'gapSweep_cm', 'sensorFractionSweep', 'sensorPowerSweep_W', ...
     'depthGapSweep_cm', 'layerPct', 'meanDepth_cm', 'nCollected', ...
     'depthPower_W', 'P_W', 'BODY_SITE', 'VAD', 'zAir_cm', 'zEpidermis_cm');
fprintf('Results saved to: %s\n', savePath);

%% --- Figure: layer contribution curves ---
figure('Name','Layer contributions vs gap');
gapMM = depthGapSweep_cm * 10;
hold on;
plot(gapMM, layerPct(:,1), 's-', 'LineWidth',2, 'DisplayName','Air');
plot(gapMM, layerPct(:,2), 'o-', 'LineWidth',2, 'DisplayName','Epidermis');
plot(gapMM, layerPct(:,3), 'd-', 'LineWidth',2, 'DisplayName','Dermis');
hold off;
xlabel('Gap emitter–sensor [mm]');
ylabel('Contribution [%]');
title(sprintf('Photon origin vs gap (%s, VAD=%.1f%%)', BODY_SITE, VAD*100));
legend('Location','best');
grid on;

%% --- Figure: stacked area ---
figure('Name','Layer contributions (stacked)');
area(gapMM, layerPct);
xlabel('Gap emitter–sensor [mm]');
ylabel('Contribution [%]');
title('Photon origin — stacked area');
legend({'Air','Epidermis','Dermis'}, 'Location','best');
grid on;

%% --- Figure: mean interaction depth ---
figure('Name','Mean interaction depth vs gap');
plot(gapMM, meanDepth_cm*1e4, 'o-', 'LineWidth',2);
yline(zAir_cm*1e4, '--', 'Air/Epidermis', 'Color',[.5 .5 .5]);
yline(zEpidermis_cm*1e4, '--', 'Epidermis/Dermis','Color',[.5 .5 .5]);
xlabel('Gap emitter–sensor [mm]');
ylabel('Mean interaction depth [\mum]');
title('Mean depth of collected photons vs gap');
grid on;

%% --- Figure: collected photons & power vs gap ---
figure('Name','Collected photons vs gap');
yyaxis left;
plot(gapMM, nCollected, 'o-', 'LineWidth',2);
ylabel('# photons collected');
yyaxis right;
plot(gapMM, depthPower_W, 's-', 'LineWidth',2);
ylabel('Collected power [W]');
xlabel('Gap emitter–sensor [mm]');
title('Collection efficiency vs gap');
grid on;

%% ============  LOCAL FUNCTIONS  ============

%% Flat spectrum
function spectralpower = Sfunc(wavelength)
  spectralpower = ones(size(wavelength));
end

%% Geometry
function M = geometryDefinition(X,Y,Z,parameters)
  zAir = 0.0020;
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));
  M(Z > zAir)       = 2; % Epidermis
  M(Z > zEpidermis) = 3; % Dermis
end

%% Media properties — epidermis: Shimojo 2020; dermis: full Jacques 2013 model
function mediaProperties = mediaPropertiesFunc(parameters)
  mediaProperties = MCmatlab.mediumProperties;

  % Unpack parameters passed via mediaPropParams
  %   parameters = {thickness_cm, wavelengthVec, VAD, SpO2, W_dermis, F_dermis}
  VAD      = parameters{3};  % blood volume fraction in dermis
  SpO2     = parameters{4};  % oxygen saturation
  W_dermis = parameters{5};  % water fraction in dermis
  F_dermis = parameters{6};  % fat/lipid fraction in dermis

  % --- Hemoglobin spectra from spectralLIB.mat (Jacques 2013) ---
  persistent muaoxy_lib muadeoxy_lib muawater_lib nmLIB_lib
  if isempty(muaoxy_lib)
    S = load('spectralLIB.mat','muaoxy','muadeoxy','muawater','nmLIB');
    muaoxy_lib    = S.muaoxy;
    muadeoxy_lib  = S.muadeoxy;
    muawater_lib  = S.muawater;
    nmLIB_lib     = S.nmLIB;
  end
  mua_blood_func = @(w) SpO2    .* interp1(nmLIB_lib, muaoxy_lib,   w, 'pchip','extrap') + ...
                       (1-SpO2) .* interp1(nmLIB_lib, muadeoxy_lib, w, 'pchip','extrap');
  mua_water_func = @(w)            interp1(nmLIB_lib, muawater_lib, w, 'pchip','extrap');

  % --- Fat/lipid absorption [cm^-1] (van Veen et al., JBO 10(5), 2005) ---
  nm_fat = [400 500 600 700 800 900 930 1000];
  mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3];
  mua_fat_func = @(w) interp1(nm_fat, mua_fat_tab, w, 'pchip', 'extrap');

  % Baseline tissue absorption (collagen, structural proteins)
  % Source: Salomatina et al., JBO 11(6), 2006
  mua_baseline_tissue = 0.1;  % [cm^-1]

  % --- Epidermis: Shimojo 2020 tabulated values (unchanged) ---
  w_tab = [405 532 595 632 694 755 800 980 1064];
  mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.17 0.13];
  musp_epi_mm = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.17 2.85];

  g_func = @(w) min(max(0.62 + 0.00029.*w, 0.0), 0.99);

  mua_epi_func  = @(w) 10 .* interp1(w_tab, mua_epi_mm,  w, 'pchip', 'extrap');
  musp_epi_func = @(w) 10 .* interp1(w_tab, musp_epi_mm, w, 'pchip', 'extrap');
  mus_epi_func  = @(w) musp_epi_func(w) ./ (1 - g_func(w));

  % --- Dermis: full Jacques 2013 volume mixing ---
  % μ_a = VAD·μ_blood + W·μ_water + F·μ_fat + μ_baseline
  musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.45 1.34];
  musp_der_func = @(w) 10 .* interp1(w_tab, musp_derm_mm, w, 'pchip', 'extrap');
  mus_der_func  = @(w) musp_der_func(w) ./ (1 - g_func(w));

  mua_der_func  = @(w) max(VAD .* mua_blood_func(w) + ...
                           W_dermis .* mua_water_func(w) + ...
                           F_dermis .* mua_fat_func(w) + ...
                           mua_baseline_tissue, 1e-8);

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
  mediaProperties(j).name = sprintf('dermis (VAD=%.1f%%)', VAD*100);
  mediaProperties(j).mua  = mua_der_func;
  mediaProperties(j).mus  = mus_der_func;
  mediaProperties(j).g    = g_func;
end

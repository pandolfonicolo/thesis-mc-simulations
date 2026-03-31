%% Description
% Reflected-light estimate for a 1x1 mm sensor placed beside the
% ams OSRAM KW CWLPM3.TK emitter.
%
% Reused code blocks:
% - Source + tissue setup adapted from:
%   forward_simulations/sim_epigap_ocl450.m and adjusted to KW CWLPM3.TK.
% - Reflectance integration idea adapted from:
%   Example20_ReflectanceStatisticsAndCyclicBoundaries.m
% - "Only collected photons" depth sensitivity idea adapted from:
%   Example8_CollectedFluenceRate.m
%
% This script gives:
% 1) Reflected power on a 1x1 mm sensor vs lateral distance from LED.
% 2) Layer contribution of photons collected by the sensor
%    (Air / Epidermis / Dermis).

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

%% Geometry definition
MCmatlab.closeMCmatlabFigures();
model = MCmatlab.model;

% Thickness options (from OCT table, in micrometers)
USE_AVG_THICKNESS = false;
BODY_SITE = 'Temple'; % Ankle/Fingertip/External_wrist/Internal_wrist/Earlobe/Temple
thickness_um_map = struct();
thickness_um_map.Ankle = 153.648;
thickness_um_map.Fingertip = 229.636;
thickness_um_map.External_wrist = 168.872;
thickness_um_map.Internal_wrist = 146.828;
thickness_um_map.Earlobe = 154.264;
thickness_um_map.Temple = 117.172;
all_um = [thickness_um_map.Ankle, thickness_um_map.Fingertip, thickness_um_map.External_wrist, ...
          thickness_um_map.Internal_wrist, thickness_um_map.Earlobe, thickness_um_map.Temple];
if USE_AVG_THICKNESS
  thickness_um = mean(all_um);
else
  thickness_um = thickness_um_map.(BODY_SITE);
end
thickness_cm = thickness_um * 1e-4;
zAir_cm = 0.0020;
zEpidermis_cm = zAir_cm + thickness_cm;

model.G.nx                = 151;
model.G.ny                = 151;
model.G.nz                = 460;
model.G.Lx                = .5962; % [cm]
model.G.Ly                = .5962; % [cm]
model.G.Lz                = .2024; % [cm]

model.G.mediaPropertiesFunc = @mediaPropertiesFunc;
model.G.geomFunc          = @geometryDefinition;
model.G.geomFuncParams    = {thickness_cm};

model = plot(model,'G');

%% Monte Carlo setup
model.MC.simulationTimeRequested  = .1; % [min]
model.MC.matchedInterfaces        = true;
model.MC.boundaryType             = 1;
model.MC.wavelength               = linspace(350,800,91); % [nm], matching datasheet spectral plot range
model.MC.spectrumFunc             = @Sfunc;
% KW CWLPM3.TK typical radiant flux ~1.54 W at IF=1 A (datasheet/product page).
model.MC.P                        = 1.540; % [W]
% Keep tissue optics aligned with sim_epigap_ocl450_lambda.m
model.G.mediaPropParams           = {thickness_cm, model.MC.wavelength};

% KW CWLPM3.TK LED-like source.
% Geometric footprint from package dimensions L x W = 1.9 x 1.5 mm.
% (LES is not explicitly tabulated in the datasheet; package footprint used as proxy.)
model.MC.lightSource.sourceType   = 5;
model.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0;
model.MC.lightSource.focalPlaneIntensityDistribution.XWidth = 0.095; % [cm] half-width (1.9 mm side)
model.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0;
model.MC.lightSource.focalPlaneIntensityDistribution.YWidth = 0.075; % [cm] half-width (1.5 mm side)
model.MC.lightSource.angularIntensityDistribution.XDistr = 2; % Lambertian (~120 deg)
model.MC.lightSource.angularIntensityDistribution.YDistr = 2; % Lambertian (~120 deg)
model.MC.lightSource.xFocus       = 0; % [cm]
model.MC.lightSource.yFocus       = 0; % [cm]
model.MC.lightSource.zFocus       = 0.0020; % [cm]
model.MC.lightSource.theta        = 0;
model.MC.lightSource.phi          = 0;
model.MC.lightSource.psi          = 0;

baseModel = model; % Template model for extra runs

%% Sensor geometry and distance sweep
sensorSide_cm = 0.1; % 1 mm
sensorHalf_cm = sensorSide_cm/2;
sensorArea_cm2 = sensorSide_cm^2;

% Distances are defined as edge-to-edge gap from emitter boundary.
gapSweep_cm = linspace(0,0.25,21); % 0 to 2.5 mm
emitterHalfX_cm = model.MC.lightSource.focalPlaneIntensityDistribution.XWidth;
emitterHalfY_cm = model.MC.lightSource.focalPlaneIntensityDistribution.YWidth;
sensorCenterX_sweep_cm = emitterHalfX_cm + sensorHalf_cm + gapSweep_cm;
sensorCenterY_cm = 0;

%% Run one MC simulation and compute reflected power vs distance
model = runMonteCarlo(baseModel);
model = plot(model,'MC');

NIz = model.MC.normalizedIrradiance_zneg;
dx = model.G.dx;
dy = model.G.dy;
xCenters = linspace(-model.G.Lx/2 + dx/2, model.G.Lx/2 - dx/2, model.G.nx);
yCenters = linspace(-model.G.Ly/2 + dy/2, model.G.Ly/2 - dy/2, model.G.ny);
[Xc, Yc] = ndgrid(xCenters, yCenters);

if ndims(NIz) == 3
  NIxy = sum(NIz,3); % Summed over wavelengths
else
  NIxy = NIz;
end

sensorFractionSweep = zeros(size(gapSweep_cm));
for i = 1:numel(gapSweep_cm)
  sensorMask = abs(Xc - sensorCenterX_sweep_cm(i)) <= sensorHalf_cm & ...
               abs(Yc - sensorCenterY_cm) <= sensorHalf_cm;
  sensorFractionSweep(i) = sum(NIxy(sensorMask)) * dx * dy;
end

sensorPowerSweep_W = model.MC.P * sensorFractionSweep;

% Report nearest case ("just beside", gap = 0)
fprintf('\n--- 1x1 mm sensor, adjacent to LED (gap = 0 mm) ---\n');
fprintf('Sensor center [cm]: x = %.4f, y = %.4f\n', sensorCenterX_sweep_cm(1), sensorCenterY_cm);
fprintf('Sensor reflected fraction: %.6e (%.4f%% of launched power)\n', ...
  sensorFractionSweep(1), 100*sensorFractionSweep(1));
fprintf('Sensor reflected power:    %.6e W\n', sensorPowerSweep_W(1));
fprintf('---------------------------------------------------\n\n');

%% Plot: reflected power vs sensor distance
figure('Name','Reflected power vs sensor distance');
plot(gapSweep_cm*10, sensorPowerSweep_W, 'LineWidth', 2); % cm -> mm
xlabel('Sensor gap from LED edge [mm]');
ylabel('Reflected power on 1x1 mm sensor [W]');
title('Reflected power vs distance from emitter');
grid on;

figure('Name','Reflected fraction vs sensor distance');
semilogy(gapSweep_cm*10, sensorFractionSweep, 'LineWidth', 2);
xlabel('Sensor gap from LED edge [mm]');
ylabel('Reflected fraction on 1x1 mm sensor [-]');
title('Collected reflected fraction vs distance');
grid on;

%% Plot top boundary reflected irradiance and some sensor positions
figure('Name','Top boundary reflected irradiance');
imagesc(xCenters,yCenters,NIxy');
axis image;
set(gca,'YDir','normal');
xlabel('x [cm]');
ylabel('y [cm]');
title('normalizedIrradiance\_zneg (summed over \lambda)');
colorbar;
hold on;
hEmitter = rectangle('Position',[-emitterHalfX_cm,-emitterHalfY_cm,2*emitterHalfX_cm,2*emitterHalfY_cm], ...
  'EdgeColor','c','LineWidth',1.5,'LineStyle','--');
idxShow = unique([1, round(numel(gapSweep_cm)/2), numel(gapSweep_cm)]);
hSensors = gobjects(numel(idxShow),1);
sensorColors = [1 1 0; 0 1 0; 1 0 1]; % near/mid/far
for k = 1:numel(idxShow)
  i = idxShow(k);
  hSensors(k) = rectangle('Position',[sensorCenterX_sweep_cm(i)-sensorHalf_cm, sensorCenterY_cm-sensorHalf_cm, ...
    sensorSide_cm, sensorSide_cm], 'EdgeColor',sensorColors(k,:), 'LineWidth',1.2);
end
% Robust legend for MATLAB versions where rectangle objects are not legend-able.
hLegEmitter = plot(nan,nan,'c--','LineWidth',1.5);
hLegNear = plot(nan,nan,'-','Color',sensorColors(1,:),'LineWidth',1.2);
hLegMid  = plot(nan,nan,'-','Color',sensorColors(2,:),'LineWidth',1.2);
hLegFar  = plot(nan,nan,'-','Color',sensorColors(3,:),'LineWidth',1.2);
legend([hLegEmitter hLegNear hLegMid hLegFar], ...
  {'Emitter footprint','Sensor near','Sensor mid','Sensor far'}, 'Location','best');
hold off;

%% Layer-origin estimate for collected photons (optional)
% NOTE:
% This estimates from which layer the collected photons come by using
% "onlyCollected" deposition + normalizedFluenceRate.
RUN_DEPTH_ANALYSIS = true;
depthGapSamples_cm = [0, 0.05, 0.10, 0.20]; % 0, 0.5, 1.0, 2.0 mm
depthSimTime_min = 0.20; % Used only if depthUseNPhotons = false
depthUseNPhotons = true;
depthPhotonsRequested = 2e6; % Per-gap photons for stable layer percentages
maxDepthGap_cm = model.G.Lx/2 - (emitterHalfX_cm + sensorHalf_cm);
depthGapSamples_cm = depthGapSamples_cm(depthGapSamples_cm <= maxDepthGap_cm);
if isempty(depthGapSamples_cm)
  error('All depthGapSamples are outside simulation domain. Reduce gap values.');
end

if RUN_DEPTH_ANALYSIS
  zCenters_cm = linspace(model.G.dz/2, model.G.Lz - model.G.dz/2, model.G.nz);
  depthProfiles = zeros(numel(depthGapSamples_cm), model.G.nz);
  depthPower_W = zeros(size(depthGapSamples_cm));

  % Circular collector with same area as 1x1 mm square sensor.
  % A_circle = pi*(d/2)^2 = sensorArea => d = 2*sqrt(A/pi)
  sensorDiamEq_cm = 2*sqrt(sensorArea_cm2/pi);

  fprintf('Layer-origin analysis (onlyCollected photons):\n');
  for i = 1:numel(depthGapSamples_cm)
    depthModel = baseModel;
    if depthUseNPhotons
      depthModel.MC.nPhotonsRequested = depthPhotonsRequested;
      depthModel.MC.simulationTimeRequested = depthSimTime_min;
    else
      depthModel.MC.nPhotonsRequested = NaN;
      depthModel.MC.simulationTimeRequested = depthSimTime_min;
    end
    depthModel.MC.useLightCollector = true;
    depthModel.MC.calcNormalizedFluenceRate = true;

    depthModel.MC.lightCollector.x = emitterHalfX_cm + sensorHalf_cm + depthGapSamples_cm(i);
    depthModel.MC.lightCollector.y = sensorCenterY_cm;
    depthModel.MC.lightCollector.z = 0; % Top boundary
    depthModel.MC.lightCollector.theta = 0;
    depthModel.MC.lightCollector.phi = pi/2;
    depthModel.MC.lightCollector.f = Inf;
    depthModel.MC.lightCollector.diam = sensorDiamEq_cm;
    depthModel.MC.lightCollector.fieldSize = sensorSide_cm;
    depthModel.MC.lightCollector.NA = 1.0;
    depthModel.MC.lightCollector.res = 1;

    depthModel.MC.depositionCriteria.onlyCollected = true;
    depthModel.MC.depositionCriteria.evaluateOnlyAtEndOfLife = true;

    depthModel = runMonteCarlo(depthModel);

    collectedFraction = sum(depthModel.MC.lightCollector.image(:));
    depthPower_W(i) = depthModel.MC.P * collectedFraction;
    if collectedFraction <= 0
      fprintf('    NOTE: no collected photons for this gap (increase depthPhotonsRequested or depthSimTime_min).\n');
    end

    NFR = depthModel.MC.normalizedFluenceRate;
    if numel(NFR) > 1
      if ndims(NFR) == 4
        prof = squeeze(sum(sum(NFR,1),2)); % nz x nLambda or nz x 1
        if isvector(prof)
          profZ = reshape(prof,1,[]);
        else
          profZ = sum(prof,2).';
        end
      else
        profZ = squeeze(sum(sum(NFR,1),2)).';
      end

      profZ = max(profZ,0);
      if sum(profZ) > 0
        depthProfiles(i,:) = profZ ./ sum(profZ);
      end
    end

    fprintf('  gap = %4.1f mm -> P = %.3e W, collected photons = %.0f\n', ...
      depthGapSamples_cm(i)*10, depthPower_W(i), depthModel.MC.nPhotonsCollected);
  end
  fprintf('\n');

  % Layer-wise contributions (Air / Epidermis / Dermis)
  isAir = zCenters_cm <= zAir_cm;
  isEpidermis = zCenters_cm > zAir_cm & zCenters_cm <= zEpidermis_cm;
  isDermis = zCenters_cm > zEpidermis_cm;
  layerFrac = [sum(depthProfiles(:,isAir),2), ...
               sum(depthProfiles(:,isEpidermis),2), ...
               sum(depthProfiles(:,isDermis),2)];
  layerPct = 100*layerFrac;

  fprintf('Layer contributions of collected photons:\n');
  for i = 1:numel(depthGapSamples_cm)
    fprintf('  gap = %4.1f mm -> Air: %5.2f%%, Epidermis: %5.2f%%, Dermis: %5.2f%%\n', ...
      depthGapSamples_cm(i)*10, layerPct(i,1), layerPct(i,2), layerPct(i,3));
  end
  fprintf('\n');

  figure('Name','Layer contributions vs sensor distance');
  bar(depthGapSamples_cm*10, layerPct, 'stacked');
  xlabel('Sensor gap from LED edge [mm]');
  ylabel('Collected-photon contribution [%]');
  title('Air / Epidermis / Dermis contributions');
  legend({'Air','Epidermis','Dermis'}, 'Location','best');
  grid on;
end

%% Spectrum function
function spectralpower = Sfunc(wavelength)
  % Approximate white-LED relative spectrum for KW CWLPM3.TK from datasheet
  % spectral plot: blue pump + broad phosphor band.
  Ablue = 1.00;   muBlue = 452;  sBlue = 18;
  Aphos = 1.55;   muPhos = 565;  sPhos = 78;
  spectralpower = Ablue*exp(-0.5*((wavelength-muBlue)./sBlue).^2) + ...
                  Aphos*exp(-0.5*((wavelength-muPhos)./sPhos).^2);
  spectralpower = max(spectralpower,0);
end

%% Geometry function(s)
function M = geometryDefinition(X,Y,Z,parameters)
  zAir = 0.0020;
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));     % Air
  M(Z > zAir) = 2;       % Epidermis
  M(Z > zEpidermis) = 3; % Dermis
end

%% Media Properties function (Shimojo 2020, wavelength-dependent)
function mediaProperties = mediaPropertiesFunc(~)
  mediaProperties = MCmatlab.mediumProperties;

  % Tabulated wavelengths [nm]
  w_tab = [405 532 595 632 694 755 800 980 1064];

  % Epidermis: mua, mus' in mm^-1
  mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.17 0.13];
  musp_epi_mm = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.17 2.85];

  % Dermis: mua, mus' in mm^-1
  mua_derm_mm  = [0.43 0.10 0.07 0.07 0.06 0.05 0.05 0.07 0.05];
  musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.45 1.34];

  % Wavelength-dependent g(lambda)
  g_func = @(w) min(max(0.62 + 0.00029 .* w, 0.0), 0.99);

  % Interpolation helpers (mm^-1 -> cm^-1)
  mua_epi_func  = @(w) 10 .* interp1(w_tab, mua_epi_mm,  w, 'pchip', 'extrap');
  musp_epi_func = @(w) 10 .* interp1(w_tab, musp_epi_mm, w, 'pchip', 'extrap');
  mua_der_func  = @(w) 10 .* interp1(w_tab, mua_derm_mm,  w, 'pchip', 'extrap');
  musp_der_func = @(w) 10 .* interp1(w_tab, musp_derm_mm, w, 'pchip', 'extrap');

  mus_epi_func  = @(w) musp_epi_func(w) ./ (1 - g_func(w));
  mus_der_func  = @(w) musp_der_func(w) ./ (1 - g_func(w));

  j=1;
  mediaProperties(j).name = 'air';
  mediaProperties(j).mua  = 1e-8;
  mediaProperties(j).mus  = 1e-8;
  mediaProperties(j).g    = 1;

  j=2;
  mediaProperties(j).name = 'epidermis';
  mediaProperties(j).mua  = mua_epi_func; % [cm^-1]
  mediaProperties(j).mus  = mus_epi_func; % [cm^-1]
  mediaProperties(j).g    = g_func;       % wavelength-dependent

  j=3;
  mediaProperties(j).name = 'dermis';
  mediaProperties(j).mua  = mua_der_func; % [cm^-1]
  mediaProperties(j).mus  = mus_der_func; % [cm^-1]
  mediaProperties(j).g    = g_func;       % wavelength-dependent
end

%% Description
% OCT-based two-layer tissue model with EPIGAP OSA OCL-450 GIR-X-T broadband LED.
% Optical properties from Shimojo (2020), wavelength-dependent mua, mus', g(lambda).

%% MCmatlab abbreviations
% G: Geometry, MC: Monte Carlo, FMC: Fluorescence Monte Carlo, HS: Heat
% simulation, M: Media array, FR: Fluence rate, FD: Fractional damage.

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

%% Geometry definition
MCmatlab.closeMCmatlabFigures();
model = MCmatlab.model;

% Thickness options (from OCT table, in micrometers)
% If USE_AVG_THICKNESS = true, uses mean of all body sites.
% Otherwise set BODY_SITE to one of: Ankle, Fingertip, External_wrist, Internal_wrist, Earlobe, Temple
USE_AVG_THICKNESS = false;
BODY_SITE = 'Ankle';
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

% NOTE: Full OCT lateral resolution is typically too large for MCmatlab
% runs. Keep physical size but downsample nx/ny for feasibility.
model.G.nx                = 151; % Number of bins in the x direction
model.G.ny                = 151; % Number of bins in the y direction
model.G.nz                = 460; % Number of bins in the z direction
model.G.Lx                = .5962; % [cm] x size of simulation cuboid
model.G.Ly                = .5962; % [cm] y size of simulation cuboid
model.G.Lz                = .2024; % [cm] z size of simulation cuboid

model.G.mediaPropertiesFunc = @mediaPropertiesFunc; % Media properties defined as a function at the end of this file
model.G.mediaPropParams    = {thickness_cm, model.MC.wavelength};
model.G.geomFunc          = @geometryDefinition; % Function to use for defining the distribution of media in the cuboid. Defined at the end of this m file.
model.G.geomFuncParams    = {thickness_cm};

model = plot(model,'G');

%% Monte Carlo simulation
model.MC.simulationTimeRequested  = .1; % [min] Time duration of the simulation
model.MC.matchedInterfaces        = true; % Assumes all refractive indices are the same
model.MC.boundaryType             = 1; % 0: No escaping boundaries, 1: All cuboid boundaries are escaping, 2: Top cuboid boundary only is escaping, 3: Top and bottom boundaries are escaping, while the side boundaries are cyclic

% Broadband wavelength grid
model.MC.wavelength               = linspace(420,1100,81); % [nm]
model.MC.spectrumFunc             = @Sfunc; % LED spectral power (relative)
model.MC.P                        = 0.173; % [W] Lambertian estimate: Phi ~= pi * Ie (Ie=55 mW/sr)

% Pass wavelength grid to media properties
model.G.mediaPropParams           = {thickness_cm, model.MC.wavelength};

% LED-like emitter: rectangular top-hat + Lambertian angular distribution
model.MC.lightSource.sourceType   = 5; % X/Y factorizable beam (LED-like)

% Approximate emitting window (square)
% Default aperture side 2.75 mm -> half-width 1.375 mm = 0.1375 cm
model.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0; % 0: Top-hat
model.MC.lightSource.focalPlaneIntensityDistribution.XWidth = 0.1375; % [cm]
model.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0; % 0: Top-hat
model.MC.lightSource.focalPlaneIntensityDistribution.YWidth = 0.1375; % [cm]

% Lambertian (cosine) angular distribution
model.MC.lightSource.angularIntensityDistribution.XDistr = 2; % 2: Cosine (Lambertian)
model.MC.lightSource.angularIntensityDistribution.YDistr = 2; % 2: Cosine (Lambertian)

% Place LED just above tissue surface (zAir = 0.002 cm)
model.MC.lightSource.xFocus       = 0; % [cm]
model.MC.lightSource.yFocus       = 0; % [cm]
model.MC.lightSource.zFocus       = 0.0020; % [cm] at air/skin interface
model.MC.lightSource.theta        = 0; % [rad]
model.MC.lightSource.phi          = 0; % [rad]
model.MC.lightSource.psi          = 0; % [rad]

% Spectrum plot options
PLOT_LOG_Y = true;

%% Plot LED spectrum (relative)
wl = model.MC.wavelength;
spec = arrayfun(model.MC.spectrumFunc, wl);
figure('Name','EPIGAP OCL-450 Spectrum');
plot(wl, spec ./ max(spec), 'LineWidth', 2);
xlabel('Wavelength [nm]');
ylabel('Relative power');
title('Source Spectrum (normalized)');
if PLOT_LOG_Y; set(gca,'YScale','log'); end
grid on;

% Run and plot
model = runMonteCarlo(model);
model = plot(model,'MC');

%% Spectrum function
function spectralpower = Sfunc(wavelength)
  % 3-Gaussian + constant fit (datasheet)
  A1 = 7.94691253;  mu1 = 452.197291;  s1 = 8.82327200;
  A2 = 0.883882657; mu2 = 545.678857;  s2 = 129.942142;
  A3 = 0.797194858; mu3 = 915.352336;  s3 = 50.4604213;
  c  = 0.107246883;
  spectralpower = A1*exp(-0.5*((wavelength-mu1)./s1).^2) + ...
                  A2*exp(-0.5*((wavelength-mu2)./s2).^2) + ...
                  A3*exp(-0.5*((wavelength-mu3)./s3).^2) + c;
end

%% Geometry function(s)
function M = geometryDefinition(X,Y,Z,parameters)
  % Epidermal thickness passed as parameter (cm)
  zAir = 0.0020;        % 20 µm air layer
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));    % Air
  M(Z > zAir) = 2;      % Epidermis
  M(Z > zEpidermis) = 3; % Dermis
end

%% Media Properties function (Shimojo 2020)
function mediaProperties = mediaPropertiesFunc(parameters)
  mediaProperties = MCmatlab.mediumProperties;

  wl = parameters{2}; % [nm]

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

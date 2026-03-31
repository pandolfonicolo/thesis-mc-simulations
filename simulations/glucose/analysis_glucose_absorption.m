%% Description
% Semi-analytical glucose sensing feasibility analysis (Option C).
%
% Instead of two noisy MC runs at different glucose concentrations, we:
%   1. Run MC at baseline μ_a_derma(λ) → R₀(λ)
%   2. Run MC with μ_a_derma perturbed by +10% → R₊(λ)
%   3. Extract mean optical path in dermis:
%        ⟨L_derma⟩(λ) = −ln(R₊/R₀) / Δμ_a_pert(λ)
%   4. Analytically compute glucose differential reflectance:
%        ΔR/R(λ) = −Δμ_a_glu(λ) · ⟨L_derma⟩(λ)
%
% This eliminates MC noise from the glucose signal entirely.
%
% Full VIS-NIR range 400–1800 nm.  Glucose absorption bands:
%   ~960  nm — O–H stretch 2nd overtone (overlaps water)
%   ~1050 nm — C–H combination
%   ~1550 nm — 1st overtone C–H  (strong)
%   ~1700 nm — 1st overtone C–H  (strong)
%
% References:
%   Hemoglobin: Prahl/OMLC (Gratzer & Kollias)
%   Water:      Hale & Querry, Appl. Opt. 12(3), 1973
%   Glucose:    Amerov 2004, Kohl 2003, Maruo 2003
%   Scattering: Shimojo 2020 + Bashkatov 2005
%
% Outputs:
%   1) Baseline reflectance R₀(λ) + baseline μ_a spectra
%   2) Mean optical path length ⟨L_derma⟩(λ)
%   3) ΔR/R(λ) for glucose (clean, noise-free)
%   4) Absolute ΔP on sensor vs wavelength
%   5) Tables at different gaps

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

MCmatlab.closeMCmatlabFigures();

%% ========  USER PARAMETERS  ========
P_W             = 1.0;        % [W]
emitterHalfX_cm = 0.05;      % 1.08 mm side
emitterHalfY_cm = 0.05;
sensorSide_cm   = 0.1;        % 1 mm sensor
BODY_SITE       = 'Temple';
USE_AVG_THICKNESS = false;

% Blood
USE_SITE_VAD = true;
VAD_pct_map = struct( ...
  'Ankle',17.43, 'Fingertip',36.40, 'External_wrist',22.57, ...
  'Internal_wrist',20.46, 'Earlobe',40.05, 'Temple',32.80);
if USE_SITE_VAD
  VAD = VAD_pct_map.(BODY_SITE) / 100;
else
  VAD = 0.05;
end
SpO2     = 0.65;
W_dermis = 0.65;
F_dermis = 0.05;  % Fat/lipid volume fraction in dermis (Jacques 2013: 0.02–0.15)

% Glucose concentrations to compare [mM]
C_glu_low  = 5;    % normoglycemia  (~90 mg/dL)
C_glu_high = 20;   % hyperglycemia (~360 mg/dL)
DeltaC_glu = C_glu_high - C_glu_low;  % 15 mM

% Perturbation fraction for mean-path-length extraction
mua_pert_frac = 0.10;  % 10% increase in dermis μ_a

% Fixed emitter-sensor gap for spectral analysis [cm]
sensorGap_cm = 0.05;  % 0.5 mm

% Wavelength sweep — focused on glucose-sensitive bands
% Band 1: 800-850 nm (reference, glucose ~0)
% Band 2: 900-1100 nm (C-H combination)
% Band 3: 1500-1750 nm (C-H 1st overtone, strongest)
lambdaVec = [800 850  900 920 940 960 980 1000 1020 1040 1060 1080 1100  1500 1550 1600 1650 1700 1750];
nPhotonsPerLambda = 3e6;

%% Glucose extinction spectrum (for analytical ΔR/R)
% Same tables as in mediaPropertiesFunc — here for post-processing
nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 ...
           1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 ...
           1600 1650 1700 1750 1800];
eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 ...
           0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 ...
           0.20 0.22 0.35 0.28 0.15];
% Δμ_a from glucose [cm^-1] at each analysis wavelength
Delta_mua_glu = (DeltaC_glu / 1000) .* interp1(nm_glu, eps_glu, lambdaVec, 'pchip', 'extrap');

%% Baseline dermis μ_a spectrum (for computing perturbation size)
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
mua_blood_base = SpO2 .* interp1(nm_Hb, mua_HbO2_tab, lambdaVec, 'pchip','extrap') + ...
                (1-SpO2) .* interp1(nm_Hb, mua_Hb_tab,   lambdaVec, 'pchip','extrap');
mua_water_base = interp1(nm_w, mua_water_tab, lambdaVec, 'pchip','extrap');
% Fat/lipid absorption [cm^-1] — van Veen et al., JBO 10(5), 2005
nm_fat = [400 500 600 700 800 900 930 1000 1100 1200 1210 1300 1400 1500 1600 1700 1720 1750 1800];
mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3 0.2 0.4 0.5 0.3 0.3 0.4 0.5 1.2 1.6 1.3 0.8];
mua_fat_base = interp1(nm_fat, mua_fat_tab, lambdaVec, 'pchip','extrap');
% Baseline dermis μ_a: complete Jacques 2013 model
% μ_a = VAD·μ_blood + W·μ_water + F·μ_fat + μ_baseline
% Baseline tissue absorption (collagen etc.) ~0.1 cm^-1 (Salomatina 2006)
mua_baseline_tissue = 0.1;  % [cm^-1] — collagen/structural proteins
mua_derma_baseline = VAD .* mua_blood_base + W_dermis .* mua_water_base + ...
                     F_dermis .* mua_fat_base + mua_baseline_tissue;
Delta_mua_pert = mua_pert_frac .* mua_derma_baseline;  % actual perturbation [cm^-1]
%% ====================================

%% Tissue
thickness_um_map = struct( ...
  'Ankle',153.648, 'Fingertip',229.636, 'External_wrist',168.872, ...
  'Internal_wrist',146.828, 'Earlobe',154.264, 'Temple',117.172);
if USE_AVG_THICKNESS
  all_um = structfun(@(x) x, thickness_um_map);
  thickness_cm = mean(all_um) * 1e-4;
else
  thickness_cm = thickness_um_map.(BODY_SITE) * 1e-4;
end
zAir_cm       = 0.0020;
zEpidermis_cm = zAir_cm + thickness_cm;

%% Sensor geometry
sensorHalf_cm  = sensorSide_cm / 2;
sensorArea_cm2 = sensorSide_cm^2;
sensorCenterX_cm = emitterHalfX_cm + sensorHalf_cm + sensorGap_cm;

fprintf('Glucose analysis — semi-analytical (Option C)\n');
fprintf('  Site: %s, VAD = %.1f%%, gap = %.1f mm\n', BODY_SITE, VAD*100, sensorGap_cm*10);
fprintf('  ΔC_glu = %d mM (%d→%d mM), perturbation = %.0f%%\n', ...
  DeltaC_glu, C_glu_low, C_glu_high, mua_pert_frac*100);
fprintf('  %d wavelengths from %d to %d nm, %g photons each\n\n', ...
  numel(lambdaVec), lambdaVec(1), lambdaVec(end), nPhotonsPerLambda);

%% Run per-wavelength MC: baseline + perturbed μ_a
reflFrac_base = zeros(size(lambdaVec));
reflFrac_pert = zeros(size(lambdaVec));

tStart = tic;
for iPert = 1:2
  if iPert == 1
    pertFrac = 0;       % baseline
    labelPert = 'BASELINE';
  else
    pertFrac = mua_pert_frac;  % +10%
    labelPert = sprintf('+%.0f%%', mua_pert_frac*100);
  end
  fprintf('--- Dermis μ_a: %s ---\n', labelPert);

  for iL = 1:numel(lambdaVec)
    lam = lambdaVec(iL);

    mdl = MCmatlab.model;
    mdl.G.nx = 81;  mdl.G.ny = 81;  mdl.G.nz = 120;
    mdl.G.Lx = 0.60;  mdl.G.Ly = 0.60;  mdl.G.Lz = 0.20;
    mdl.G.mediaPropertiesFunc = @mediaPropertiesFunc;
    mdl.G.geomFunc            = @geometryDefinition;
    mdl.G.geomFuncParams      = {thickness_cm};

    mdl.MC.simulationTimeRequested = 5;
    mdl.MC.nPhotonsRequested       = nPhotonsPerLambda;
    mdl.MC.matchedInterfaces       = true;
    mdl.MC.boundaryType            = 1;
    mdl.MC.wavelength              = lam;
    mdl.MC.P                       = P_W;
    % mediaPropParams: 7th element = perturbation fraction
    mdl.G.mediaPropParams = {thickness_cm, lam, VAD, SpO2, W_dermis, 0, pertFrac, F_dermis};

    mdl.MC.lightSource.sourceType  = 5;
    mdl.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0;
    mdl.MC.lightSource.focalPlaneIntensityDistribution.XWidth = emitterHalfX_cm;
    mdl.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0;
    mdl.MC.lightSource.focalPlaneIntensityDistribution.YWidth = emitterHalfY_cm;
    mdl.MC.lightSource.angularIntensityDistribution.XDistr    = 2;
    mdl.MC.lightSource.angularIntensityDistribution.YDistr    = 2;
    mdl.MC.lightSource.xFocus = 0;
    mdl.MC.lightSource.yFocus = 0;
    mdl.MC.lightSource.zFocus = zAir_cm;
    mdl.MC.lightSource.theta  = 0;
    mdl.MC.lightSource.phi    = 0;
    mdl.MC.lightSource.psi    = 0;

    mdl = runMonteCarlo(mdl);

    % Extract reflected fraction at sensor position
    NIz = mdl.MC.normalizedIrradiance_zneg;
    dx  = mdl.G.dx;  dy = mdl.G.dy;
    xC = linspace(-mdl.G.Lx/2+dx/2, mdl.G.Lx/2-dx/2, mdl.G.nx);
    yC = linspace(-mdl.G.Ly/2+dy/2, mdl.G.Ly/2-dy/2, mdl.G.ny);
    [Xc, Yc] = ndgrid(xC, yC);

    if ndims(NIz) == 3, NIxy = sum(NIz,3); else, NIxy = NIz; end

    mask = abs(Xc - sensorCenterX_cm) <= sensorHalf_cm & ...
           abs(Yc)                    <= sensorHalf_cm;
    frac = sum(NIxy(mask)) * dx * dy;

    if iPert == 1
      reflFrac_base(iL) = frac;
    else
      reflFrac_pert(iL) = frac;
    end

    elapsed = toc(tStart);
    total_done = (iPert-1)*numel(lambdaVec) + iL;
    total_all  = 2*numel(lambdaVec);
    eta = elapsed/total_done * (total_all - total_done);
    fprintf('  [%2d/%d] λ=%4.0f nm  frac=%.4e  (elapsed %.0fs, ETA %.0fs)\n', ...
      iL, numel(lambdaVec), lam, frac, elapsed, eta);
  end
end
fprintf('Total MC time: %.1f min\n\n', toc(tStart)/60);

%% Compute mean optical path length in dermis
% ⟨L_derma⟩(λ) = −ln(R₊/R₀) / Δμ_a_pert(λ)
% Handle edge cases (R=0) gracefully
validIdx = reflFrac_base > 0 & reflFrac_pert > 0;
L_derma_cm = zeros(size(lambdaVec));
L_derma_cm(validIdx) = -log(reflFrac_pert(validIdx) ./ reflFrac_base(validIdx)) ...
                        ./ Delta_mua_pert(validIdx);
L_derma_cm(~validIdx) = NaN;

%% Analytical glucose ΔR/R
% ΔR/R(λ) = −Δμ_a_glu(λ) · ⟨L_derma⟩(λ)
relDeltaR_glu = -Delta_mua_glu .* L_derma_cm;   % dimensionless
deltaP_glu_W  = P_W .* reflFrac_base .* relDeltaR_glu;  % [W]

%% --- Plots ---

% 1) Baseline optical properties
figure('Name','Tissue optical properties');
subplot(2,1,1);
semilogy(lambdaVec, mua_derma_baseline, 'r-o', 'LineWidth',1.5, 'DisplayName','\mu_a dermis');
hold on;
semilogy(lambdaVec, Delta_mua_glu, 'b-s', 'LineWidth',1.5, 'DisplayName','\Delta\mu_a glucose (15mM)');
hold off;
xlabel('Wavelength [nm]');
ylabel('\mu_a [cm^{-1}]');
title('Dermis absorption: baseline vs glucose change');
legend('Location','best'); grid on;

subplot(2,1,2);
plot(lambdaVec, Delta_mua_glu ./ mua_derma_baseline * 100, 'k-d', 'LineWidth',1.5);
xlabel('Wavelength [nm]');
ylabel('\Delta\mu_a^{glu} / \mu_a^{derma} [%]');
title('Glucose signal as fraction of total dermis absorption');
grid on;

% 2) Baseline reflectance
figure('Name','Baseline reflectance');
semilogy(lambdaVec, reflFrac_base, 'b-o', 'LineWidth',1.5);
xlabel('Wavelength [nm]');
ylabel('Reflected fraction on sensor [-]');
title(sprintf('Baseline reflectance R_0 (%s, gap=%.1fmm)', BODY_SITE, sensorGap_cm*10));
grid on;

% 3) Mean optical path in dermis
figure('Name','Mean path length in dermis');
plot(lambdaVec, L_derma_cm * 10, 'r-o', 'LineWidth', 2);  % in mm
xlabel('Wavelength [nm]');
ylabel('\langle L_{derma} \rangle [mm]');
title(sprintf('Mean optical path length in dermis (%s, gap=%.1fmm)', BODY_SITE, sensorGap_cm*10));
grid on;
yline(0, '--', 'Color', [.5 .5 .5]);

% 4) Glucose ΔR/R — the key result (CLEAN, noise-free)
figure('Name','Glucose differential reflectance');
plot(lambdaVec, relDeltaR_glu*100, 'k-d', 'LineWidth', 2, 'MarkerFaceColor','k');
xlabel('Wavelength [nm]');
ylabel('\DeltaR / R [%]');
title(sprintf('Glucose \\DeltaR/R: %d\\rightarrow%d mM (\\DeltaC=%dmM, %s)', ...
  C_glu_low, C_glu_high, DeltaC_glu, BODY_SITE));
yline(0, '--', 'Color', [.5 .5 .5]);
grid on;
% Annotate glucose absorption bands
hold on;
bandLambdas = [960 1050 1550 1700];
bandLabels  = {'O-H 2nd', 'C-H comb.', 'C-H 1st', 'C-H 1st'};
for ib = 1:numel(bandLambdas)
  xline(bandLambdas(ib), ':', bandLabels{ib}, 'Color',[.4 .4 .8], ...
    'LabelOrientation','horizontal','LabelVerticalAlignment','bottom');
end
hold off;

% 5) Absolute ΔP on sensor
figure('Name','Absolute glucose power change');
plot(lambdaVec, deltaP_glu_W*1e9, 'k-d', 'LineWidth', 2, 'MarkerFaceColor','k');
xlabel('Wavelength [nm]');
ylabel('\DeltaP on sensor [nW]');
title(sprintf('|\\DeltaP| from glucose (%d\\rightarrow%d mM, P_{in}=%.0fW)', ...
  C_glu_low, C_glu_high, P_W));
yline(0, '--', 'Color', [.5 .5 .5]);
grid on;

% 6) Combined summary figure
figure('Name','Summary');
subplot(2,2,1);
semilogy(lambdaVec, reflFrac_base, 'b-o', 'LineWidth',1.5);
xlabel('\lambda [nm]'); ylabel('R_0 [-]');
title('Baseline reflectance'); grid on;

subplot(2,2,2);
plot(lambdaVec, L_derma_cm*10, 'r-o', 'LineWidth',1.5);
xlabel('\lambda [nm]'); ylabel('\langle L \rangle [mm]');
title('Mean path in dermis'); grid on;

subplot(2,2,3);
plot(lambdaVec, relDeltaR_glu*100, 'k-d', 'LineWidth',2);
xlabel('\lambda [nm]'); ylabel('\DeltaR/R [%]');
title(sprintf('\\DeltaR/R (%d\\rightarrow%dmM)', C_glu_low, C_glu_high)); grid on;

subplot(2,2,4);
plot(lambdaVec, deltaP_glu_W*1e9, 'k-d', 'LineWidth',2);
xlabel('\lambda [nm]'); ylabel('\DeltaP [nW]');
title(sprintf('\\DeltaP (P_{in}=%.0fW)', P_W)); grid on;

sgtitle(sprintf('Glucose sensing feasibility — %s, gap=%.1fmm', BODY_SITE, sensorGap_cm*10));

%% Print summary table
fprintf('\n=== GLUCOSE SENSING FEASIBILITY (semi-analytical) ===\n');
fprintf('Site: %s | Gap: %.1f mm | ΔC: %d→%d mM (%d mM)\n', ...
  BODY_SITE, sensorGap_cm*10, C_glu_low, C_glu_high, DeltaC_glu);
fprintf('Perturbation: %.0f%% of dermis μ_a | Photons/λ: %.0e\n\n', ...
  mua_pert_frac*100, nPhotonsPerLambda);
fprintf('%6s  %10s  %10s  %10s  %12s  %10s\n', ...
  'λ[nm]', 'μ_a_derm', 'Δμ_a_glu', '⟨L⟩[mm]', 'ΔR/R [%]', 'ΔP [nW]');
for iL = 1:numel(lambdaVec)
  fprintf('%6.0f  %10.4f  %10.2e  %10.3f  %12.6f  %10.4f\n', ...
    lambdaVec(iL), mua_derma_baseline(iL), Delta_mua_glu(iL), ...
    L_derma_cm(iL)*10, relDeltaR_glu(iL)*100, deltaP_glu_W(iL)*1e9);
end

%% ============  LOCAL FUNCTIONS  ============

%% Geometry
function M = geometryDefinition(X,Y,Z,parameters)
  zAir = 0.0020;
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));
  M(Z > zAir)       = 2;
  M(Z > zEpidermis) = 3;
end

%% Media properties — with optional μ_a perturbation in dermis
% Extended literature data covering 400–1800 nm.
function mediaProperties = mediaPropertiesFunc(parameters)
  mediaProperties = MCmatlab.mediumProperties;

  % Unpack: {thickness, wavelength, VAD, SpO2, W_dermis, C_glu, mua_pert_frac, F_dermis}
  VAD           = parameters{3};
  SpO2          = parameters{4};
  W_dermis      = parameters{5};
  C_glu_mM      = parameters{6};  % glucose conc [mM] (0 for perturbative analysis)
  mua_pert_frac = parameters{7};  % fractional perturbation of dermis μ_a (0 or 0.10)
  F_dermis      = parameters{8};  % fat/lipid volume fraction in dermis

  % ================================================================
  %  Hemoglobin absorption [cm^-1] for whole blood (150 g Hb/L)
  %  Source: S. Prahl / OMLC, compiled from Gratzer & Kollias.
  %  Tabulated at selected wavelengths covering 400–1800 nm.
  % ================================================================
  nm_Hb = [400 420 450 500 532 550 570 585 600 630 660 700 750 800 850 900 950 1000 1050 1100 1200 1300 1400 1500 1600 1700 1800];
  % HbO2 [cm^-1] whole blood
  mua_HbO2_tab = [90.8 244.8 52.0 21.2 28.0 36.4 41.2 25.2 3.2  0.46 0.32 0.52 0.76 0.84 0.76 0.64 0.68 0.68 0.64 0.56 0.48 0.44 0.36 0.32 0.30 0.28 0.26];
  % Hb (deoxy) [cm^-1] whole blood
  mua_Hb_tab   = [120.0 180.0 76.0 11.6 6.0  12.8 38.0 33.6 16.0 2.6  3.2  0.80 0.52 0.64 0.68 0.64 0.60 0.56 0.52 0.48 0.42 0.38 0.34 0.30 0.28 0.26 0.24];

  mua_blood_func = @(w) SpO2    .* interp1(nm_Hb, mua_HbO2_tab, w, 'pchip','extrap') + ...
                       (1-SpO2) .* interp1(nm_Hb, mua_Hb_tab,   w, 'pchip','extrap');

  % ================================================================
  %  Water absorption [cm^-1]
  %  Source: Hale & Querry, Applied Optics 12(3), 1973.
  %  + Kou et al., Applied Optics 32(19), 1993 for NIR crosscheck.
  % ================================================================
  nm_w = [400 450 500 550 600 650 700 750 800 850 900 950 1000 1050 1100 1150 1200 1250 1300 1350 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  mua_water_tab = [0.00058 0.00030 0.00025 0.00040 0.0024 0.0032 0.0058 0.026 0.021 0.042 0.070 0.28 0.48 0.56 0.38 0.62 1.10 1.38 1.22 1.60 12.0 32.0 22.0 10.2 7.2 5.8 8.0 13.0 22.0];

  mua_water_func = @(w) interp1(nm_w, mua_water_tab, w, 'pchip','extrap');

  % ================================================================
  %  Glucose molar extinction [cm^-1 per M] (napierian)
  %  Sources: Amerov et al., Appl. Spectrosc. 58(10), 2004 (800–1100)
  %           Kohl et al., Optics Letters 28(6), 2003
  %           Maruo et al., IEEE J Sel Top Quant Elect, 2003 (1300–1800)
  %  Note: below 800 nm glucose is essentially transparent.
  % ================================================================
  nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 0.20 0.22 0.35 0.28 0.15];

  mua_glu_func = @(w) (C_glu_mM / 1000) .* interp1(nm_glu, eps_glu, w, 'pchip', 'extrap');

  % ================================================================
  %  Fat/lipid absorption [cm^-1]
  %  Source: van Veen et al., JBO 10(5), 2005.
  %  Peaks at ~930, ~1210, ~1720 nm (C-H stretch overtones).
  % ================================================================
  nm_fat = [400 500 600 700 800 900 930 1000 1100 1200 1210 1300 1400 1500 1600 1700 1720 1750 1800];
  mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3 0.2 0.4 0.5 0.3 0.3 0.4 0.5 1.2 1.6 1.3 0.8];
  mua_fat_func = @(w) interp1(nm_fat, mua_fat_tab, w, 'pchip', 'extrap');

  % Baseline tissue absorption (collagen, structural proteins)
  % Source: Salomatina et al., JBO 11(6), 2006.
  mua_baseline_tissue = 0.1;  % [cm^-1] — approximately wavelength-independent in NIR

  % ================================================================
  %  Epidermis & Dermis scattering (Shimojo 2020 + Bashkatov 2005)
  %  Extended to 1800 nm using power-law fit: μs'(λ) ∝ λ^{-b}
  % ================================================================
  w_tab_scat = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  % Epidermis μs' [mm^-1] — Shimojo + power-law extrapolation
  musp_epi_mm  = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.30 3.17 2.85 2.40 1.90 1.55 1.30];
  % Dermis μs' [mm^-1]
  musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.60 1.45 1.34 1.10 0.85 0.68 0.56];

  % Epidermis μa [mm^-1] — Shimojo + melanin power-law decay
  w_tab_epi_a = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.22 0.17 0.13 0.10 0.08 0.07 0.06];

  g_func = @(w) min(max(0.62 + 0.00029.*w, 0.0), 0.99);

  mua_epi_func  = @(w) 10 .* interp1(w_tab_epi_a, mua_epi_mm,  w, 'pchip', 'extrap');
  musp_epi_func = @(w) 10 .* interp1(w_tab_scat,  musp_epi_mm, w, 'pchip', 'extrap');
  mus_epi_func  = @(w) musp_epi_func(w) ./ (1 - g_func(w));

  musp_der_func = @(w) 10 .* interp1(w_tab_scat, musp_derm_mm, w, 'pchip', 'extrap');
  mus_der_func  = @(w) musp_der_func(w) ./ (1 - g_func(w));

  % Complete dermis μ_a: Jacques 2013 full model
  % μ_a = VAD·μ_blood + W·μ_water + F·μ_fat + μ_baseline + C_glu·ε_glu
  % Perturbation (1+frac) applies to the tissue background, not glucose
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

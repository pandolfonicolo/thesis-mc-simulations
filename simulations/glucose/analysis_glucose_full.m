%% Description
% Glucose sensing feasibility analysis — v2 (absorption + scattering).
%
% Extends the semi-analytical perturbative MC approach to account for both
% glucose-induced changes in tissue optical properties:
%   (A) Absorption:  glucose molecular absorption bands (C–H, O–H overtones)
%   (B) Scattering:  refractive-index matching between ISF and collagen
%
% Method — first-order perturbation theory with 3 MC runs per wavelength:
%   1. Baseline MC:              R₀(λ)
%   2. MC with dermis μ_a + 10%: R_a(λ)   → absorption sensitivity
%   3. MC with dermis μ_s' − 5%: R_s(λ)   → scattering sensitivity
%
% Extracted sensitivities:
%   ⟨L_derma⟩(λ) = −ln(R_a/R₀) / Δμ_a_pert           [cm]
%   S_μs'(λ)     =  ln(R_s/R₀) / (Δμ_s'/μ_s')_pert    [dimensionless]
%
% Glucose signal (analytical, noise-free):
%   ΔR/R|_abs  = −Δμ_a^glu(λ) · ⟨L_derma⟩(λ)
%   ΔR/R|_scat =  S_μs'(λ) · (Δμ_s'/μ_s')_glu
%   ΔR/R|_tot  =  ΔR/R|_abs + ΔR/R|_scat
%
% Glucose-induced scattering change model (Mie theory, weak contrast):
%   μ_s' ∝ (m − 1)²,  m = n_scatterer / n_medium
%   Δμ_s'/μ_s' = −2 · α · ΔC / (n_col − n_ISF)
%   where α = dn/dC ≈ 2.73×10⁻⁵ RIU/mM (Larin et al. 2002)
%
% References:
%   Hemoglobin: Prahl/OMLC (Gratzer & Kollias)
%   Water:      Hale & Querry, Applied Optics 12(3), 1973
%   Glucose absorption:  Amerov 2004, Kohl 2003, Maruo 2003
%   Glucose RI matching: Larin et al., J. Biomed. Opt. 7(1), 2002
%                         Tuchin et al., J. Biomed. Opt. 7(3), 2002
%   Fat/lipid:  van Veen et al., JBO 10(5), 2005
%   Scattering: Shimojo 2020 + Bashkatov 2005

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

MCmatlab.closeMCmatlabFigures();

%% ========  USER PARAMETERS  ========
P_W             = 1.0;        % [W] emitter optical power
emitterHalfX_cm = 0.05;      % half-width of emitter [cm]
emitterHalfY_cm = 0.05;
sensorSide_cm   = 0.1;        % sensor side length [cm]
BODY_SITE       = 'Temple';
USE_AVG_THICKNESS = false;

% Blood parameters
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
W_dermis = 0.65;     % water volume fraction in dermis
F_dermis = 0.05;     % fat/lipid volume fraction in dermis

% Glucose concentrations to compare [mM]
C_glu_low  = 5;      % normoglycemia  (~90 mg/dL)
C_glu_high = 20;     % hyperglycemia (~360 mg/dL)
DeltaC_glu = C_glu_high - C_glu_low;  % 15 mM

% Perturbation fractions for sensitivity extraction
mua_pert_frac  =  0.10;   % +10% perturbation in dermis μ_a
musp_pert_frac = -0.05;   % −5%  perturbation in dermis μ_s'

% Glucose refractive-index matching parameters
alpha_glu  = 2.73e-5;   % [RIU/mM] dn/dC for glucose in ISF (Larin 2002)
n_collagen = 1.47;      % refractive index of collagen fibers (Jacques 2013)
n_ISF      = 1.35;      % refractive index of interstitial fluid (baseline)
Delta_n_tissue = n_collagen - n_ISF;  % 0.12

% Glucose-induced fractional μ_s' change (wavelength-independent, 1st order):
%   Δμ_s'/μ_s' = −2·α·ΔC / (n_col − n_ISF)
Delta_musp_rel_glu = -2 * alpha_glu * DeltaC_glu / Delta_n_tissue;
fprintf('Glucose RI matching: Δμ_s''/μ_s'' = %.4f%% for ΔC = %d mM\n', ...
  Delta_musp_rel_glu*100, DeltaC_glu);

% Fixed emitter-sensor gap [cm]
sensorGap_cm = 0.05;  % 0.5 mm

% Wavelength sweep
lambdaVec = [800 850  900 920 940 960 980 1000 1020 1040 1060 1080 1100 ...
             1500 1550 1600 1650 1700 1750];
nPhotonsPerLambda = 3e6;

%% Glucose extinction spectrum (absorption only)
nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 ...
           1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 ...
           1600 1650 1700 1750 1800];
eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 ...
           0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 ...
           0.20 0.22 0.35 0.28 0.15];
% Δμ_a from glucose [cm^-1] at each wavelength
Delta_mua_glu = (DeltaC_glu / 1000) .* interp1(nm_glu, eps_glu, lambdaVec, 'pchip', 'extrap');

%% Baseline dermis μ_a spectrum (for computing perturbation magnitude)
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
mua_baseline_tissue = 0.1;  % [cm^-1] collagen/structural proteins

mua_derma_baseline = VAD .* mua_blood_base + W_dermis .* mua_water_base + ...
                     F_dermis .* mua_fat_base + mua_baseline_tissue;
Delta_mua_pert = mua_pert_frac .* mua_derma_baseline;  % [cm^-1]

%% Baseline dermis μ_s' spectrum (for reference)
w_tab_scat = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.60 1.45 1.34 1.10 0.85 0.68 0.56];
musp_derma_baseline = 10 .* interp1(w_tab_scat, musp_derm_mm, lambdaVec, 'pchip','extrap');
% Absolute Δμ_s' from glucose [cm^-1]
Delta_musp_glu = musp_derma_baseline .* Delta_musp_rel_glu;

%% ====================================

%% Tissue geometry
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

fprintf('\nGlucose analysis v2 — absorption + scattering\n');
fprintf('  Site: %s, VAD = %.1f%%, gap = %.1f mm\n', BODY_SITE, VAD*100, sensorGap_cm*10);
fprintf('  ΔC_glu = %d mM (%d→%d mM)\n', DeltaC_glu, C_glu_low, C_glu_high);
fprintf('  Perturbations: μ_a +%.0f%%, μ_s'' %.0f%%\n', mua_pert_frac*100, musp_pert_frac*100);
fprintf('  Glucose Δμ_s''/μ_s'' = %.4f%%\n', Delta_musp_rel_glu*100);
fprintf('  %d wavelengths from %d to %d nm, %g photons each\n', ...
  numel(lambdaVec), lambdaVec(1), lambdaVec(end), nPhotonsPerLambda);
fprintf('  3 runs/λ → %d total MC simulations\n\n', 3*numel(lambdaVec));

%% Run per-wavelength MC: baseline + μ_a perturbed + μ_s' perturbed
reflFrac_base = zeros(size(lambdaVec));
reflFrac_mua  = zeros(size(lambdaVec));
reflFrac_mus  = zeros(size(lambdaVec));

tStart = tic;
for iRun = 1:3
  switch iRun
    case 1
      pertFrac_mua = 0;                labelRun = 'BASELINE';
      pertFrac_mus = 0;
    case 2
      pertFrac_mua = mua_pert_frac;    labelRun = sprintf('μ_a +%.0f%%', mua_pert_frac*100);
      pertFrac_mus = 0;
    case 3
      pertFrac_mua = 0;                labelRun = sprintf('μ_s'' %.0f%%', musp_pert_frac*100);
      pertFrac_mus = musp_pert_frac;
  end
  fprintf('--- Run %d/3: %s ---\n', iRun, labelRun);

  for iL = 1:numel(lambdaVec)
    lam = lambdaVec(iL);

    mdl = MCmatlab.model;
    mdl.G.nx = 81;  mdl.G.ny = 81;  mdl.G.nz = 120;
    mdl.G.Lx = 0.60;  mdl.G.Ly = 0.60;  mdl.G.Lz = 0.20;
    mdl.G.mediaPropertiesFunc = @mediaPropertiesFunc_v2;
    mdl.G.geomFunc            = @geometryDefinition;
    mdl.G.geomFuncParams      = {thickness_cm};

    mdl.MC.simulationTimeRequested = 5;
    mdl.MC.nPhotonsRequested       = nPhotonsPerLambda;
    mdl.MC.matchedInterfaces       = true;
    mdl.MC.boundaryType            = 1;
    mdl.MC.wavelength              = lam;
    mdl.MC.P                       = P_W;
    % mediaPropParams: 9 elements
    % {thickness, wavelength, VAD, SpO2, W_dermis, C_glu_mM, mua_pert_frac, F_dermis, mus_pert_frac}
    mdl.G.mediaPropParams = {thickness_cm, lam, VAD, SpO2, W_dermis, 0, ...
                             pertFrac_mua, F_dermis, pertFrac_mus};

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

    switch iRun
      case 1, reflFrac_base(iL) = frac;
      case 2, reflFrac_mua(iL)  = frac;
      case 3, reflFrac_mus(iL)  = frac;
    end

    elapsed = toc(tStart);
    total_done = (iRun-1)*numel(lambdaVec) + iL;
    total_all  = 3*numel(lambdaVec);
    eta = elapsed/total_done * (total_all - total_done);
    fprintf('  [%2d/%d] λ=%4.0f nm  frac=%.4e  (elapsed %.0fs, ETA %.0fs)\n', ...
      iL, numel(lambdaVec), lam, frac, elapsed, eta);
  end
end
fprintf('Total MC time: %.1f min\n\n', toc(tStart)/60);

%% ============================================================
%%  POST-PROCESSING: extract sensitivities & glucose signal
%% ============================================================

validIdx = reflFrac_base > 0 & reflFrac_mua > 0 & reflFrac_mus > 0;

% --- Absorption sensitivity ---
% ⟨L_derma⟩(λ) = −ln(R_a/R₀) / Δμ_a_pert [cm]
L_derma_cm = zeros(size(lambdaVec));
L_derma_cm(validIdx) = -log(reflFrac_mua(validIdx) ./ reflFrac_base(validIdx)) ...
                        ./ Delta_mua_pert(validIdx);
L_derma_cm(~validIdx) = NaN;

% --- Scattering sensitivity ---
% S_μs'(λ) = ln(R_s/R₀) / (Δμ_s'/μ_s')_pert  [dimensionless]
% Note: (Δμ_s'/μ_s')_pert = musp_pert_frac (uniform across λ)
S_musp = zeros(size(lambdaVec));
S_musp(validIdx) = log(reflFrac_mus(validIdx) ./ reflFrac_base(validIdx)) ...
                    ./ musp_pert_frac;
S_musp(~validIdx) = NaN;

% --- Glucose ΔR/R ---
% Absorption contribution
relDeltaR_abs  = -Delta_mua_glu .* L_derma_cm;          % [dimensionless]
% Scattering contribution (wavelength-independent Δμ_s'/μ_s')
relDeltaR_scat = S_musp .* Delta_musp_rel_glu;          % [dimensionless]
% Total
relDeltaR_total = relDeltaR_abs + relDeltaR_scat;

% Absolute power changes on sensor [W]
deltaP_abs_W   = P_W .* reflFrac_base .* relDeltaR_abs;
deltaP_scat_W  = P_W .* reflFrac_base .* relDeltaR_scat;
deltaP_total_W = P_W .* reflFrac_base .* relDeltaR_total;

%% ============================================================
%%  PLOTS
%% ============================================================

% ---------- 1) Tissue optical properties ----------
figure('Name','Tissue optical properties (v2)');
subplot(2,1,1);
yyaxis left
semilogy(lambdaVec, mua_derma_baseline, 'r-o', 'LineWidth',1.5);
ylabel('\mu_a [cm^{-1}]');
yyaxis right
plot(lambdaVec, musp_derma_baseline, 'b-s', 'LineWidth',1.5);
ylabel('\mu_s'' [cm^{-1}]');
xlabel('Wavelength [nm]');
title('Baseline dermis optical properties');
legend('\mu_a', '\mu_s''', 'Location','best'); grid on;

subplot(2,1,2);
yyaxis left
semilogy(lambdaVec, abs(Delta_mua_glu), 'r-o', 'LineWidth',1.5);
ylabel('|\Delta\mu_a^{glu}| [cm^{-1}]');
yyaxis right
plot(lambdaVec, abs(Delta_musp_glu), 'b-s', 'LineWidth',1.5);
ylabel('|\Delta\mu_s''^{glu}| [cm^{-1}]');
xlabel('Wavelength [nm]');
title(sprintf('Glucose-induced changes (\\DeltaC = %d mM)', DeltaC_glu));
legend('\Delta\mu_a (absorption)', '\Delta\mu_s'' (RI matching)', 'Location','best'); grid on;

% ---------- 2) Baseline reflectance ----------
figure('Name','Baseline reflectance (v2)');
semilogy(lambdaVec, reflFrac_base, 'b-o', 'LineWidth',1.5);
xlabel('Wavelength [nm]');
ylabel('Reflected fraction on sensor [-]');
title(sprintf('Baseline R_0 (%s, gap=%.1fmm)', BODY_SITE, sensorGap_cm*10));
grid on;

% ---------- 3) Sensitivities ----------
figure('Name','MC sensitivities');
subplot(2,1,1);
plot(lambdaVec, L_derma_cm * 10, 'r-o', 'LineWidth', 2);
xlabel('Wavelength [nm]');
ylabel('\langle L_{derma} \rangle [mm]');
title('Absorption sensitivity: mean optical path in dermis');
grid on; yline(0,'--','Color',[.5 .5 .5]);

subplot(2,1,2);
plot(lambdaVec, S_musp, 'b-s', 'LineWidth', 2);
xlabel('Wavelength [nm]');
ylabel('S_{\mu_s''} [-]');
title('Scattering sensitivity: \partial ln R / \partial (ln \mu_s'')');
grid on; yline(0,'--','Color',[.5 .5 .5]);

% ---------- 4) Glucose ΔR/R — absorption, scattering, total ----------
figure('Name','Glucose ΔR/R decomposition');
plot(lambdaVec, relDeltaR_abs*100,   'r--o', 'LineWidth', 1.5, 'DisplayName','Absorption'); hold on;
plot(lambdaVec, relDeltaR_scat*100,  'b--s', 'LineWidth', 1.5, 'DisplayName','Scattering (RI match)');
plot(lambdaVec, relDeltaR_total*100, 'k-d',  'LineWidth', 2.5, 'MarkerFaceColor','k', 'DisplayName','Total');
hold off;
xlabel('Wavelength [nm]');
ylabel('\DeltaR / R [%]');
title(sprintf('\\DeltaR/R: %d\\rightarrow%d mM glucose (%s, gap=%.1fmm)', ...
  C_glu_low, C_glu_high, BODY_SITE, sensorGap_cm*10));
legend('Location','best'); grid on;
yline(0,'--','Color',[.5 .5 .5]);
% Annotate glucose absorption bands
bandLambdas = [960 1050 1550 1700];
bandLabels  = {'O-H 2nd', 'C-H comb.', 'C-H 1st', 'C-H 1st'};
for ib = 1:numel(bandLambdas)
  xline(bandLambdas(ib), ':', bandLabels{ib}, 'Color',[.4 .4 .8], ...
    'LabelOrientation','horizontal','LabelVerticalAlignment','bottom');
end

% ---------- 5) Absolute ΔP decomposition ----------
figure('Name','Absolute power change decomposition');
plot(lambdaVec, deltaP_abs_W*1e9,   'r--o', 'LineWidth', 1.5, 'DisplayName','Absorption'); hold on;
plot(lambdaVec, deltaP_scat_W*1e9,  'b--s', 'LineWidth', 1.5, 'DisplayName','Scattering');
plot(lambdaVec, deltaP_total_W*1e9, 'k-d',  'LineWidth', 2.5, 'MarkerFaceColor','k', 'DisplayName','Total');
hold off;
xlabel('Wavelength [nm]');
ylabel('\DeltaP on sensor [nW]');
title(sprintf('|\\DeltaP| from glucose (%d→%d mM, P_{in}=%.0fW)', ...
  C_glu_low, C_glu_high, P_W));
legend('Location','best'); grid on;
yline(0,'--','Color',[.5 .5 .5]);

% ---------- 6) Ratio: scattering / absorption contribution ----------
figure('Name','Scattering vs absorption ratio');
ratioSA = abs(relDeltaR_scat) ./ (abs(relDeltaR_abs) + 1e-30);
bar(lambdaVec, ratioSA, 0.6, 'FaceColor', [0.3 0.5 0.8]);
xlabel('Wavelength [nm]');
ylabel('|ΔR/R_{scat}| / |ΔR/R_{abs}| [-]');
title('Relative importance: scattering vs absorption');
yline(1, '--r', 'Equal', 'LineWidth', 1.5);
grid on;
set(gca, 'YScale', 'log');

% ---------- 7) Summary figure ----------
figure('Name','Summary (v2)');
subplot(2,2,1);
semilogy(lambdaVec, reflFrac_base, 'b-o', 'LineWidth',1.5);
xlabel('\lambda [nm]'); ylabel('R_0 [-]');
title('Baseline reflectance'); grid on;

subplot(2,2,2);
plot(lambdaVec, L_derma_cm*10, 'r-o', 'LineWidth',1.5); hold on;
plot(lambdaVec, S_musp, 'b-s', 'LineWidth',1.5); hold off;
xlabel('\lambda [nm]'); ylabel('Sensitivity');
title('Sensitivities'); legend('\langle L \rangle [mm]', 'S_{\mu_s''}', 'Location','best'); grid on;

subplot(2,2,3);
plot(lambdaVec, relDeltaR_abs*100,  'r--o', 'LineWidth',1.5); hold on;
plot(lambdaVec, relDeltaR_scat*100, 'b--s', 'LineWidth',1.5);
plot(lambdaVec, relDeltaR_total*100,'k-d',  'LineWidth',2); hold off;
xlabel('\lambda [nm]'); ylabel('\DeltaR/R [%]');
title(sprintf('\\DeltaR/R (%d→%dmM)', C_glu_low, C_glu_high));
legend('Abs','Scat','Total','Location','best'); grid on;

subplot(2,2,4);
plot(lambdaVec, deltaP_total_W*1e9, 'k-d', 'LineWidth',2);
xlabel('\lambda [nm]'); ylabel('\DeltaP [nW]');
title(sprintf('\\DeltaP total (P_{in}=%.0fW)', P_W)); grid on;

sgtitle(sprintf('Glucose sensing v2 — %s, gap=%.1fmm', BODY_SITE, sensorGap_cm*10));

%% Summary table
fprintf('\n=== GLUCOSE SENSING FEASIBILITY v2 (absorption + scattering) ===\n');
fprintf('Site: %s | Gap: %.1f mm | ΔC: %d→%d mM (%d mM)\n', ...
  BODY_SITE, sensorGap_cm*10, C_glu_low, C_glu_high, DeltaC_glu);
fprintf('Glucose Δμ_s''/μ_s'' = %.4f%% | α = %.2e RIU/mM\n', Delta_musp_rel_glu*100, alpha_glu);
fprintf('MC perturbations: μ_a %.0f%%, μ_s'' %.0f%% | Photons/λ: %.0e\n\n', ...
  mua_pert_frac*100, musp_pert_frac*100, nPhotonsPerLambda);
fprintf('%6s  %10s  %10s  %10s  %10s  %12s  %12s  %12s  %10s\n', ...
  'λ[nm]', 'μ_a_derm', 'μ_s''_derm', 'Δμ_a_glu', 'Δμ_s''_glu', ...
  'ΔR/R_abs%', 'ΔR/R_sca%', 'ΔR/R_tot%', 'ΔP_tot[nW]');
for iL = 1:numel(lambdaVec)
  fprintf('%6.0f  %10.4f  %10.2f  %10.2e  %10.4f  %12.6f  %12.6f  %12.6f  %10.4f\n', ...
    lambdaVec(iL), mua_derma_baseline(iL), musp_derma_baseline(iL), ...
    Delta_mua_glu(iL), Delta_musp_glu(iL), ...
    relDeltaR_abs(iL)*100, relDeltaR_scat(iL)*100, relDeltaR_total(iL)*100, ...
    deltaP_total_W(iL)*1e9);
end

fprintf('\n--- Dominant mechanism per wavelength ---\n');
for iL = 1:numel(lambdaVec)
  ra = abs(relDeltaR_abs(iL));
  rs = abs(relDeltaR_scat(iL));
  if ra > 0 && rs > 0
    if rs/ra > 2
      dom = 'SCATTERING dominated';
    elseif ra/rs > 2
      dom = 'ABSORPTION dominated';
    else
      dom = 'comparable';
    end
  else
    dom = 'N/A';
  end
  fprintf('  %4.0f nm: |ΔR/R_abs|=%.2e, |ΔR/R_scat|=%.2e → %s\n', ...
    lambdaVec(iL), ra*100, rs*100, dom);
end

%% ============  LOCAL FUNCTIONS  ============

%% Geometry (unchanged from v1)
function M = geometryDefinition(X,Y,Z,parameters)
  zAir = 0.0020;
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));
  M(Z > zAir)       = 2;
  M(Z > zEpidermis) = 3;
end

%% Media properties — v2: absorption AND scattering perturbation
function mediaProperties = mediaPropertiesFunc_v2(parameters)
  mediaProperties = MCmatlab.mediumProperties;

  % Unpack 9 parameters
  % {thickness, wavelength, VAD, SpO2, W_dermis, C_glu_mM, mua_pert_frac, F_dermis, mus_pert_frac}
  VAD            = parameters{3};
  SpO2           = parameters{4};
  W_dermis       = parameters{5};
  C_glu_mM       = parameters{6};
  mua_pert_frac  = parameters{7};
  F_dermis       = parameters{8};
  mus_pert_frac  = parameters{9};  % fractional perturbation of μ_s' (NEW)

  % ================================================================
  %  Hemoglobin absorption [cm^-1] for whole blood (150 g Hb/L)
  % ================================================================
  nm_Hb = [400 420 450 500 532 550 570 585 600 630 660 700 750 800 850 900 950 1000 1050 1100 1200 1300 1400 1500 1600 1700 1800];
  mua_HbO2_tab = [90.8 244.8 52.0 21.2 28.0 36.4 41.2 25.2 3.2  0.46 0.32 0.52 0.76 0.84 0.76 0.64 0.68 0.68 0.64 0.56 0.48 0.44 0.36 0.32 0.30 0.28 0.26];
  mua_Hb_tab   = [120.0 180.0 76.0 11.6 6.0  12.8 38.0 33.6 16.0 2.6  3.2  0.80 0.52 0.64 0.68 0.64 0.60 0.56 0.52 0.48 0.42 0.38 0.34 0.30 0.28 0.26 0.24];

  mua_blood_func = @(w) SpO2    .* interp1(nm_Hb, mua_HbO2_tab, w, 'pchip','extrap') + ...
                       (1-SpO2) .* interp1(nm_Hb, mua_Hb_tab,   w, 'pchip','extrap');

  % ================================================================
  %  Water absorption [cm^-1]
  % ================================================================
  nm_w = [400 450 500 550 600 650 700 750 800 850 900 950 1000 1050 1100 1150 1200 1250 1300 1350 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  mua_water_tab = [0.00058 0.00030 0.00025 0.00040 0.0024 0.0032 0.0058 0.026 0.021 0.042 0.070 0.28 0.48 0.56 0.38 0.62 1.10 1.38 1.22 1.60 12.0 32.0 22.0 10.2 7.2 5.8 8.0 13.0 22.0];

  mua_water_func = @(w) interp1(nm_w, mua_water_tab, w, 'pchip','extrap');

  % ================================================================
  %  Glucose molar extinction [cm^-1 per M]
  % ================================================================
  nm_glu  = [400  500  600  700  800  850  900  920  940  960  980  1000 1020 1040 1060 1080 1100 1150 1200 1300 1400 1450 1500 1550 1600 1650 1700 1750 1800];
  eps_glu = [0    0    0    0    0.002 0.003 0.008 0.012 0.018 0.028 0.022 0.015 0.020 0.030 0.035 0.025 0.018 0.022 0.030 0.040 0.060 0.10 0.18 0.30 0.20 0.22 0.35 0.28 0.15];

  mua_glu_func = @(w) (C_glu_mM / 1000) .* interp1(nm_glu, eps_glu, w, 'pchip', 'extrap');

  % ================================================================
  %  Fat/lipid absorption [cm^-1]
  % ================================================================
  nm_fat = [400 500 600 700 800 900 930 1000 1100 1200 1210 1300 1400 1500 1600 1700 1720 1750 1800];
  mua_fat_tab = [2.0 1.0 0.6 0.4 0.3 0.4 0.6 0.3 0.2 0.4 0.5 0.3 0.3 0.4 0.5 1.2 1.6 1.3 0.8];
  mua_fat_func = @(w) interp1(nm_fat, mua_fat_tab, w, 'pchip', 'extrap');

  mua_baseline_tissue = 0.1;  % [cm^-1]

  % ================================================================
  %  Scattering — with optional μ_s' perturbation for dermis
  % ================================================================
  w_tab_scat = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  musp_epi_mm  = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.30 3.17 2.85 2.40 1.90 1.55 1.30];
  musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.60 1.45 1.34 1.10 0.85 0.68 0.56];

  w_tab_epi_a = [405 532 595 632 694 755 800 900 980 1064 1200 1400 1600 1800];
  mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.22 0.17 0.13 0.10 0.08 0.07 0.06];

  g_func = @(w) min(max(0.62 + 0.00029.*w, 0.0), 0.99);

  % Epidermis (no glucose effect — above capillary bed)
  mua_epi_func  = @(w) 10 .* interp1(w_tab_epi_a, mua_epi_mm,  w, 'pchip', 'extrap');
  musp_epi_func = @(w) 10 .* interp1(w_tab_scat,  musp_epi_mm, w, 'pchip', 'extrap');
  mus_epi_func  = @(w) musp_epi_func(w) ./ (1 - g_func(w));

  % Dermis: μ_s' with perturbation factor (1 + mus_pert_frac)
  % The perturbation is uniform across wavelength, consistent with the
  % refractive-index matching model: Δμ_s'/μ_s' = −2·α·ΔC/(n_col−n_ISF)
  musp_der_func = @(w) (1 + mus_pert_frac) .* 10 .* interp1(w_tab_scat, musp_derm_mm, w, 'pchip', 'extrap');
  mus_der_func  = @(w) musp_der_func(w) ./ (1 - g_func(w));

  % Dermis μ_a: absorption perturbation (unchanged from v1)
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

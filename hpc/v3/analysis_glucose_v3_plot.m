%% analysis_glucose_v3_plot.m
% =========================================================================
%  GLUCOSE SENSING FEASIBILITY — FULL-SPECTRUM RESULTS  (v3)
%  400–1800 nm at 1 nm resolution, Monte Carlo simulation
%
%  This script loads the HPC results and produces clear, self-explanatory
%  figures. Each figure has text annotations explaining what it shows and
%  why it matters for glucose sensing.
%
%  Usage:
%    1. Place glucose_v3_results_Temple.mat in this folder
%    2. Run this script in MATLAB
% =========================================================================

%% ---- Load results ----
thisDir  = fileparts(mfilename('fullpath'));          % .../hpc/v3/
hpcDir   = fullfile(thisDir, '..');                    % .../hpc/
matFiles = dir(fullfile(thisDir, 'glucose_v3_results_*.mat'));
if isempty(matFiles)
  matFiles = dir(fullfile(hpcDir, 'glucose_v3_results_*.mat'));
  if isempty(matFiles)
    error('No glucose_v3_results_*.mat found. Download it from HPC first.');
  end
  matPath = fullfile(hpcDir, matFiles(end).name);
else
  matPath = fullfile(thisDir, matFiles(end).name);
end

fprintf('Loading: %s\n', matPath);
r = load(matPath);

% Unpack variables
lam                = r.lambdaVec;
BODY_SITE          = r.BODY_SITE;
sensorGap_cm       = r.sensorGap_cm;
C_glu_low          = r.C_glu_low;
C_glu_high         = r.C_glu_high;
DeltaC_glu         = r.DeltaC_glu;
P_W                = r.P_W;
mua_derma_baseline = r.mua_derma_baseline;
musp_derma_baseline= r.musp_derma_baseline;
Delta_mua_glu      = r.Delta_mua_glu;
Delta_musp_glu     = r.Delta_musp_glu;
reflFrac_base      = r.reflFrac_base;
L_derma_cm         = r.L_derma_cm;
S_musp             = r.S_musp;
relDeltaR_abs      = r.relDeltaR_abs;
relDeltaR_scat     = r.relDeltaR_scat;
relDeltaR_total    = r.relDeltaR_total;
deltaP_abs_W       = r.deltaP_abs_W;
deltaP_scat_W      = r.deltaP_scat_W;
deltaP_total_W     = r.deltaP_total_W;
Delta_musp_rel_glu = r.Delta_musp_rel_glu;
if isfield(r,'totalTime_s')
  totalTime_s = r.totalTime_s;
else
  totalTime_s = r.totalWorkerTime_s;
end

fprintf('Site: %s | %d wavelengths | %.1f CPU-hours | %s\n', ...
  BODY_SITE, numel(lam), totalTime_s/3600, r.timestamp);

%% ---- Global style ----
FS_TITLE  = 15;  FS_LABEL = 13;  FS_TICK = 11;
FS_LEGEND = 11;  FS_ANNOT = 10;
LW = 1.6;  LW_THICK = 2.4;

% Annotation box style (cream background, dark text — always readable)
BOX_BG   = [1.0 0.98 0.90];   % light cream, visible on white plot background
BOX_FG   = [0.12 0.12 0.12];  % near-black text
BOX_EDGE = [0.6 0.55 0.4];    % warm grey border

% Distinctive colors (NO BLACK anywhere)
COL_RED    = [0.84 0.18 0.18];   % absorption / mu_a
COL_BLUE   = [0.16 0.38 0.85];   % scattering / mu_s'
COL_GREEN  = [0.15 0.65 0.25];   % total / combined
COL_ORANGE = [0.93 0.55 0.10];   % reference lines
COL_PURPLE = [0.58 0.22 0.75];   % annotations / regions
COL_TEAL   = [0.10 0.58 0.65];   % reflectance

formatAx = @(ax) set(ax, 'FontSize', FS_TICK, 'LineWidth', 0.8, ...
  'Box', 'on', 'TickDir', 'out');

% Savitzky-Golay smoothing (reduces Monte Carlo noise)
smoothWin = 21;  % 21 nm window
smoothOrd = 3;
if exist('sgolayfilt','file')
  sm = @(y) sgolayfilt(y, smoothOrd, smoothWin);
else
  sm = @(y) movmean(y, smoothWin);  % fallback if no Signal Processing Toolbox
end


%% ================================================================
%%  FIGURE 1: HOW SKIN ABSORBS AND SCATTERS LIGHT
%% ================================================================
figure('Name','Fig 1: Skin optical properties','Position',[60 100 1100 650]);

% --- Top: absorption coefficient ---
subplot(2,1,1);
semilogy(lam, mua_derma_baseline, '-', 'LineWidth', LW, 'Color', COL_RED);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Absorption coefficient  \mu_a  [cm^{-1}]', 'FontSize', FS_LABEL);
title('How strongly dermis ABSORBS light at each wavelength', 'FontSize', FS_TITLE);
xlim([400 1800]); grid on; formatAx(gca);
% Shade key absorbers
yl = ylim;
hold on;
patch([400 600 600 400], [yl(1) yl(1) yl(2) yl(2)], COL_RED, ...
  'FaceAlpha',0.08, 'EdgeColor','none', 'HandleVisibility','off');
patch([1350 1550 1550 1350], [yl(1) yl(1) yl(2) yl(2)], COL_BLUE, ...
  'FaceAlpha',0.08, 'EdgeColor','none', 'HandleVisibility','off');
patch([900 1100 1100 900], [yl(1) yl(1) yl(2) yl(2)], COL_GREEN, ...
  'FaceAlpha',0.08, 'EdgeColor','none', 'HandleVisibility','off');
text(500, yl(2)*0.4, 'Hemoglobin', 'FontSize',9, 'Color',COL_RED*0.7, ...
  'HorizontalAlignment','center', 'FontWeight','bold');
text(1450, yl(2)*0.4, 'Water', 'FontSize',9, 'Color',COL_BLUE*0.7, ...
  'HorizontalAlignment','center', 'FontWeight','bold');
text(1000, yl(2)*0.4, {'Glucose','overtones'}, 'FontSize',9, 'Color',COL_GREEN*0.7, ...
  'HorizontalAlignment','center', 'FontWeight','bold');
hold off;
text(0.02, 0.98, ...
  {'\bf How to read: \rm Where the red curve is HIGH, skin absorbs light strongly', ...
   '(photons don''t penetrate far).  Where it is LOW, light travels deeper.', ...
   'Peaks = hemoglobin (<600 nm) and water (~1450 nm).'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);

% --- Bottom: reduced scattering coefficient ---
subplot(2,1,2);
plot(lam, musp_derma_baseline, '-', 'LineWidth', LW, 'Color', COL_BLUE);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Reduced scattering  \mu_s''  [cm^{-1}]', 'FontSize', FS_LABEL);
title('How strongly dermis SCATTERS light at each wavelength', 'FontSize', FS_TITLE);
xlim([400 1800]); grid on; formatAx(gca);
text(0.02, 0.98, ...
  {'\bf How to read: \rm The blue curve falls as wavelength increases — this is normal', ...
   '(Mie scattering).  Higher scattering means light bounces more inside', ...
   'the skin before returning to the sensor.'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);

sgtitle('Figure 1 — Dermis optical properties (baseline, no glucose change)', ...
  'FontSize', FS_TITLE+2, 'FontWeight', 'bold');


%% ================================================================
%%  FIGURE 2: HOW MUCH GLUCOSE CHANGES THE OPTICAL PROPERTIES
%% ================================================================
figure('Name','Fig 2: Glucose effect on optical properties','Position',[60 100 1100 650]);

subplot(2,1,1);
semilogy(lam, abs(Delta_mua_glu), '-', 'LineWidth', LW, 'Color', COL_RED);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('|\Delta\mu_a|  from glucose  [cm^{-1}]', 'FontSize', FS_LABEL);
title(sprintf('Change in ABSORPTION when glucose goes from %d to %d mM', C_glu_low, C_glu_high), ...
  'FontSize', FS_TITLE);
xlim([400 1800]); grid on; formatAx(gca);
text(0.02, 0.98, ...
  {'\bf How to read: \rm Peaks in this curve = wavelengths where glucose directly absorbs light.', ...
   'If the peak is tall, glucose has a strong absorption fingerprint there.', ...
   'Look for peaks near 900-1100 nm and 1500-1700 nm (glucose overtone bands).'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);

subplot(2,1,2);
plot(lam, abs(Delta_musp_glu), '-', 'LineWidth', LW, 'Color', COL_BLUE);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('|\Delta\mu_s''|  from glucose  [cm^{-1}]', 'FontSize', FS_LABEL);
title(sprintf('Change in SCATTERING when glucose goes from %d to %d mM (refractive index effect)', ...
  C_glu_low, C_glu_high), 'FontSize', FS_TITLE);
xlim([400 1800]); grid on; formatAx(gca);
text(0.02, 0.98, ...
  {'\bf How to read: \rm This curve is nearly flat — glucose changes scattering uniformly', ...
   'across all wavelengths (not wavelength-specific like absorption).', ...
   'This is because glucose alters the refractive index of interstitial fluid.'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);

sgtitle(sprintf('Figure 2 — How %d mM glucose change affects skin optical properties', DeltaC_glu), ...
  'FontSize', FS_TITLE+2, 'FontWeight', 'bold');


%% ================================================================
%%  FIGURE 3: BASELINE REFLECTANCE (what the sensor sees WITHOUT glucose change)
%% ================================================================
figure('Name','Fig 3: Baseline reflectance','Position',[60 100 1100 500]);

semilogy(lam, reflFrac_base, '-', 'LineWidth', LW*0.7, 'Color', [COL_TEAL 0.3]);
hold on;
semilogy(lam, sm(reflFrac_base), '-', 'LineWidth', LW_THICK, 'Color', COL_TEAL);
hold off;
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Reflected fraction  R_0  (dimensionless)', 'FontSize', FS_LABEL);
title('Fraction of emitted light that reaches the sensor (baseline, no glucose change)', ...
  'FontSize', FS_TITLE);
legend('Monte Carlo raw data (1 nm steps)', ...
       'Smoothed (21 nm moving average)', ...
       'Location', 'northeast', 'FontSize', FS_LEGEND);
xlim([400 1800]); grid on; formatAx(gca);
text(0.02, 0.98, ...
  {'\bf How to read: \rm Where the curve is HIGH, the sensor receives a lot of light (good SNR).', ...
   'Where the curve DROPS, almost no light reaches the sensor (avoid these wavelengths).', ...
   sprintf('Setup: 1x1 mm sensor at %.1f mm gap  |  Site: %s', sensorGap_cm*10, BODY_SITE)}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);


%% ================================================================
%%  FIGURE 4: MEAN PATH LENGTH IN DERMIS (absorption sensitivity)
%% ================================================================
figure('Name','Fig 4: Light penetration depth','Position',[60 100 1100 500]);

plot(lam, sm(L_derma_cm*10), '-', 'LineWidth', LW_THICK, 'Color', COL_RED);
hold on;
plot(lam, L_derma_cm*10, '-', 'LineWidth', LW*0.5, 'Color', [COL_RED 0.2]);
hold off;
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Mean path length in dermis  [mm]', 'FontSize', FS_LABEL);
title('How deep does light travel in the dermis before coming back to the sensor?', ...
  'FontSize', FS_TITLE);
legend('Smoothed curve', 'Raw Monte Carlo data', 'Location', 'best', 'FontSize', FS_LEGEND);
xlim([400 1800]); grid on; formatAx(gca);
text(0.02, 0.98, ...
  {'\bf How to read: \rm Where the curve is HIGH, photons travel a long path through', ...
   'dermis -> the sensor is more sensitive to absorption changes (like glucose).', ...
   'Where the curve is LOW, photons barely reach the dermis -> poor sensitivity.', ...
   'Best trade-off: 700-1000 nm (deep penetration, low water absorption).'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);


%% ================================================================
%%  FIGURE 5: RELATIVE REFLECTANCE CHANGE  (THE KEY RESULT)
%% ================================================================
figure('Name','Fig 5: Reflectance change from glucose (KEY RESULT)','Position',[40 60 1200 600]);

% Smoothed lines prominently, raw as faint background
h1 = plot(lam, sm(relDeltaR_abs*100),   '-', 'LineWidth', LW_THICK, 'Color', COL_RED);
hold on;
h2 = plot(lam, sm(relDeltaR_scat*100),  '-', 'LineWidth', LW_THICK, 'Color', COL_BLUE);
h3 = plot(lam, sm(relDeltaR_total*100), '-', 'LineWidth', LW_THICK+0.8, 'Color', COL_GREEN);
% Raw total as thin transparent background
plot(lam, relDeltaR_total*100, '-', 'LineWidth', 0.4, 'Color', [COL_GREEN 0.15], ...
  'HandleVisibility', 'off');
yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
hold off;

xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Reflectance change  \DeltaR/R  [%]', 'FontSize', FS_LABEL);
title(sprintf('HOW MUCH does reflected light change when glucose goes %d -> %d mM?', ...
  C_glu_low, C_glu_high), 'FontSize', FS_TITLE+1);
legend([h1 h2 h3], ...
  'Due to glucose ABSORPTION (glucose absorbs more light -> less reflection)', ...
  'Due to glucose SCATTERING (glucose lowers refractive index mismatch -> less scattering)', ...
  'TOTAL effect (absorption + scattering combined)', ...
  'Location', 'southwest', 'FontSize', FS_LEGEND);
xlim([400 1800]); grid on; formatAx(gca);

% Annotate glucose bands
yl = ylim;
hold on;
patch([900 1100 1100 900], [yl(1) yl(1) yl(2) yl(2)], COL_PURPLE, ...
  'FaceAlpha',0.08, 'EdgeColor','none', 'HandleVisibility','off');
patch([1500 1700 1700 1500], [yl(1) yl(1) yl(2) yl(2)], COL_PURPLE, ...
  'FaceAlpha',0.08, 'EdgeColor','none', 'HandleVisibility','off');
text(1000, yl(2)*0.85, {'Glucose', 'combination', 'overtones'}, ...
  'FontSize', 9, 'HorizontalAlignment', 'center', 'Color', COL_PURPLE, 'FontWeight', 'bold');
text(1600, yl(2)*0.85, {'Glucose', 'C-H 1st', 'overtone'}, ...
  'FontSize', 9, 'HorizontalAlignment', 'center', 'Color', COL_PURPLE, 'FontWeight', 'bold');
hold off;

text(0.02, 0.98, ...
  {'\bf How to read: \rm This is THE KEY RESULT — the signal your sensor must detect.', ...
   'If the GREEN line is POSITIVE: more glucose = more reflected light at that wavelength.', ...
   'If the GREEN line is NEGATIVE: more glucose = less reflected light.', ...
   'Larger absolute value |\DeltaR/R| = easier to detect.  Best wavelengths = tallest peaks.'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);


%% ================================================================
%%  FIGURE 6: ABSOLUTE POWER CHANGE (what the sensor actually sees)
%% ================================================================
figure('Name','Fig 6: Power change at sensor','Position',[40 60 1200 600]);

h1 = plot(lam, sm(deltaP_abs_W*1e9),   '-', 'LineWidth', LW_THICK, 'Color', COL_RED);
hold on;
h2 = plot(lam, sm(deltaP_scat_W*1e9),  '-', 'LineWidth', LW_THICK, 'Color', COL_BLUE);
h3 = plot(lam, sm(deltaP_total_W*1e9), '-', 'LineWidth', LW_THICK+0.8, 'Color', COL_GREEN);
plot(lam, deltaP_total_W*1e9, '-', 'LineWidth', 0.4, 'Color', [COL_GREEN 0.15], ...
  'HandleVisibility', 'off');
yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
hold off;

xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Power change at sensor  \DeltaP  [nW]', 'FontSize', FS_LABEL);
title(sprintf('Actual power change at detector when glucose changes %d -> %d mM  (P_{in} = %.0f W)', ...
  C_glu_low, C_glu_high, P_W), 'FontSize', FS_TITLE);
legend([h1 h2 h3], ...
  'Power change from glucose ABSORPTION', ...
  'Power change from glucose SCATTERING (refractive index)', ...
  'TOTAL power change (what the sensor measures)', ...
  'Location', 'southwest', 'FontSize', FS_LEGEND);
xlim([400 1800]); grid on; formatAx(gca);

text(0.02, 0.98, ...
  {'\bf How to read: \rm This is what the sensor electronics must actually resolve.', ...
   'If the GREEN line is POSITIVE: sensor gets MORE nanoWatts at higher glucose.', ...
   'If the GREEN line is NEGATIVE: sensor gets FEWER nanoWatts at higher glucose.', ...
   'Wavelengths with the tallest peaks/valleys are the best candidates for your LED.'}, ...
  'Units','normalized', 'VerticalAlignment','top', 'FontSize', FS_ANNOT, ...
  'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 5);


%% ================================================================
%%  FIGURE 7: WHICH MECHANISM DOMINATES? (scattering vs absorption)
%% ================================================================
ratioSA = abs(relDeltaR_scat) ./ (abs(relDeltaR_abs) + 1e-30);

figure('Name','Fig 7: Scattering vs absorption dominance','Position',[60 80 1100 500]);

fill([lam fliplr(lam)], [sm(ratioSA) zeros(size(ratioSA))], ...
  COL_PURPLE, 'FaceAlpha', 0.3, 'EdgeColor', COL_PURPLE*0.7, 'LineWidth', 0.5);
hold on;
yline(1, '-', 'LineWidth', 2, 'Color', COL_ORANGE);
hold off;
set(gca, 'YScale', 'log');
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Ratio:  |scattering effect| / |absorption effect|', 'FontSize', FS_LABEL);
title('Which mechanism contributes more to the glucose signal?', 'FontSize', FS_TITLE);
xlim([400 1800]); grid on; formatAx(gca);

text(0.98, 0.98, ...
  {'\bf How to read:', ...
   'If ABOVE the orange line \rightarrow scattering (refractive index) dominates the glucose signal', ...
   'If BELOW the orange line \rightarrow direct glucose absorption dominates the glucose signal', ...
   'ON the orange line \rightarrow both mechanisms contribute equally'}, ...
  'Units','normalized', 'HorizontalAlignment','right', 'VerticalAlignment','top', ...
  'FontSize', FS_ANNOT+1, 'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', COL_ORANGE, ...
  'LineWidth', 1.5, 'Margin', 6);


%% ================================================================
%%  FIGURE 8: ZOOMED INTO KEY SPECTRAL REGIONS
%% ================================================================
figure('Name','Fig 8: Zoomed spectral regions','Position',[40 40 1300 850]);

zoomRegions = {
  [650 1100],  'NIR-I window (best penetration + glucose overtones)', COL_GREEN;
  [900 1150],  'Glucose combination band (950-1100 nm)',               COL_PURPLE;
  [1500 1750], 'Glucose C-H first overtone (1550-1700 nm)',           COL_BLUE;
  [400 650],   'Visible range (hemoglobin dominates)',                 COL_RED;
};

for iz = 1:size(zoomRegions,1)
  subplot(2,2,iz);
  mask = lam >= zoomRegions{iz,1}(1) & lam <= zoomRegions{iz,1}(2);
  
  plot(lam(mask), sm(relDeltaR_abs(mask)*100),   '-', 'LineWidth', LW, 'Color', COL_RED);
  hold on;
  plot(lam(mask), sm(relDeltaR_scat(mask)*100),  '-', 'LineWidth', LW, 'Color', COL_BLUE);
  plot(lam(mask), sm(relDeltaR_total(mask)*100), '-', 'LineWidth', LW_THICK, 'Color', COL_GREEN);
  yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
  hold off;
  
  xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
  ylabel('\DeltaR/R [%]', 'FontSize', FS_LABEL);
  title(zoomRegions{iz,2}, 'FontSize', FS_TITLE-2, 'Color', zoomRegions{iz,3});
  xlim(zoomRegions{iz,1}); grid on; formatAx(gca);
  if iz == 1
    legend('Absorption effect', 'Scattering effect', 'Total glucose signal', ...
      'Location', 'best', 'FontSize', FS_LEGEND-1);
    text(0.02, 0.02, '\bf Green above 0 = more light at higher glucose', ...
      'Units','normalized', 'VerticalAlignment','bottom', 'FontSize', 8, ...
      'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 3);
  end
end

sgtitle(sprintf('Zoomed view: reflectance change from %d -> %d mM glucose  (%s)', ...
  C_glu_low, C_glu_high, BODY_SITE), 'FontSize', FS_TITLE+1, 'FontWeight', 'bold');


%% ================================================================
%%  FIGURE 9: GRAND SUMMARY — 4-panel overview
%% ================================================================
figure('Name','Fig 9: Summary overview','Position',[30 30 1300 900]);

% Panel 1: Baseline reflectance
subplot(2,2,1);
semilogy(lam, sm(reflFrac_base), '-', 'LineWidth', LW_THICK, 'Color', COL_TEAL);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Reflected fraction R_0', 'FontSize', FS_LABEL);
title('\bf\fontsize{13} 1  How much light reaches the sensor?', 'FontSize', FS_TITLE-1);
xlim([400 1800]); grid on; formatAx(gca);
text(0.03, 0.05, 'High = good signal', 'Units','normalized', 'VerticalAlignment','bottom', ...
  'FontSize', 8, 'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 2);

% Panel 2: Penetration depth
subplot(2,2,2);
plot(lam, sm(L_derma_cm*10), '-', 'LineWidth', LW_THICK, 'Color', COL_RED);
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('Mean path in dermis [mm]', 'FontSize', FS_LABEL);
title('\bf\fontsize{13} 2  How deep does light sample the dermis?', 'FontSize', FS_TITLE-1);
xlim([400 1800]); grid on; formatAx(gca);
text(0.03, 0.05, 'Deeper = more sensitive', 'Units','normalized', 'VerticalAlignment','bottom', ...
  'FontSize', 8, 'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 2);

% Panel 3: Relative reflectance change
subplot(2,2,3);
plot(lam, sm(relDeltaR_abs*100),   '-', 'LineWidth', LW, 'Color', COL_RED); hold on;
plot(lam, sm(relDeltaR_scat*100),  '-', 'LineWidth', LW, 'Color', COL_BLUE);
plot(lam, sm(relDeltaR_total*100), '-', 'LineWidth', LW_THICK, 'Color', COL_GREEN);
yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off'); hold off;
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('\DeltaR/R [%]', 'FontSize', FS_LABEL);
title(sprintf('\\bf\\fontsize{13} 3  Relative signal change (%d->%d mM)', C_glu_low, C_glu_high), ...
  'FontSize', FS_TITLE-1);
legend('Absorption', 'Scattering', 'Total', 'Location', 'best', 'FontSize', FS_LEGEND-1);
xlim([400 1800]); grid on; formatAx(gca);
text(0.03, 0.05, 'Far from 0 = good', 'Units','normalized', 'VerticalAlignment','bottom', ...
  'FontSize', 8, 'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 2);

% Panel 4: Absolute power change
subplot(2,2,4);
plot(lam, sm(deltaP_abs_W*1e9),   '-', 'LineWidth', LW, 'Color', COL_RED); hold on;
plot(lam, sm(deltaP_scat_W*1e9),  '-', 'LineWidth', LW, 'Color', COL_BLUE);
plot(lam, sm(deltaP_total_W*1e9), '-', 'LineWidth', LW_THICK, 'Color', COL_GREEN);
yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off'); hold off;
xlabel('Wavelength [nm]', 'FontSize', FS_LABEL);
ylabel('\DeltaP [nW]', 'FontSize', FS_LABEL);
title(sprintf('\\bf\\fontsize{13} 4  Actual power change at sensor (P=%.0fW)', P_W), ...
  'FontSize', FS_TITLE-1);
legend('Absorption', 'Scattering', 'Total', 'Location', 'best', 'FontSize', FS_LEGEND-1);
xlim([400 1800]); grid on; formatAx(gca);
text(0.03, 0.05, 'Tallest peaks = best LED choices', 'Units','normalized', 'VerticalAlignment','bottom', ...
  'FontSize', 8, 'Color', BOX_FG, 'BackgroundColor', BOX_BG, 'EdgeColor', BOX_EDGE, 'Margin', 2);

sgtitle(sprintf('Glucose sensing overview — %s, gap = %.1f mm, %d wavelengths, 13M photons per wavelength', ...
  BODY_SITE, sensorGap_cm*10, numel(lam)), ...
  'FontSize', FS_TITLE+2, 'FontWeight', 'bold');


%% ================================================================
%%  CONSOLE: Top wavelengths
%% ================================================================
fprintf('\n========================================\n');
fprintf('  TOP 10 WAVELENGTHS by |DP total|\n');
fprintf('  (best wavelengths for sensor design)\n');
fprintf('========================================\n');
[~, sortIdx] = sort(abs(sm(deltaP_total_W)'), 'descend');
fprintf('%6s  %14s  %14s\n', 'nm', 'DP total [nW]', 'DR/R total [%%]');
for k = 1:min(10, numel(sortIdx))
  i = sortIdx(k);
  fprintf('%6.0f  %14.4f  %14.6f\n', lam(i), deltaP_total_W(i)*1e9, relDeltaR_total(i)*100);
end

fprintf('\n========================================\n');
fprintf('  TOP 10 WAVELENGTHS by |DR/R total|\n');
fprintf('  (highest relative sensitivity)\n');
fprintf('========================================\n');
[~, sortIdx2] = sort(abs(sm(relDeltaR_total)'), 'descend');
fprintf('%6s  %14s  %14s\n', 'nm', 'DR/R total [%%]', 'DP total [nW]');
for k = 1:min(10, numel(sortIdx2))
  i = sortIdx2(k);
  fprintf('%6.0f  %14.6f  %14.4f\n', lam(i), relDeltaR_total(i)*100, deltaP_total_W(i)*1e9);
end

fprintf('\nDone. 9 figures generated.\n');

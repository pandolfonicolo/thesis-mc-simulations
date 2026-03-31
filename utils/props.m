%% Sanity plots for skin optical properties
wl = linspace(420,1100,81); % same as model.MC.wavelength

% --- Shimojo 2020 table (means), units in mm^-1 ---
w_tab = [405 532 595 632 694 755 800 980 1064];

mua_epi_mm  = [3.32 1.44 1.13 0.94 0.72 0.49 0.39 0.17 0.13];
musp_epi_mm = [9.95 7.04 6.02 5.55 4.89 4.28 3.98 3.17 2.85];

mua_derm_mm  = [0.43 0.10 0.07 0.07 0.06 0.05 0.05 0.07 0.05];
musp_derm_mm = [6.46 3.96 3.35 3.06 2.64 2.20 2.01 1.45 1.34];

% Convert mm^-1 -> cm^-1
mua_epi  = 10 * interp1(w_tab, mua_epi_mm,  wl, 'pchip', 'extrap');
musp_epi = 10 * interp1(w_tab, musp_epi_mm, wl, 'pchip', 'extrap');
mua_derm  = 10 * interp1(w_tab, mua_derm_mm,  wl, 'pchip', 'extrap');
musp_derm = 10 * interp1(w_tab, musp_derm_mm, wl, 'pchip', 'extrap');

% --- Review analytic fits for mu_s' (cm^-1), lambda in nm ---
% Epidermis: mu_s' = 1.08e8*lambda^-2.364 + 135.71*lambda^-0.267
% Dermis:    mu_s' = 1.19e8*lambda^-2.427 + 71.476*lambda^-0.258
musp_epi_fit  = 1.08e8 .* wl.^(-2.364) + 135.71 .* wl.^(-0.267);
musp_derm_fit = 1.19e8 .* wl.^(-2.427) + 71.476 .* wl.^(-0.258);

% --- g models ---
g_const = 0.90;                          % Shimojo-style assumption
g_lambda = 0.62 + 0.00029*wl;            % review-style linear model
g_lambda = min(max(g_lambda,0),0.99);    % clamp

% --- Convert mu_s' -> mu_s ---
mus_epi_const  = musp_epi  ./ (1 - g_const);
mus_derm_const = musp_derm ./ (1 - g_const);

mus_epi_glam  = musp_epi  ./ (1 - g_lambda);
mus_derm_glam = musp_derm ./ (1 - g_lambda);

% ---- Plot mu_a ----
figure('Name','mu_a sanity');
plot(wl, mua_epi, 'LineWidth', 2); hold on;
plot(wl, mua_derm, 'LineWidth', 2);
grid on; set(gca,'YScale','log');
xlabel('Wavelength [nm]'); ylabel('\mu_a [cm^{-1}]');
title('\mu_a from Shimojo (interp, log scale)');
legend('Epidermis','Dermis','Location','best');

% ---- Plot mu_s' ----
figure('Name','mu_s'' sanity');
plot(wl, musp_epi, 'LineWidth', 2); hold on;
plot(wl, musp_derm, 'LineWidth', 2);
plot(wl, musp_epi_fit, '--', 'LineWidth', 2);
plot(wl, musp_derm_fit, '--', 'LineWidth', 2);
grid on; set(gca,'YScale','log');
xlabel('Wavelength [nm]'); ylabel('\mu_s'' [cm^{-1}]');
title('\mu_s'' Shimojo(interp) vs Review fit (log scale)');
legend('Epi Shimojo','Derm Shimojo','Epi fit','Derm fit','Location','best');

% ---- Plot mu_s (derived) ----
figure('Name','mu_s sanity');
plot(wl, mus_epi_const, 'LineWidth', 2); hold on;
plot(wl, mus_derm_const, 'LineWidth', 2);
plot(wl, mus_epi_glam, '--', 'LineWidth', 2);
plot(wl, mus_derm_glam, '--', 'LineWidth', 2);
grid on; set(gca,'YScale','log');
xlabel('Wavelength [nm]'); ylabel('\mu_s [cm^{-1}]');
title('\mu_s derived from \mu_s'': constant g vs g(\lambda) (log scale)');
legend('Epi g=0.9','Derm g=0.9','Epi g(\lambda)','Derm g(\lambda)','Location','best');
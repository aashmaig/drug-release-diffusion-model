% Run the diffusion model, compare it with our lab data, check mass balance,
% and fit the Ritger-Peppas equation to the measured release.

% Experimental data from the dye diffusion experiment (time in min, conc in mM)
my_data = readmatrix('my_lab_data.csv');
my_times = my_data(:,1);
my_concs = my_data(:,2);

% Bead parameters (14 gauge beads)
R_BEADS = 0.2784;   % bead radius (cm)
N_BEADS = 101;      % number of beads
C0 = 0.144;         % starting dye concentration in beads (mM)
D = 1.9e-6;         % diffusion coefficient (cm^2/s)
VOL_WATER = 8;      % ml, must match the value in matlabdiffusion.m

[t, c, c_beads] = matlabdiffusion(R_BEADS, N_BEADS, C0, D);

% Mass balance: dye in beads + dye in water should equal the starting amount
vol_beads = N_BEADS * (4/3) * pi * R_BEADS^3;      % ml
amount_start = C0 * vol_beads;                      % mM*ml = umol
amount_total = c_beads * vol_beads + c * VOL_WATER;
max_error = max(abs(amount_total - amount_start)) / amount_start * 100;
fprintf('Max mass balance error: %.2e %%\n', max_error);

% Model vs. experiment
figure;
plot(t, c, '-b', my_times, my_concs, 'diamondr');
xlabel('Time (min)');
ylabel('Conc (mM)');
title('Diffusion of dye from 14 gauge beads');
legend('Model', 'Experimental data', 'Location', 'southeast');
saveas(gcf, 'model_vs_data.png');

% Fraction released (Mt/Minf) from the experimental data
cinf = mean(my_concs(end-1:end));
my_mt_minf = my_concs / cinf;

% Ritger-Peppas fit
K = my_mt_minf(2);
N = 0.35;
mt_minf = ritger_peppas(K, N, t);

figure;
plot(t, mt_minf, '-b', my_times, my_mt_minf, 'diamondr');
xlabel('Time (min)');
ylabel('Fraction released (M_t / M_\infty)');
title('Ritger-Peppas equation for diffusion of dye from 14 gauge beads');
axis([0, 20, 0, 1.5]);
legend('RP equation', 'Experimental data', 'Location', 'southeast');
saveas(gcf, 'ritger_peppas_fit.png');

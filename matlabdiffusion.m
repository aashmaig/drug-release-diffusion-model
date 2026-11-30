% Diffusion model of controlled release experiment in BME 303L
% Ported from Excel diffusion model
function [time_min, conc_in_water, conc_in_beads] = matlabdiffusion( r_beads, n_beads, c0_beads, diff_coef)
    % Define constants in the model
    DT = 60.0;          % sec
    C0_WATER = 0;       % mM
    VOL_WATER = 8;      % ml
    % Unit conversions
    MIN2SEC = 60.0;
    MM2MOLPERML = 1000000;
    % Start and end time of simulation
    START_TIME = 0.0;   % sec
    END_TIME = 90.0 * MIN2SEC; % sec
    % Calculate volume and surface area of beads
    sa_beads = 4 * pi * (r_beads.^2) * n_beads;
    vol_beads = n_beads * pi * (4/3) * (r_beads.^3);
    % Define time
    time_sec = START_TIME:DT:END_TIME;
    time_min = time_sec/MIN2SEC;
    % Concentrations at time = 0
    conc_in_beads = c0_beads;
    conc_in_beads_mol_per_ml = conc_in_beads / MM2MOLPERML;
    moles_of_dye_in_beads = conc_in_beads_mol_per_ml * vol_beads;
    conc_in_water = C0_WATER;
    conc_in_water_mol_per_ml = conc_in_water / MM2MOLPERML;
    moles_of_dye_in_water = conc_in_water_mol_per_ml * VOL_WATER;
    % Calculate Fick's law diffusion at time = 0
    dcdx = (conc_in_water_mol_per_ml - conc_in_beads_mol_per_ml) / r_beads;
    flux = -diff_coef*dcdx;
    moles_diffused = flux*DT*sa_beads;
    % Do the calculations for the rest of the time points
    for i=2:length(time_min)
        % Update amount of dye in beads and in water
        moles_of_dye_in_water(i) = moles_of_dye_in_water(i-1) + moles_diffused(i-1);
        moles_of_dye_in_beads(i) = moles_of_dye_in_beads(i-1) - moles_diffused(i-1);
        % Recalculate concentrations
        conc_in_beads_mol_per_ml(i) = moles_of_dye_in_beads(i) / vol_beads;
        conc_in_beads(i) = conc_in_beads_mol_per_ml(i) * MM2MOLPERML;
        conc_in_water_mol_per_ml(i) = moles_of_dye_in_water(i) / VOL_WATER;
        conc_in_water(i) = conc_in_water_mol_per_ml(i) * MM2MOLPERML;
        % Calculate Fick's law
        dcdx(i) = (conc_in_water_mol_per_ml(i) - conc_in_beads_mol_per_ml(i)) / r_beads;
        flux(i) = -diff_coef*dcdx(i);
        moles_diffused(i) = flux(i)*DT*sa_beads;
    end
end

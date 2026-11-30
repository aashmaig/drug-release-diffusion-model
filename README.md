# Diffusion model of controlled-release drug delivery

A MATLAB model of dye (standing in for a drug) diffusing out of hydrogel beads into the surrounding solution over 90 minutes, compared against data from our lab experiment. Built for the controlled-release lab in BME 303L at UT Austin.

The model started as an Excel spreadsheet. It worked, but changing anything about the setup meant rebuilding rows by hand. In MATLAB it's a function, so testing a different bead design is one line.

![Model vs. experimental data](model_vs_data.png)

The model doesn't match the data well. The measured release is fast at the start and levels off around 0.019 mM within about 30 minutes, while the model starts slower and keeps rising past 0.04 mM. Two likely reasons: dye near the bead surface washes out right away (a burst release the model doesn't capture), and less dye was actually available to diffuse out than the starting concentration assumes. Fitting the diffusion coefficient and effective starting concentration to the data would be the next step.

## How it works

Every 60 seconds, the model:

1. Uses Fick's first law to calculate the flux of dye out of the beads. The gradient is the concentration difference between the beads and the solution, divided by the bead radius.
2. Multiplies the flux by the total bead surface area and the time step to get how much dye moved.
3. Moves that amount from the beads to the solution and recalculates both concentrations.

As dye leaves, the concentration difference shrinks, so release slows down and levels off.

## Comparing with the experiment

We measured dye concentration in the solution over time for 101 beads made with a 14 gauge needle (radius 0.2784 cm, starting concentration 0.144 mM). The run script plots the model against those measurements.

It also converts the measurements to fraction released (Mt/M∞, using the average of the last two points as M∞) and compares them with the Ritger-Peppas equation, Mt/M∞ = k·tⁿ, with n = 0.35.

![Ritger-Peppas fit](ritger_peppas_fit.png)

## Files

- `matlabdiffusion.m`: the Fick's law model. Takes bead radius, number of beads, starting concentration and diffusion coefficient. Returns time and the concentration in the solution and in the beads.
- `ritger_peppas.m`: the Ritger-Peppas equation
- `run_diffusion.m`: loads the data, runs the model, checks mass balance, fits Ritger-Peppas, and saves both plots
- `my_lab_data.csv`: our measurements (column 1: time in min, column 2: concentration in mM)

## Running it

Open `run_diffusion.m` in MATLAB and run it. It prints the largest mass balance error and saves `model_vs_data.png` and `ritger_peppas_fit.png`.

The mass balance check adds up the dye in the beads and in the solution at every time step and compares it with the starting amount. If that error ever grew, the model would be creating or losing dye somewhere.

To test a different bead design, change the radius, number of beads, starting concentration or diffusion coefficient at the top of the script. The solution volume (8 ml), time step (60 s) and run length (90 min) are fixed in `matlabdiffusion.m`.

## Assumptions

- Concentration is uniform inside each bead (no internal gradient)
- The solution is well mixed
- The diffusion coefficient stays constant
- Beads don't swell or degrade during the run
- Using the bead radius as the diffusion distance is a simplification. A full model would solve for the concentration profile inside each sphere.

## Author

Ahmed Ashmaig, Biomedical Engineering, UT Austin

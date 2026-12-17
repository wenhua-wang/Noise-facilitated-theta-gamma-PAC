# Noise facilitates hippocampal theta-gamma phase-amplitude coupling under weak periodic stimulation: A neural mass modeling study

## Overview

This repository contains MATLAB source code for investigating how noise influences hippocampal theta-gamma phase-amplitude coupling (PAC) under weak periodic stimulation. The coupled neural mass model integrates theta- and gamma-generating circuits with activity-dependent synaptic plasticity. Hybrid deterministic-stochastic forcing (HDSF) combines sinusoidal forcing with Gaussian colored noise (GCN).

The code includes open-loop and phase-specific closed-loop stimulation, stochastic numerical simulations, and PAC analysis using the modulation index (MI) and comodulograms.

## Files

| File | Description |
| --- | --- |
| `main_open.m` | Main script for open-loop simulations and PAC analysis. |
| `HIPP.m` | Coupled neural mass model under open-loop stimulation. |
| `main_closed.m` | Main script for closed-loop simulations. |
| `HIPP_closed.m` | Coupled neural mass model with phase-specific closed-loop stimulation. |
| `gauss.m` | Generation of Gaussian random increments for the background drive. |
| `gauss_colored.m` | Generation of Gaussian colored noise based on an Ornstein–Uhlenbeck process. |
| `FILT.m` | Band-pass filtering and Hilbert transform for phase and amplitude extraction. |
| `MIMA.m` | Computation of PAC comodulograms. |
| `ModIndex_v1.m` | Computation of the full-band MI and phase-amplitude distribution. |
| `ModIndex_v2.m` | MI calculation from extracted phase and amplitude signals for comodulogram analysis. |
| `eegfilt.m` | Band-pass filtering function from EEGLAB. |

## Requirements

- MATLAB
- Signal Processing Toolbox
- Symbolic Math Toolbox

The PAC analysis functions and `eegfilt.m` are included in the repository. Depending on the version of `eegfilt.m`, additional EEGLAB dependencies may be required. Ensure that all required functions are accessible on the MATLAB search path.

## Usage

Download the repository, open MATLAB, and set the current folder to the directory containing the source files.

### Open-loop stimulation

Run the following script:

```matlab
main_open
```

Adjust the sinusoidal amplitude and frequency, GCN intensity, and GCN correlation-rate parameter in the main script to investigate different stimulation conditions:

| Condition | Sinusoidal amplitude | GCN intensity |
| --- | --- | --- |
| No external stimulation | 0 | 0 |
| Sinusoidal stimulation alone | Nonzero | 0 |
| HDSF | Nonzero | Nonzero |

The background stochastic drive is distinct from the additional GCN component of HDSF and remains present in the absence of external stimulation.

### Closed-loop stimulation

Run the following script:

```matlab
main_closed
```

The closed-loop model is intended for investigating phase-specific stimulation triggered by detected theta peaks or troughs. Refer to `main_closed.m` and `HIPP_closed.m` for the stimulation parameters and the implementation of the triggering procedure.

## Simulation and PAC analysis

The simulations reported in the associated manuscript use a numerical integration time step of 0.1 ms (sampling frequency: 10 kHz). Full-length simulations and comodulogram calculations may require substantial memory and computation time.

PAC strength is quantified using the MI. For full-band PAC analysis, theta phase (4–8 Hz) and gamma amplitude (30–100 Hz) are extracted, and the theta phase is divided into 18 bins. The phase-amplitude distribution and comodulograms are used to characterize the coupling patterns.

Because the model contains stochastic inputs, individual simulation results may vary across realizations. A fixed random seed can be specified using MATLAB's `rng` function before generating the stochastic inputs.

## Experimental data

The experimental hippocampal local field potential (LFP) recordings used for comparison in the associated manuscript are publicly available from the Dryad Digital Repository: [https://doi.org/10.5061/dryad.12t21](https://doi.org/10.5061/dryad.12t21).

The experimental recordings are not included in this repository. The provided source files focus on model simulations and PAC analysis.

## Attribution

The modulation index calculation is based on the method of Tort et al. (2010). The `eegfilt` function is from EEGLAB (Delorme and Makeig, 2004). Original author notices and applicable third-party license terms should be retained.

## Citation

If you use this model or its source code in your research, please cite the associated manuscript and the archived code release when available.

# Regression-Guided P&O MPPT for Solar PV Systems

## Overview
This project implements a hybrid Maximum Power Point Tracking (MPPT) technique for solar PV systems by combining quadratic regression with the conventional Perturb and Observe (P&O) algorithm.

The regression model predicts the approximate maximum power point voltage (Vmpp), while P&O fine-tunes the operating point.

## Objectives
- Implement conventional P&O MPPT.
- Predict MPP voltage using quadratic regression.
- Develop a hybrid regression-guided P&O approach.
- Compare the performance of both methods under varying operating conditions.

## Technologies Used
- MATLAB
- Solar PV Modelling
- Quadratic Regression
- Perturb and Observe (P&O)
- Numerical Simulation

## Project Structure

```text
├── mppt_hybrid.m
├── mppt_comparison_table.csv
└── README.md
```

## How to Run
1. Install MATLAB.
2. Clone or download this repository.
3. Open the project folder in MATLAB.
4. Run:

```matlab
mppt_hybrid
```

The script performs the simulation, compares both MPPT methods, generates plots, and saves the performance comparison table.

## Performance Evaluation
The methods are compared using:
- MPPT efficiency
- Energy harvested
- Settling time
- Steady-state power ripple

## Key Learning Outcomes
- Solar PV system modelling.
- MPPT control techniques.
- Regression-based prediction.
- Integration of machine learning with conventional control.

## Limitations
The results are simulation-based and require hardware validation for real-world performance.

## Author
**Mayank Gangwal**

GitHub: [MayankGangwal-code](https://github.com/MayankGangwal-code)

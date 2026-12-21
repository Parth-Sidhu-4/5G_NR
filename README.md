# QoS-Aware Radio Resource Scheduling in 5G NR

**A comparative study of classical and optimization-based scheduling methods.**

## Overview

This project develops a standards-informed, slot-level simulator for the 5G NR downlink to study how radio resources can be allocated efficiently among users with different Quality of Service (QoS) requirements.

The objective is to evaluate the trade-offs between goodput, latency, QoS satisfaction and computational complexity using classical scheduling algorithms and Operations Research techniques.

## Key Features

- 5G NR downlink simulation with a 0.5 ms slot duration.
- 3GPP TR 38.901 UMa and TDL channel modelling.
- Transport block size (TBS) calculation based on 3GPP TS 38.214.
- 5QI-based QoS modelling and MATLAB-calibrated link adaptation.
- Comparative scheduler benchmarking with paired-seed 95% confidence intervals.

## Scheduling Algorithms

| Classical methods (examples) | Optimization-based methods |
| --- | --- |
| Proportional Fair (PF) | Mixed-Integer Linear Programming (MILP) |
| Modified Largest Weighted Delay First (M-LWDF) | Genetic Algorithm (GA) |
| MaxWeight | Simulated Annealing (SA) |

## Key Findings

- Optimization-based methods achieved approximately **8–9% higher goodput** than Proportional Fair in the reported experiments.
- The optimizers did not improve delay and exceeded the **0.5 ms** slot-time budget.
- Introducing a delay cap in M-LWDF improved overload delay compliance from **32% to 80%**.

These results illustrate the trade-off between optimization quality and real-time scheduling feasibility.

## Technologies

- Python
- MATLAB and 5G Toolbox
- Gurobi Optimizer
- NumPy

## Standards Referenced

- **3GPP TS 38.211:** NR physical channels and modulation
- **3GPP TS 38.214:** Physical layer procedures for data
- **3GPP TR 38.901:** Channel modelling
- **3GPP TS 23.501:** 5G system architecture and QoS

## Project Status

Academic research project under development. The simulator is intended for comparative research and is not a production-ready or fully 3GPP-compliant gNB scheduler.

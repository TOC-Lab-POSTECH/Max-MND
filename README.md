# Maximum Numerical Discrepancy (Max-MND)

This repository provides an exact algorithm and two approximation algorithms for the Maximum Numerical Discrepancy (Max-MND) problem. Given a set `P` of `n` points on a two-dimensional grid, the goal is to find an axis-aligned rectangle `R` that maximizes the absolute difference between the number of points inside `R` and the expected count under a uniform distribution. The expected count is `n` times the fraction of the grid domain's area covered by `R`.

The two approximation algorithms use ε-sampling with ε-covers and the Range Counting Oracle (RCO) model, respectively. All implementations are written in C++17 and support research experiments that compare runtime and discrepancy across input sizes.

## Requirements

## Data Structure & Algorithm
## Range Counting Oracle Data structure
The Range Counting Oracle (RCO) is a data structure, such as range trees, for accessing a large 2D point set without scanning all points explicitly. Instead of reading individual points, oracle answers queries of the form: "How many points lie inside an axis-aligned rectangle $[x_1, x_2] \times [y_1, y_2]$" This model is useful when direct access to the dataset is expensive or restricted, and we want algorithms whose complexity is measured by the number of oracle queries (rather than by runtime on the full input).
In this project, the RCO is used as the main primitive to support sublinear geometric algorithms by enabling hierarchical space decomposition basend only on rectangle counting queries.

## How to run(On Mac)
We use brew to install the requirements.

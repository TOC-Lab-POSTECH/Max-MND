# Maximum Numerical Discrepancy (Max-MND)

This repository provides C++17 implementations of one exact algorithm and two approximation algorithms for the **Maximum Numerical Discrepancy** problem. The experiment runner compares the rectangles found by the three methods on the same point set and records their discrepancy and running time.

Given a set $P$ of $n$ points in the square $[0,\Delta]^2$, the goal is to find an axis-aligned rectangle $R$ that maximizes

$$
D(R) = \left| |P \cap R| - n \frac{\mathrm{area}(R)}{\Delta^2} \right|.
$$

The first term inside the absolute value counts the points in $R$. The second gives the expected count under a uniform distribution over the square. A rectangle can therefore have high discrepancy either because it contains more points than expected or because it contains fewer.

## Requirements

- A C++17 compiler and standard library with floating-point `std::from_chars` support.
- The macOS instructions below use GNU GCC 15, available through Homebrew. The benchmark builds directly from the C++ sources. [Homebrew GCC 15](https://formulae.brew.sh/formula/gcc@15)

## Data Structure & Algorithm

| Method | Implementation |
| --- | --- |
| Exact algorithm | `class/source/exact_alg.cpp` |
| ε-sampling based approximation | `class/source/sampling.cpp` |
| Range Counting Oracle based approximation | `class/source/approx_alg.cpp`, `class/source/RCO.cpp` |

### Range Counting Oracle Data structure

The Range Counting Oracle (RCO) is a data structure, such as range trees, for accessing a large 2D point set without scanning all points explicitly. Instead of reading individual points, oracle answers queries of the form: "How many points lie inside an axis-aligned rectangle $[x_1, x_2] \times [y_1, y_2]$" This model is useful when direct access to the dataset is expensive or restricted, and we want algorithms whose complexity is measured by the number of oracle queries (rather than by runtime on the full input).
In this project, the RCO is used as the main primitive to support sublinear geometric algorithms by enabling hierarchical space decomposition basend only on rectangle counting queries.

## How to run(On Mac)

### 1. Get the release and build the benchmark

```bash
brew install gcc@15
git clone --branch v1.0.0 https://github.com/TOC-Lab-POSTECH/Max-MND.git
cd Max-MND

"$(brew --prefix gcc@15)/bin/g++-15" -std=c++17 -O2 -I class/header \
  class/main.cpp \
  class/source/experiment.cpp \
  class/source/exact_alg.cpp \
  class/source/approx_alg.cpp \
  class/source/RCO.cpp \
  class/source/sampling.cpp \
  -o mnd_bench
```

### 2. Run a small experiment

```bash
./mnd_bench 12 32 0.5,0.25 2 0 1 0.1 > results.csv
```

This runs all three algorithms on 12 points with grid parameter `delta=32`, using two ε values and two trials. The program writes a header and **four data rows** to `results.csv`. Within each trial, all methods and ε values use the same point set. The runner computes the exact result once per trial and reuses it for both ε values.

To run only the two approximation algorithms on the same inputs, use `--approx-only`.

```bash
./mnd_bench --approx-only 12 32 0.5,0.25 2 0 1 0.1 > approx-results.csv
```

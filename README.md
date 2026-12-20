# Maximum Numerical Discrepancy (Max-MND)

This repository provides C++17 implementations of one exact algorithm and two approximation algorithms for the **Maximum Numerical Discrepancy** problem. The experiment runner compares the rectangles found by the three methods on the same point set and records their discrepancy and running time.

Given a set $P$ of $n$ points in the square $[0,\Delta]^2$, the goal is to find an axis-aligned rectangle $R$ that maximizes

$$
D(R) = \left|\, |P \cap R| - n \frac{\operatorname{area}(R)}{\Delta^2} \,\right|.
$$

The first term inside the absolute value counts the points in $R$. The second gives the expected count under a uniform distribution over the square. A rectangle can therefore have high discrepancy either because it contains more points than expected or because it contains fewer.

## Requirements

- A C++17 compiler and standard library with floating-point `std::from_chars` support.
- The macOS instructions below use GNU GCC 15, available through Homebrew. The benchmark builds directly from the C++ sources. [Homebrew GCC 15](https://formulae.brew.sh/formula/gcc@15)

## Data Structure & Algorithm
## Range Counting Oracle Data structure
The Range Counting Oracle (RCO) is a data structure, such as range trees, for accessing a large 2D point set without scanning all points explicitly. Instead of reading individual points, oracle answers queries of the form: "How many points lie inside an axis-aligned rectangle $[x_1, x_2] \times [y_1, y_2]$" This model is useful when direct access to the dataset is expensive or restricted, and we want algorithms whose complexity is measured by the number of oracle queries (rather than by runtime on the full input).
In this project, the RCO is used as the main primitive to support sublinear geometric algorithms by enabling hierarchical space decomposition basend only on rectangle counting queries.

## How to run(On Mac)
We use brew to install the requirements.

# halton

An R package for pseudo-random number generation using Halton sequences. The core is written in C++ (via Rcpp/RcppArmadillo) for speed.

## Overview

Halton sequences are low-discrepancy sequences that provide more uniform coverage of the sample space compared to standard pseudo-random number generators. This package provides Halton-sequence-based alternatives to common R distribution functions.

## Installation

```r
# Install from GitHub
devtools::install_github("bamonroe/halton")
```

## Functions

| Function | Description |
|---|---|
| `hseq(H, prime, burn)` | Generate a raw Halton sequence |
| `hunif(H, min, max, prime, burn)` | Uniform distribution draws |
| `hnorm(H, mean, sd, prime, burn)` | Normal distribution draws |
| `hgamma(H, shape, scale, prime, burn)` | Gamma distribution draws |
| `hlnorm(H, mean, sd, prime, burn)` | Log-normal distribution draws |
| `mvhnorm(H, means, sigma, burn)` | Multivariate normal draws |
| `mvhnormInv(H, means, sigma, burn)` | Multivariate normal inversion (returns CDF values) |
| `getPrimes(n)` | Get `n` prime numbers starting from 3 |

## Example

```r
library(halton)

# 1000 standard normal draws using a Halton sequence
x <- hnorm(1000, mean = 0, sd = 1)

# Multivariate normal draws
mu <- c(0, 0)
sigma <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
draws <- mvhnorm(500, mu, sigma)
```

## License

GPL-2

# Basic C++ Option Pricing Tool

Compact personal C++ implementation for European option pricing.

## Scope

- Black-Scholes closed-form pricing
- Monte Carlo pricing under geometric Brownian motion
- Call and put payoff support
- Configurable input parameters in `main`
- Convergence comparison across path counts
- Standard error reporting
- Optional antithetic variates check

## Compile

```bash
g++ -std=c++17 -O2 option_pricer.cpp -o option_pricer
```

or:

```bash
make
```

## Run

```bash
./option_pricer
```

## Interview framing

This is a small personal implementation, not a production-grade pricing library.  
The purpose is to connect option pricing theory with C++ implementation and understand Monte Carlo convergence.

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

struct OptionParams {
    double S0;      // spot price
    double K;       // strike
    double r;       // risk-free rate
    double q;       // dividend yield
    double sigma;   // volatility
    double T;       // time to maturity in years
    bool is_call;   // true = call, false = put
};

double normal_cdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

class BlackScholesPricer {
public:
    static double price(const OptionParams& p) {
        validate(p);

        double sqrtT = std::sqrt(p.T);
        double d1 = (std::log(p.S0 / p.K) + (p.r - p.q + 0.5 * p.sigma * p.sigma) * p.T)
                    / (p.sigma * sqrtT);
        double d2 = d1 - p.sigma * sqrtT;

        if (p.is_call) {
            return p.S0 * std::exp(-p.q * p.T) * normal_cdf(d1)
                 - p.K  * std::exp(-p.r * p.T) * normal_cdf(d2);
        }
        return p.K  * std::exp(-p.r * p.T) * normal_cdf(-d2)
             - p.S0 * std::exp(-p.q * p.T) * normal_cdf(-d1);
    }

private:
    static void validate(const OptionParams& p) {
        if (p.S0 <= 0.0 || p.K <= 0.0 || p.T <= 0.0 || p.sigma <= 0.0) {
            throw std::invalid_argument("S0, K, T, and sigma must be positive.");
        }
    }
};

struct MCResult {
    double price;
    double standard_error;
};

class MonteCarloPricer {
public:
    static MCResult price(const OptionParams& p,
                          int num_paths,
                          unsigned int seed = 42,
                          bool antithetic = false) {
        if (num_paths <= 0) {
            throw std::invalid_argument("num_paths must be positive.");
        }

        std::mt19937 rng(seed);
        std::normal_distribution<double> normal(0.0, 1.0);

        double drift = (p.r - p.q - 0.5 * p.sigma * p.sigma) * p.T;
        double diffusion = p.sigma * std::sqrt(p.T);
        double discount = std::exp(-p.r * p.T);

        double sum_payoff = 0.0;
        double sum_payoff_sq = 0.0;
        int effective_paths = 0;

        for (int i = 0; i < num_paths; ++i) {
            double z = normal(rng);
            add_payoff(p, drift, diffusion, z, sum_payoff, sum_payoff_sq);
            ++effective_paths;

            if (antithetic) {
                add_payoff(p, drift, diffusion, -z, sum_payoff, sum_payoff_sq);
                ++effective_paths;
            }
        }

        double mean_payoff = sum_payoff / effective_paths;
        double mean_payoff_sq = sum_payoff_sq / effective_paths;
        double variance = std::max(0.0, mean_payoff_sq - mean_payoff * mean_payoff);
        double standard_error = discount * std::sqrt(variance / effective_paths);

        return {discount * mean_payoff, standard_error};
    }

private:
    static double payoff(const OptionParams& p, double ST) {
        if (p.is_call) {
            return std::max(ST - p.K, 0.0);
        }
        return std::max(p.K - ST, 0.0);
    }

    static void add_payoff(const OptionParams& p,
                           double drift,
                           double diffusion,
                           double z,
                           double& sum_payoff,
                           double& sum_payoff_sq) {
        double ST = p.S0 * std::exp(drift + diffusion * z);
        double po = payoff(p, ST);
        sum_payoff += po;
        sum_payoff_sq += po * po;
    }
};

void print_params(const OptionParams& p) {
    std::cout << "Option parameters\n";
    std::cout << "-----------------\n";
    std::cout << "Type  : " << (p.is_call ? "Call" : "Put") << "\n";
    std::cout << "S0    : " << p.S0 << "\n";
    std::cout << "K     : " << p.K << "\n";
    std::cout << "r     : " << p.r << "\n";
    std::cout << "q     : " << p.q << "\n";
    std::cout << "sigma : " << p.sigma << "\n";
    std::cout << "T     : " << p.T << "\n\n";
}

int main() {
    try {
        OptionParams params{
            100.0,   // S0
            100.0,   // K
            0.05,    // r
            0.00,    // q
            0.20,    // sigma
            1.00,    // T
            true     // is_call
        };

        print_params(params);

        double bs_price = BlackScholesPricer::price(params);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "Black-Scholes price: " << bs_price << "\n\n";

        std::vector<int> path_counts = {1000, 10000, 100000, 500000};

        std::cout << "Monte Carlo convergence check\n";
        std::cout << "---------------------------------------------------------------\n";
        std::cout << std::setw(12) << "Paths"
                  << std::setw(16) << "MC Price"
                  << std::setw(16) << "Std Error"
                  << std::setw(16) << "MC - BS" << "\n";
        std::cout << "---------------------------------------------------------------\n";

        for (int n : path_counts) {
            MCResult result = MonteCarloPricer::price(params, n, 42, false);
            std::cout << std::setw(12) << n
                      << std::setw(16) << result.price
                      << std::setw(16) << result.standard_error
                      << std::setw(16) << result.price - bs_price << "\n";
        }

        std::cout << "\nOptional antithetic variates check\n";
        MCResult anti = MonteCarloPricer::price(params, 100000, 42, true);
        std::cout << "Antithetic MC price: " << anti.price
                  << ", std error: " << anti.standard_error
                  << ", diff vs BS: " << anti.price - bs_price << "\n";

    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }

    return 0;
}

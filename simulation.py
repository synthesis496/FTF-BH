#!/usr/bin/env python3
"""Toy simulation of a two-component state on Fibonacci-spaced time steps."""

import argparse
import csv
import math
import sys
from contextlib import nullcontext


PHI = (1 + math.sqrt(5)) / 2


def fibonacci_intervals(steps):
    """Return the first `steps` Fibonacci numbers, starting with 1, 1."""
    if steps < 1:
        raise ValueError("steps must be at least 1")
    intervals = [1, 1]
    while len(intervals) < steps:
        intervals.append(intervals[-1] + intervals[-2])
    return intervals[:steps]


def compute_t_fib_smooth(t, tau_0, sigma, n_max):
    """Evaluate the finite Gaussian envelope over Fibonacci-spaced times."""
    if tau_0 <= 0:
        raise ValueError("tau_0 must be positive")
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    if not isinstance(n_max, int) or isinstance(n_max, bool) or n_max < 1:
        raise ValueError("n_max must be a positive integer")

    return sum(
        math.exp(-((t - interval * tau_0) ** 2) / (sigma ** 2))
        for interval in fibonacci_intervals(n_max)
    )


def compute_echo_waveform(t, tau_0, sigma, f_qnm, gamma, n_max, spacing="fibonacci"):
    """Evaluate the zero-phase damped echo waveform at scalar time t."""
    for name, value in (("t", t), ("tau_0", tau_0), ("sigma", sigma),
                        ("f_qnm", f_qnm), ("gamma", gamma)):
        if not math.isfinite(value):
            raise ValueError("{} must be finite".format(name))
    if tau_0 <= 0 or sigma <= 0 or f_qnm <= 0:
        raise ValueError("tau_0, sigma and f_qnm must be positive")
    if not 0 < gamma < 1:
        raise ValueError("gamma must be between 0 and 1")
    if not isinstance(n_max, int) or isinstance(n_max, bool) or n_max < 1:
        raise ValueError("n_max must be a positive integer")
    if spacing == "fibonacci":
        arrivals = fibonacci_intervals(n_max)
    elif spacing == "periodic":
        arrivals = range(1, n_max + 1)
    else:
        raise ValueError("spacing must be 'fibonacci' or 'periodic'")

    return sum(
        gamma ** n
        * math.exp(-((t - arrival * tau_0) / sigma) ** 2)
        * math.cos(2 * math.pi * f_qnm * (t - arrival * tau_0))
        for n, arrival in enumerate(arrivals, start=1)
    )


def compute_t_fib_fold(t, tau_0, sigma, n_max):
    """Evaluate the envelope at the fractional-part coordinate {phi * t}."""
    folded_time = (PHI * t) % 1
    return compute_t_fib_smooth(folded_time, tau_0, sigma, n_max)


def compute_spectral_density(omega, tau_0, a, m_max, phases=None):
    """Evaluate the finite Fibonacci spectral-density series."""
    if tau_0 <= 0:
        raise ValueError("tau_0 must be positive")
    if a <= 0:
        raise ValueError("a must be positive")
    if not isinstance(m_max, int) or isinstance(m_max, bool) or m_max < 1:
        raise ValueError("m_max must be a positive integer")
    if phases is not None and len(phases) < m_max:
        raise ValueError("phases must contain at least m_max values")

    return sum(
        PHI ** (-a * m)
        * math.cos(PHI ** m * omega * tau_0 + (phases[m - 1] if phases is not None else 0))
        for m in range(1, m_max + 1)
    )


def simulate(steps=10, dt_unit=0.1, initial_state=(1 / math.sqrt(2), 1 / math.sqrt(2))):
    """Evolve amplitudes in the eigenbasis of M = diag(1, -1).

    The chosen dynamics are i d(psi)/dt = M psi, sampled after each
    Fibonacci-sized interval. The fractional part of phi*t is a toy
    interpretation of the README's folded-time expression.
    """
    if dt_unit <= 0:
        raise ValueError("dt_unit must be positive")
    if len(initial_state) != 2:
        raise ValueError("initial_state must contain two amplitudes")

    plus, minus = map(complex, initial_state)
    elapsed = 0.0
    partial_sum_plus = 0j
    initial_norm = abs(plus) ** 2 + abs(minus) ** 2
    rows = []

    for step, fibonacci_interval in enumerate(fibonacci_intervals(steps), start=1):
        dt = fibonacci_interval * dt_unit
        plus *= complex(math.cos(dt), -math.sin(dt))
        minus *= complex(math.cos(dt), math.sin(dt))
        elapsed += dt

        # (I + M)psi = (2*psi_plus, 0) in this eigenbasis.
        symmetric_plus = 2 * plus
        partial_sum_plus += fibonacci_interval * symmetric_plus
        rows.append({
            "step": step,
            "fibonacci_interval": fibonacci_interval,
            "elapsed_time": elapsed,
            "folded_time": (PHI * elapsed) % 1,
            "state_norm": abs(plus) ** 2 + abs(minus) ** 2,
            "symmetric_component": abs(symmetric_plus),
            "weighted_partial_sum": abs(partial_sum_plus),
        })

    return rows, initial_norm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("operator", "waveform"), default="operator",
                        help="simulation mode (default: operator)")
    parser.add_argument("--steps", type=int, default=10, help="number of Fibonacci time steps")
    parser.add_argument("--dt-unit", type=float, default=0.1, help="arbitrary time unit per Fibonacci interval")
    parser.add_argument("--tau-0", type=float, default=1.0, help="characteristic time scale for waveform mode")
    parser.add_argument("--sigma", type=float, default=0.1, help="Gaussian pulse width for waveform mode")
    parser.add_argument("--t-max", type=float, default=10.0, help="maximum waveform time")
    parser.add_argument("--dt", type=float, default=0.1, help="waveform time step")
    parser.add_argument("--n-max", type=int, default=10, help="number of Fibonacci pulses")
    parser.add_argument("--csv", metavar="PATH", help="write the output table to PATH instead of stdout")
    args = parser.parse_args()

    try:
        if args.mode == "waveform":
            if args.dt <= 0:
                raise ValueError("dt must be positive")
            if args.t_max < 0:
                raise ValueError("t_max must be non-negative")
            if not math.isfinite(args.dt) or not math.isfinite(args.t_max):
                raise ValueError("dt and t_max must be finite")
            rows = []
            for index in range(math.floor(args.t_max / args.dt) + 1):
                time = index * args.dt
                rows.append({
                    "time": time,
                    "t_fib_smooth": compute_t_fib_smooth(time, args.tau_0, args.sigma, args.n_max),
                    "t_fib_fold": compute_t_fib_fold(time, args.tau_0, args.sigma, args.n_max),
                })
        else:
            rows, _ = simulate(args.steps, args.dt_unit)
    except ValueError as error:
        parser.error(str(error))

    output = open(args.csv, "w", newline="", encoding="utf-8") if args.csv else nullcontext(sys.stdout)
    with output as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

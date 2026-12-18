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
    parser.add_argument("--steps", type=int, default=10, help="number of Fibonacci time steps")
    parser.add_argument("--dt-unit", type=float, default=0.1, help="arbitrary time unit per Fibonacci interval")
    parser.add_argument("--csv", metavar="PATH", help="write the output table to PATH instead of stdout")
    args = parser.parse_args()

    try:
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

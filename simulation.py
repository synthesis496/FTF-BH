#!/usr/bin/env python3
"""Toy simulation of a two-component state on Fibonacci-spaced time steps."""

import argparse
import cmath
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


def exact_fibonacci_coordinate(t, tau_0):
    """Map t >= tau_0 to the distinct, piecewise-linear Fibonacci ruler."""
    if not math.isfinite(tau_0) or tau_0 <= 0:
        raise ValueError("tau_0 must be finite and positive")
    if not math.isfinite(t) or t < tau_0:
        raise ValueError("time must be finite and at least tau_0")
    scaled = t / tau_0
    if not math.isfinite(scaled):
        raise ValueError("time divided by tau_0 exceeds the finite range")
    lower, upper, coordinate = 1, 2, 1
    while scaled > upper:
        lower, upper = upper, lower + upper
        coordinate += 1
    return coordinate + (scaled - lower) / (upper - lower)


def score_emergence_coordinates(peaks, tau_0):
    """Score already-selected peaks; do not extend the ruler below tau_0."""
    if not math.isfinite(tau_0) or tau_0 <= 0:
        raise ValueError("tau_0 must be finite and positive")
    previous = None
    scored = matched = pairs = next_integer_pairs = unit_step_pairs = 0
    matched_knots = set()
    for row in peaks:
        if not math.isfinite(row["arrival_time"]) or row["arrival_time"] < 0:
            raise ValueError("peak time must be finite and non-negative")
        if row["arrival_time"] < tau_0:
            previous = None
            continue
        coordinate = exact_fibonacci_coordinate(row["arrival_time"], tau_0)
        integer = round(coordinate)
        residual = coordinate - integer
        match = int(abs(residual) <= 0.25)
        row.update(u_exact=coordinate, nearest_u_integer=integer,
                   u_residual=residual, u_match=match)
        scored += 1
        matched += match
        if match:
            matched_knots.add(integer)
        if previous is not None:
            spacing = coordinate - previous["u_exact"]
            unit_step = int(abs(spacing - 1) <= 0.25)
            next_integer = int(match and previous["u_match"] and
                               integer == previous["nearest_u_integer"] + 1)
            row.update(u_spacing=spacing, u_spacing_residual=spacing - 1,
                       u_unit_step_match=unit_step, u_next_integer_match=next_integer)
            pairs += 1
            unit_step_pairs += unit_step
            next_integer_pairs += next_integer
        previous = row
    return {"scored_peak_count": scored, "matched_peak_count": matched,
            "matched_knot_count": len(matched_knots),
            "peak_match_fraction": matched / scored if scored else "",
            "scored_pair_count": pairs, "unit_step_pair_count": unit_step_pairs,
            "next_integer_pair_count": next_integer_pairs}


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


def simulate_periodic(steps=10, dt_unit=0.1,
                      initial_state=(1 / math.sqrt(2), 1 / math.sqrt(2)),
                      points=64):
    """Evolve even/odd modes on a circle and measure the centered mirror sum."""
    if not math.isfinite(dt_unit) or dt_unit <= 0:
        raise ValueError("dt_unit must be finite and positive")
    if len(initial_state) != 2 or not all(math.isfinite(abs(v)) for v in initial_state):
        raise ValueError("initial_state must contain two finite amplitudes")
    if not isinstance(points, int) or isinstance(points, bool) or points < 3:
        raise ValueError("points must be an integer of at least 3")
    plus, minus = map(complex, initial_state)
    initial_norm = abs(plus) ** 2 + abs(minus) ** 2
    distance = [min(j, points - j) for j in range(points)]
    even = [math.cos(2 * math.pi * j / points) for j in distance]
    odd = [0.0 if j == 0 or 2 * j == points else
           math.copysign(math.sin(2 * math.pi * distance[j] / points),
                         points / 2 - j) for j in range(points)]
    accumulated = [0j] * points
    elapsed = 0.0
    total_increment_norm = 0.0
    rows = []
    for step, interval in enumerate(fibonacci_intervals(steps), 1):
        dt = interval * dt_unit
        plus *= complex(math.cos(dt), -math.sin(dt))
        minus *= complex(math.cos(dt), math.sin(dt))
        elapsed += dt
        field = [plus * e + minus * o for e, o in zip(even, odd)]
        residual = [field[j] - field[-j % points] for j in range(points)]
        increment = [dt * value for value in residual]
        accumulated = [a + b for a, b in zip(accumulated, increment)]
        def rms(values):
            return math.sqrt(sum(abs(v) ** 2 for v in values) / points)
        increment_norm = rms(increment)
        total_increment_norm += increment_norm
        cancellation_norm = rms(accumulated)
        phase_differences = [
            math.atan2((field[j] * field[-j % points].conjugate()).imag,
                       (field[j] * field[-j % points].conjugate()).real)
            for j in range(points)
            if abs(field[j]) > 1e-14 and abs(field[-j % points]) > 1e-14
        ]
        rows.append({
            "step": step, "fibonacci_interval": interval, "elapsed_time": elapsed,
            "folded_time": (PHI * elapsed) % 1,
            "state_norm": abs(plus) ** 2 + abs(minus) ** 2,
            "symmetric_component": rms(residual),
            "weighted_partial_sum": cancellation_norm,
            "boundary": "periodic", "phase_residual_rms_rad": math.sqrt(
                sum(value ** 2 for value in phase_differences) / len(phase_differences)
            ) if phase_differences else 0.0,
            "increment_norm": increment_norm,
            "normalized_cancellation_norm": (
                cancellation_norm / total_increment_norm if total_increment_norm else 0.0),
        })
    return rows, initial_norm


def add_binet_pairing(rows, dt_unit=0.1,
                      initial_state=(1 / math.sqrt(2), 1 / math.sqrt(2)),
                      points=64):
    """Add the proposed negative-index terms beside the unpaired baseline."""
    plus, minus = map(complex, initial_state)
    distance = [min(j, points - j) for j in range(points)]
    even = [math.cos(2 * math.pi * j / points) for j in distance]
    odd = [0.0 if j == 0 or 2 * j == points else
           math.copysign(math.sin(2 * math.pi * distance[j] / points),
                         points / 2 - j) for j in range(points)]
    paired = [0j] * points
    paired_norm_sum = 0.0
    unpaired = [0j] * points
    unpaired_norm_sum = 0.0
    for row in rows:
        interval = row["fibonacci_interval"]
        dt = interval * dt_unit
        plus *= complex(math.cos(dt), -math.sin(dt))
        minus *= complex(math.cos(dt), math.sin(dt))
        field = [plus * e + minus * o for e, o in zip(even, odd)]
        residual = [field[j] - field[-j % points] for j in range(points)]
        positive = [interval * dt_unit * value for value in residual]
        sign = (-1) ** (row["step"] + 1)
        paired_increment = [(1 + sign) * value for value in positive]
        paired = [a + b for a, b in zip(paired, paired_increment)]
        unpaired = [a + b for a, b in zip(unpaired, positive)]

        def rms(values):
            return math.sqrt(sum(abs(value) ** 2 for value in values) / points)

        increment_norm = rms(paired_increment)
        paired_norm_sum += increment_norm
        unpaired_norm_sum += rms(positive)
        row["binet_paired_partial_sum"] = rms(paired)
        row["binet_paired_increment_norm"] = increment_norm
        row["binet_paired_convergence_ratio"] = (
            rms(paired) / paired_norm_sum if paired_norm_sum else 0.0)
        row["unpaired_convergence_ratio"] = (
            rms(unpaired) / unpaired_norm_sum if unpaired_norm_sum else 0.0)
    return rows


def folding_field(x, first, second, offset=0.0):
    """Apply I + M after fractional folding to a two-mode periodic field."""
    folded = (PHI * x) % 1

    def field(position):
        phase = cmath.exp(2j * math.pi * position)
        return first * phase + second / phase

    return folded, field(folded) + offset - field(-folded)


def evolve_coupled_modes(states, duration, damping, coupling, fold_factor, max_step=0.02):
    """Split-step cubic dimer with exact radial and linear-coupling substeps."""
    if not math.isfinite(max_step) or max_step <= 0:
        raise ValueError("max_step must be finite and positive")
    count = math.ceil(duration / max_step)
    step = duration / count
    beta = 2 * math.pi / PHI
    frequencies = (beta, beta / PHI)
    amplitudes = list(states)

    def radial(values):
        result = []
        for value in values:
            magnitude = abs(value)
            if magnitude < 1e-14:
                raise ValueError("radial relaxation is undefined at zero amplitude")
            radius = 1 + (magnitude - 1) * math.exp(damping * step / 2)
            result.append(radius * value / magnitude)
        return result

    def onsite(values):
        return [value * cmath.exp(0.5j * step * (frequency + coupling * abs(value)**2))
                for value, frequency in zip(values, frequencies)]

    angle = coupling * fold_factor * step / 4
    cosine, sine = math.cos(angle), math.sin(angle)
    for _ in range(count):
        amplitudes = onsite(radial(amplitudes))
        first, second = amplitudes
        amplitudes = [cosine * first + 1j * sine * second,
                      cosine * second + 1j * sine * first]
        amplitudes = radial(onsite(amplitudes))
    return amplitudes


def simulate_emergence(generations=10, tau_0=1.0, damping=-0.1,
                       coupling=0.0, initial_phase=0.0, max_step=0.02):
    """Compare event and dense-sampled peaks in a substitution-driven toy model."""
    if (not isinstance(generations, int) or isinstance(generations, bool)
            or not 1 <= generations <= 16):
        raise ValueError("emergence steps must be an integer between 1 and 16")
    if not math.isfinite(tau_0) or tau_0 <= 0:
        raise ValueError("tau_0 must be finite and positive")
    if not math.isfinite(damping) or damping > 0:
        raise ValueError("emergence damping must be finite and non-positive")
    if not math.isfinite(coupling) or not 0 <= coupling <= 4:
        raise ValueError("nonlinear coupling must be finite and between 0 and 4")
    if not math.isfinite(initial_phase):
        raise ValueError("initial phase must be finite")

    word = "A"
    for _ in range(generations):
        word = "".join("AB" if symbol == "A" else "A" for symbol in word)

    beta = 2 * math.pi / PHI
    states = [0.5 + 0j, -1.5 * cmath.exp(1j * initial_phase)]
    elapsed = 0.0
    events, samples = [], []

    def observe(time, symbol, index, state, sample_kind):
        folded, output = folding_field(0.25, *state)
        phase_difference = state[0] * (-state[1]).conjugate()
        residual = math.atan2(phase_difference.imag, phase_difference.real)
        power = abs(output) ** 2 / (
            4 * math.sin(2 * math.pi * folded) ** 2
            * (abs(state[0]) + abs(state[1])) ** 2
        )
        return {
            "nonlinear_coupling": coupling, "initial_phase_offset_rad": initial_phase,
            "damping": damping, "tau_0": tau_0, "generations": generations,
            "max_step_tau_0": max_step,
            "sample_kind": sample_kind, "event": index, "interval": symbol,
            "arrival_time": time, "folded_coordinate": folded,
            "mode_1_amplitude": abs(state[0]), "mode_2_amplitude": abs(state[1]),
            "escape_power": abs(output) ** 2, "normalized_interference": power,
            "phase_lock_residual_rad": residual,
            "is_escape_peak": 0, "nearest_fibonacci_index": "",
            "nearest_fibonacci_time": "", "fibonacci_residual": "",
            "fibonacci_match": "",
            "u_exact": "", "nearest_u_integer": "", "u_residual": "", "u_match": "",
            "u_spacing": "", "u_spacing_residual": "", "u_unit_step_match": "",
            "u_next_integer_match": "",
        }

    if not math.isfinite(max_step) or not 0.001 <= max_step <= 0.1:
        raise ValueError("emergence step must be finite and between 0.001 and 0.1")
    samples.append(observe(0.0, "", 0, states, "continuous_peak"))
    for index, symbol in enumerate(word, 1):
        scaled_duration = 1 if symbol == "A" else PHI
        duration = tau_0 * scaled_duration
        start = elapsed
        elapsed = start + duration
        if not math.isfinite(elapsed):
            raise ValueError("emergence elapsed time exceeds the finite range")
        count = math.ceil(scaled_duration / max_step)
        step = scaled_duration / count
        start_states = states[:]
        probe = 0.25 if symbol == "A" else 0.5
        fold_factor = math.sin(2 * math.pi * ((PHI * probe) % 1)) ** 2
        for sample in range(1, count + 1):
            if coupling:
                states = evolve_coupled_modes(states, step, damping, coupling,
                                              fold_factor, max_step)
            else:
                position = scaled_duration * sample / count
                decay = math.exp(damping * position)
                states = []
                for value, frequency_ratio in zip(start_states, (1.0, 1 / PHI)):
                    radius = 1 + (abs(value) - 1) * decay
                    states.append(radius * value / abs(value) *
                                  cmath.exp(1j * beta * frequency_ratio * position))
            time = elapsed if sample == count else start + tau_0 * step * sample
            row = observe(time, symbol, index, states, "continuous_peak")
            samples.append(row)
            if sample == count:
                events.append(dict(row, sample_kind="event"))

    targets = [(1, tau_0)]
    previous, current, fib_index = 1, 2, 3
    while current * tau_0 <= elapsed:
        targets.append((fib_index, current * tau_0))
        previous, current = current, previous + current
        fib_index += 1
    def detect(series):
        peaks = []
        for i in range(1, len(series) - 1):
            value = series[i]["normalized_interference"]
            if (value >= 0.8 and value > series[i - 1]["normalized_interference"]
                    and value > series[i + 1]["normalized_interference"]):
                row = series[i]
                fib_n, target = min(targets, key=lambda item: abs(row["arrival_time"] - item[1]))
                difference = row["arrival_time"] - target
                row.update(is_escape_peak=1, nearest_fibonacci_index=fib_n,
                           nearest_fibonacci_time=target, fibonacci_residual=difference,
                           fibonacci_match=int(abs(difference) <= 0.25 * tau_0))
                peaks.append(row)
        return peaks

    peaks = detect(events)
    continuous = detect(samples)
    event_u = score_emergence_coordinates(peaks, tau_0)
    continuous_u = score_emergence_coordinates(continuous, tau_0)
    matches = sum(row["fibonacci_match"] for row in peaks)
    matched_targets = len({row["nearest_fibonacci_index"] for row in peaks
                           if row["fibonacci_match"]})
    continuous_matches = sum(row["fibonacci_match"] for row in continuous)
    continuous_targets = len({row["nearest_fibonacci_index"] for row in continuous
                              if row["fibonacci_match"]})
    rows = events + continuous
    for row in rows:
        row["peak_count"] = len(peaks)
        row["matched_peak_count"] = matches
        row["fibonacci_target_count"] = len(targets)
        row["peak_match_fraction"] = matches / len(peaks) if peaks else ""
        row["matched_target_count"] = matched_targets
        row["continuous_peak_count"] = len(continuous)
        row["continuous_matched_peak_count"] = continuous_matches
        row["continuous_matched_target_count"] = continuous_targets
        row["continuous_peak_match_fraction"] = (
            continuous_matches / len(continuous) if continuous else "")
        row.update({f"event_u_{key}": value for key, value in event_u.items()})
        row.update({f"continuous_u_{key}": value for key, value in continuous_u.items()})
    return rows


def emergence_runs(generations, tau_0, damping, coupling=0.0, sweep=False, max_step=0.02):
    """Run the same event/peak protocol across a fixed coupling/phase grid."""
    if sweep:
        couplings = (0.0, 0.25, 0.5, 1.0, 2.0)
        phases = (0.0, math.pi / 2, math.pi, 3 * math.pi / 2)
    else:
        couplings = (0.0, coupling) if coupling else (0.0,)
        phases = (0.0,)
    return [row for strength in couplings for phase in phases
            for row in simulate_emergence(generations, tau_0, damping, strength, phase, max_step)]


def _rk4_step(function, radius, state, step):
    """Take one classical fourth-order Runge-Kutta step."""
    k1 = function(radius, state)
    k2 = function(radius + step / 2, tuple(y + step * k / 2 for y, k in zip(state, k1)))
    k3 = function(radius + step / 2, tuple(y + step * k / 2 for y, k in zip(state, k2)))
    k4 = function(radius + step, tuple(y + step * k for y, k in zip(state, k3)))
    return tuple(y + step * (a + 2 * b + 2 * c + d) / 6
                 for y, a, b, c, d in zip(state, k1, k2, k3, k4))


def _qball_residual(profile, spacing, mass, omega, coupling, sextic, radius_max):
    """Finite-difference residual and tridiagonal Jacobian for radial f(r)."""
    count = len(profile) - 1
    step2 = spacing**2
    decay = math.sqrt(mass**2 - omega**2)
    lower, diagonal, upper = [0.0] * (count + 1), [0.0] * (count + 1), [0.0] * (count + 1)
    residual = [0.0] * (count + 1)

    def nonlinear(value):
        return (omega**2 - mass**2) * value + 2 * coupling * value**3 - 3 * sextic * value**5

    def nonlinear_derivative(value):
        return omega**2 - mass**2 + 6 * coupling * value**2 - 15 * sextic * value**4

    residual[0] = 3 * (profile[1] - profile[0]) / step2 + nonlinear(profile[0])
    diagonal[0] = -3 / step2 + nonlinear_derivative(profile[0])
    upper[0] = 3 / step2
    for index in range(1, count):
        radius = index * spacing
        value = profile[index]
        residual[index] = (
            (profile[index + 1] - 2 * value + profile[index - 1]) / step2
            + (profile[index + 1] - profile[index - 1]) / (2 * radius * spacing)
            + nonlinear(value)
        )
        lower[index] = 1 / step2 - 1 / (2 * radius * spacing)
        diagonal[index] = -2 / step2 + nonlinear_derivative(value)
        upper[index] = 1 / step2 + 1 / (2 * radius * spacing)
    residual[count] = ((profile[count] - profile[count - 1]) / spacing
                       + (decay + 1 / radius_max) * profile[count])
    lower[count] = -1 / spacing
    diagonal[count] = 1 / spacing + decay + 1 / radius_max
    return residual, lower, diagonal, upper


def _solve_tridiagonal(lower, diagonal, upper, rhs):
    """Solve a tridiagonal linear system with the Thomas algorithm."""
    diagonal, rhs = diagonal[:], rhs[:]
    for index in range(1, len(diagonal)):
        if abs(diagonal[index - 1]) < 1e-30:
            raise ArithmeticError("singular Q-ball Newton system")
        factor = lower[index] / diagonal[index - 1]
        diagonal[index] -= factor * upper[index - 1]
        rhs[index] -= factor * rhs[index - 1]
    solution = [0.0] * len(diagonal)
    if abs(diagonal[-1]) < 1e-30:
        raise ArithmeticError("singular Q-ball Newton system")
    solution[-1] = rhs[-1] / diagonal[-1]
    for index in range(len(solution) - 2, -1, -1):
        solution[index] = (rhs[index] - upper[index] * solution[index + 1]) / diagonal[index]
    return solution


def solve_qball_profile(mass=1.0, omega=0.8, coupling=1.0, sextic=0.5,
                        radius_max=30.0, points=6001):
    """Relax the flat-space radial Q-ball equation on a finite grid.

    Units use c = hbar = 1. The Robin condition approximates exponential
    decay at finite radius; this is not a gravitating solution.
    """
    parameters = (mass, omega, coupling, sextic, radius_max)
    if any(not math.isfinite(value) for value in parameters):
        raise ValueError("Q-ball parameters must be finite")
    if (mass <= 0 or omega <= 0 or omega >= mass or coupling <= 0
            or sextic <= 0 or radius_max <= 0
            or not isinstance(points, int) or isinstance(points, bool) or points < 101):
        raise ValueError("require 0 < omega < mass, positive couplings and radius, points >= 101")
    if coupling**2 >= 4 * mass**2 * sextic:
        raise ValueError("bounded Q-ball potential requires lambda^2 < 4 m^2 xi")
    discriminant = coupling**2 - 4 * sextic * (mass**2 - omega**2)
    if discriminant <= 0:
        raise ValueError("omega is outside the Q-ball existence interval")
    spacing = radius_max / (points - 1)
    decay = math.sqrt(mass**2 - omega**2)
    central = math.sqrt(coupling / (2 * sextic))
    width = 2 / decay
    radii = [index * spacing for index in range(points)]
    values = [central * math.exp(-(radius / width) ** 2 / 2) for radius in radii]
    converged = False
    for _ in range(80):
        residuals, lower, diagonal, upper = _qball_residual(
            values, spacing, mass, omega, coupling, sextic, radius_max)
        norm = max(abs(value) for value in residuals)
        if norm < 1e-8:
            converged = True
            break
        update = _solve_tridiagonal(lower, diagonal, upper, [-value for value in residuals])
        scale = 1.0
        while scale >= 1e-6:
            candidate = [value + scale * delta for value, delta in zip(values, update)]
            if all(math.isfinite(value) and value >= -1e-10 for value in candidate):
                trial = _qball_residual(candidate, spacing, mass, omega, coupling,
                                        sextic, radius_max)[0]
                if max(abs(value) for value in trial) < norm:
                    values = candidate
                    break
            scale /= 2
        else:
            raise RuntimeError("Q-ball relaxation did not find a decreasing positive step")
    if not converged:
        raise RuntimeError("Q-ball relaxation did not converge")
    central = values[0]
    residuals = _qball_residual(values, spacing, mass, omega, coupling,
                                sextic, radius_max)[0]
    residual = residuals[-1]
    return {
        "radius": radii, "profile": values, "central_amplitude": central,
        "relaxation_boundary_residual": residual,
        "relaxation_equation_residual": max(abs(value) for value in residuals),
        "mass": mass, "omega": omega,
        "lambda": coupling, "xi": sextic, "radius_max": radius_max,
        "points": points,
    }


def qball_scattering(profile, energies=(1.1, 1.5, 2.0, 3.0), box_radius=20.0):
    """Compute 1D Schrödinger reflection from a toy barrier built from f(r).

    U(x)=lambda f(|x|)^2 is a phenomenological barrier, not the complete
    linearized perturbation operator for a rotating Q-ball.
    """
    radius = profile["radius"]
    field = profile["profile"]
    mass, coupling = profile["mass"], profile["lambda"]
    step = radius[1] - radius[0]
    count = min(int(box_radius / step), len(radius) - 1)
    if count < 10:
        raise ValueError("Q-ball profile does not cover the scattering box")
    potential = [coupling * field[index] ** 2 for index in range(count + 1)]
    dx = step
    extent = count * dx
    results = []

    def derivative(x, state, wave_number):
        amplitude, slope = state
        location = min(abs(x) / dx, count)
        lower = int(location)
        upper = min(lower + 1, count)
        fraction = location - lower
        barrier = potential[lower] * (1 - fraction) + potential[upper] * fraction
        return slope, -(wave_number**2 - barrier) * amplitude

    for energy in energies:
        if not math.isfinite(energy) or energy <= mass:
            raise ValueError("scattering energies must exceed the vacuum mass threshold")
        wave_number = math.sqrt(energy**2 - mass**2)
        amplitude = complex(math.cos(wave_number * extent),
                            math.sin(wave_number * extent))
        slope = 1j * wave_number * amplitude
        state = (amplitude, slope)
        for index in range(count, 0, -1):
            x = index * dx
            state = _rk4_step(
                lambda position, current: derivative(position, current, wave_number),
                x, state, -dx,
            )
        amplitude, slope = state
        left_phase = complex(math.cos(-wave_number * extent),
                             math.sin(-wave_number * extent))
        incoming = 0.5 * (amplitude + slope / (1j * wave_number)) / left_phase
        reflected = 0.5 * (amplitude - slope / (1j * wave_number)) * left_phase
        reflection = abs(reflected / incoming) ** 2
        transmission = 1 / abs(incoming) ** 2
        results.append({
            "energy": energy, "wave_number": wave_number,
            "reflection": reflection, "transmission": transmission,
            "flux_sum": reflection + transmission,
            "barrier_peak": max(potential),
            "box_radius": extent,
            "qball_central_amplitude": profile["central_amplitude"],
            "relaxation_boundary_residual": profile["relaxation_boundary_residual"],
            "relaxation_equation_residual": profile["relaxation_equation_residual"],
        })
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("operator", "waveform", "qball", "emergence"), default="operator",
                        help="simulation mode (default: operator)")
    parser.add_argument("--steps", type=int, default=10,
                        help="operator time steps or emergence substitution generations")
    parser.add_argument("--dt-unit", type=float, default=0.1, help="arbitrary time unit per Fibonacci interval")
    parser.add_argument("--boundary", choices=("open", "periodic"), default="open",
                        help="operator boundary condition (default: open)")
    parser.add_argument("--tau-0", type=float, default=1.0,
                        help="characteristic time scale for waveform or emergence mode")
    parser.add_argument("--sigma", type=float, default=0.1, help="Gaussian pulse width for waveform mode")
    parser.add_argument("--t-max", type=float, default=10.0, help="maximum waveform time")
    parser.add_argument("--dt", type=float, default=0.1, help="waveform time step")
    parser.add_argument("--n-max", type=int, default=10, help="number of Fibonacci pulses")
    parser.add_argument("--binet-pairing", action="store_true",
                        help="include the proposed negative-index partner in periodic operator mode")
    parser.add_argument("--mass", type=float, default=1.0, help="Q-ball mass parameter")
    parser.add_argument("--omega", type=float, default=0.8, help="Q-ball frequency")
    parser.add_argument("--lambda", dest="coupling", type=float, default=1.0,
                        help="Q-ball quartic coupling")
    parser.add_argument("--xi", type=float, default=0.5, help="Q-ball sextic coupling")
    parser.add_argument("--damping", type=float, default=-0.1,
                        help="non-positive emergence radial relaxation rate (default: -0.1)")
    parser.add_argument("--emergence-step", type=float, default=0.02,
                        help="maximum dimensionless emergence integration step in [0.001,0.1]")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--nonlinear-coupling", type=float, default=0.0,
                       help="emergence cubic coupling, dimensionless in [0,4]")
    group.add_argument("--sweep", action="store_true",
                       help="run the fixed emergence coupling and initial-phase grid")
    parser.add_argument("--csv", metavar="PATH", help="write the output table to PATH instead of stdout")
    args = parser.parse_args()

    try:
        if args.binet_pairing and (args.mode != "operator" or args.boundary != "periodic"):
            raise ValueError("--binet-pairing requires --mode operator --boundary periodic")
        if args.mode == "qball":
            profile = solve_qball_profile(args.mass, args.omega, args.coupling, args.xi)
            rows = qball_scattering(profile)
        elif args.mode == "emergence":
            rows = emergence_runs(args.steps, args.tau_0, args.damping,
                                  args.nonlinear_coupling, args.sweep, args.emergence_step)
        elif args.mode == "waveform":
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
            operator = simulate_periodic if args.boundary == "periodic" else simulate
            rows, _ = operator(args.steps, args.dt_unit)
            if args.binet_pairing:
                rows = add_binet_pairing(rows, args.dt_unit)
    except ValueError as error:
        parser.error(str(error))

    default_path = {"qball": "results/qball_scattering.csv",
                    "emergence": "results/emergence_results.csv"}.get(args.mode)
    path = args.csv or default_path
    if path:
        from pathlib import Path
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    output = open(path, "w", newline="", encoding="utf-8") if path else nullcontext(sys.stdout)
    with output as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

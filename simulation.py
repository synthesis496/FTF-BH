#!/usr/bin/env python3
"""Toy simulation of a two-component state on Fibonacci-spaced time steps."""

import argparse
import cmath
import csv
from functools import lru_cache
import math
import random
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


def fibonacci_word(generation):
    """Return W_n from W_0=A and A->AB, B->A."""
    if (not isinstance(generation, int) or isinstance(generation, bool)
            or not 0 <= generation <= 12):
        raise ValueError("scattering generation must be an integer between 0 and 12")
    word = "A"
    for _ in range(generation):
        word = "".join("AB" if letter == "A" else "A" for letter in word)
    return word


def scattering_layouts(generation, a_A, a_B, tau_kerr, x_c, seed=496, shuffles=3):
    """Build Fibonacci, matched periodic, and seeded shuffled gap arrays."""
    for name, value in (("a_A", a_A), ("a_B", a_B),
                        ("tau_kerr", tau_kerr), ("x_c", x_c)):
        if not math.isfinite(value):
            raise ValueError("{} must be finite".format(name))
    if a_A <= 0 or a_B <= 0 or tau_kerr <= 0:
        raise ValueError("gap scales and tau_kerr must be positive")
    if not isinstance(shuffles, int) or isinstance(shuffles, bool) or shuffles < 0:
        raise ValueError("shuffles must be a non-negative integer")
    word = fibonacci_word(generation)
    fib_gaps = [a_A if letter == "A" else a_B for letter in word]
    counts = {gap: fib_gaps.count(gap) for gap in set(fib_gaps)}
    unique_permutations = math.factorial(len(fib_gaps))
    for count in counts.values():
        unique_permutations //= math.factorial(count)
    if shuffles > unique_permutations:
        raise ValueError("shuffles exceeds the number of distinct gap permutations")
    periodic_word = "".join("AB"[index % 2] for index in range(len(word)))
    periodic_gaps = [a_A if letter == "A" else a_B for letter in periodic_word]
    fib_length = math.fsum(fib_gaps) * tau_kerr
    periodic_scale = math.fsum(fib_gaps) / math.fsum(periodic_gaps)
    periodic_gaps = [gap * periodic_scale for gap in periodic_gaps]
    layouts = [
        ("fibonacci", word, fib_gaps),
        ("periodic", periodic_word, periodic_gaps),
    ]
    seen = {word}
    rng = random.Random(seed)
    while len(seen) <= shuffles:
        shuffled_word = list(word)
        rng.shuffle(shuffled_word)
        shuffled_word = "".join(shuffled_word)
        if shuffled_word not in seen:
            seen.add(shuffled_word)
            index = len(seen) - 2
            shuffled_gaps = [a_A if letter == "A" else a_B for letter in shuffled_word]
            layouts.append(("shuffled_{}".format(index), shuffled_word, shuffled_gaps))

    result = []
    for name, letters, gaps in layouts:
        positions = [x_c]
        for gap in gaps:
            positions.append(positions[-1] + gap * tau_kerr)
        positions[-1] = x_c + fib_length
        result.append({
            "name": name,
            "letters": letters,
            "gaps": gaps,
            "positions": positions,
            "barrier_count": len(positions),
            "optical_length": fib_length,
            "target_optical_length": fib_length,
        })
    return result


def schwarzschild_scalar_potential(r_star, mass=1.0, l_ang=1):
    """Evaluate the standard massless scalar Schwarzschild potential."""
    if not isinstance(l_ang, int) or isinstance(l_ang, bool) or l_ang < 0:
        raise ValueError("l_ang must be a non-negative integer")
    radius = schwarzschild_r_from_tortoise(r_star, mass)
    return (1 - 2 * mass / radius) * (
        l_ang * (l_ang + 1) / (radius * radius) + 2 * mass / radius ** 3
    )


@lru_cache(maxsize=262144)
def schwarzschild_r_from_tortoise(r_star, mass):
    """Invert r*=r+2M log(r/(2M)-1) by bracketed bisection."""
    if not math.isfinite(r_star) or not math.isfinite(mass) or mass <= 0:
        raise ValueError("r_star must be finite and mass must be finite and positive")
    horizon = 2 * mass

    def tortoise(radius):
        return radius + 2 * mass * math.log(radius / horizon - 1)

    low = math.nextafter(horizon, math.inf)
    high = max(horizon + mass, r_star + 2 * mass)
    while tortoise(high) < r_star:
        high = horizon + 2 * (high - horizon)
    for _ in range(64):
        middle = (low + high) / 2
        if tortoise(middle) < r_star:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def scattering_potential(r_stars, mass=1.0, chi=0.5, l_ang=1,
                         a_A=1.0, a_B=PHI, l_b=0.5, x_c=5.0,
                         generation=4, coupling=1.0, positions=None):
    """Evaluate the scalar Schwarzschild potential plus smooth barriers."""
    for name, value in (("mass", mass), ("chi", chi), ("a_A", a_A),
                        ("a_B", a_B), ("l_b", l_b), ("x_c", x_c),
                        ("coupling", coupling)):
        if not math.isfinite(value):
            raise ValueError("{} must be finite".format(name))
    if mass <= 0 or not 0 <= chi < 1:
        raise ValueError("mass must be positive and chi must be in [0,1)")
    if (a_A <= 0 or a_B <= 0 or l_b <= 0 or
            l_b >= min(a_A, a_B) * mass * (1 + math.sqrt(1 - chi * chi))):
        raise ValueError("a_A, a_B, l_b must be positive and l_b below both Kerr-scaled gaps")
    if not isinstance(l_ang, int) or isinstance(l_ang, bool) or l_ang < 0:
        raise ValueError("l_ang must be a non-negative integer")
    if coupling < 0:
        raise ValueError("coupling must be non-negative")
    if positions is None:
        layout = scattering_layouts(
            generation, a_A, a_B, mass * (1 + math.sqrt(1 - chi * chi)), x_c,
            shuffles=0,
        )[0]
        positions = layout["positions"]

    width = l_b
    potential = []
    for r_star in r_stars:
        base = schwarzschild_scalar_potential(r_star, mass, l_ang)
        if coupling == 0:
            potential.append(base)
            continue
        barrier_sum = 0.0
        for center in positions:
            z = (r_star - center) / width
            if abs(z) < 0.5:
                barrier_sum += math.exp(1 - 1 / (1 - 4 * z * z))
        potential.append(base + coupling * barrier_sum / (width * width))
    return potential


def discrete_wave_energy(previous, current, potential, dx, dt):
    """Leapfrog invariant for Dirichlet boundaries and a static potential."""
    if not (len(previous) == len(current) == len(potential)) or len(current) < 3:
        raise ValueError("wave states and potential must have equal length >= 3")
    kinetic = 0.0
    bilinear = 0.0
    for index in range(1, len(current) - 1):
        velocity = (current[index] - previous[index]) / dt
        kinetic += velocity * velocity
        bilinear += potential[index] * current[index] * previous[index]
    for index in range(len(current) - 1):
        gradient_new = (current[index + 1] - current[index]) / dx
        gradient_old = (previous[index + 1] - previous[index]) / dx
        bilinear += gradient_new * gradient_old
    return 0.5 * dx * (kinetic + bilinear)


def closed_wave_energy_check(points=101, steps=200, dx=0.2, dt=0.08):
    """Measure the conserved discrete leapfrog energy with fixed endpoints."""
    if points < 3 or steps < 1 or dx <= 0 or dt <= 0 or dt > 0.5 * dx:
        raise ValueError("invalid closed-boundary energy-check grid or CFL step")
    x = [(index - (points - 1) / 2) * dx for index in range(points)]
    potential = [0.3] * points
    current = [math.exp(-(value / 1.5) ** 2) for value in x]
    current[0] = current[-1] = 0.0
    velocity = [0.0] * points
    acceleration = [0.0] * points
    for index in range(1, points - 1):
        acceleration[index] = (
            current[index + 1] - 2 * current[index] + current[index - 1]
        ) / dx ** 2 - potential[index] * current[index]
    following = [
        current[index] + dt * velocity[index] + 0.5 * dt * dt * acceleration[index]
        for index in range(points)
    ]
    energy = discrete_wave_energy(current, following, potential, dx, dt)
    initial_energy = energy
    for _ in range(steps - 1):
        next_state = [0.0] * points
        for index in range(1, points - 1):
            next_state[index] = (
                2 * following[index] - current[index]
                + (dt / dx) ** 2
                * (following[index + 1] - 2 * following[index] + following[index - 1])
                - dt * dt * potential[index] * following[index]
            )
        energy = discrete_wave_energy(following, next_state, potential, dx, dt)
        current, following = following, next_state
    return {
        "initial_energy": initial_energy,
        "final_energy": energy,
        "relative_drift": abs(energy - initial_energy) / max(abs(initial_energy), 1e-300),
    }


def _wave_laplacian(values, index, dx):
    if 2 <= index < len(values) - 2:
        return (
            -values[index + 2] + 16 * values[index + 1] - 30 * values[index]
            + 16 * values[index - 1] - values[index - 2]
        ) / (12 * dx * dx)
    return (values[index + 1] - 2 * values[index] + values[index - 1]) / (dx * dx)


def _wave_gradient(values, index, dx):
    if 2 <= index < len(values) - 2:
        return (
            values[index - 2] - 8 * values[index - 1]
            + 8 * values[index + 1] - values[index + 2]
        ) / (12 * dx)
    return (values[index + 1] - values[index - 1]) / (2 * dx)


def _scattering_flux_trace(potential, x_min, dx, dt, duration, packet_center,
                           packet_width, observation_x):
    """Evolve one open-boundary packet and sample right-going flux."""
    count = len(potential)
    x = [x_min + index * dx for index in range(count)]
    initial = [math.exp(-((value - packet_center) / packet_width) ** 2) for value in x]
    gradient = [0.0] * count
    acceleration = [0.0] * count
    for index in range(1, count - 1):
        gradient[index] = _wave_gradient(initial, index, dx)
        acceleration[index] = _wave_laplacian(initial, index, dx) - potential[index] * initial[index]
    previous = [
        initial[index] + dt * gradient[index] + 0.5 * dt * dt * acceleration[index]
        for index in range(count)
    ]
    ratio = (dt - dx) / (dt + dx)
    previous[0] = initial[1] + ratio * (previous[1] - initial[0])
    previous[-1] = initial[-2] + ratio * (previous[-2] - initial[-1])
    current = initial
    observer_position = (observation_x - x_min) / dx
    observer_left = min(count - 3, max(1, math.floor(observer_position)))
    observer_fraction = observer_position - observer_left
    flux = []
    times = []
    iterations = math.floor(duration / dt)
    for step in range(1, iterations + 1):
        following = [0.0] * count
        for index in range(1, count - 1):
            following[index] = (
                2 * current[index] - previous[index]
                + dt * dt * _wave_laplacian(current, index, dx)
                - dt * dt * potential[index] * current[index]
            )
        following[0] = current[1] + ratio * (following[1] - current[0])
        following[-1] = current[-2] + ratio * (following[-2] - current[-1])
        time_derivative_left = (
            following[observer_left] - previous[observer_left]
        ) / (2 * dt)
        time_derivative_right = (
            following[observer_left + 1] - previous[observer_left + 1]
        ) / (2 * dt)
        time_derivative = (
            (1 - observer_fraction) * time_derivative_left
            + observer_fraction * time_derivative_right
        )
        space_derivative_left = _wave_gradient(current, observer_left, dx)
        space_derivative_right = _wave_gradient(current, observer_left + 1, dx)
        space_derivative = (
            (1 - observer_fraction) * space_derivative_left
            + observer_fraction * space_derivative_right
        )
        right_flux = max(0.0, -time_derivative * space_derivative)
        times.append(step * dt)
        flux.append(right_flux)
        previous, current = current, following
    return times, flux


def _smooth_flux_envelope(times, flux, smoothing_width):
    """Zero-phase smooth squared flux with a fixed physical Gaussian width.

    Squaring forms a nonnegative energy-flux proxy; the Gaussian removes
    carrier-scale oscillations. Its width is half the incoming packet width
    and stays fixed across all grid levels and barrier orderings.
    """
    if (len(times) != len(flux) or not math.isfinite(smoothing_width)
            or smoothing_width <= 0):
        raise ValueError("times and flux must match and smoothing_width must be positive")
    if len(times) < 2:
        return [max(0.0, value) ** 2 for value in flux]
    dt = times[1] - times[0]
    radius = max(1, math.ceil(4 * smoothing_width / dt))
    kernel = [math.exp(-0.5 * (offset * dt / smoothing_width) ** 2)
              for offset in range(-radius, radius + 1)]
    squared_flux = [max(0.0, value) ** 2 for value in flux]
    envelope = []
    for index in range(len(flux)):
        weighted = weight_sum = 0.0
        for source in range(max(0, index - radius), min(len(flux), index + radius + 1)):
            weight = kernel[source - index + radius]
            weighted += weight * squared_flux[source]
            weight_sum += weight
        envelope.append(weighted / weight_sum)
    return envelope


def _flux_peaks(times, flux, smoothing_width):
    """Pick arrivals from the positive smoothed squared-flux envelope."""
    if not flux:
        return []
    envelope = _smooth_flux_envelope(times, flux, smoothing_width)
    threshold = max(envelope) * 0.02
    dt = times[1] - times[0] if len(times) > 1 else 0.0
    peaks = []
    for index in range(1, len(envelope) - 1):
        if (envelope[index] < threshold or envelope[index] <= envelope[index - 1]
                or envelope[index] < envelope[index + 1]):
            continue
        curvature = envelope[index - 1] - 2 * envelope[index] + envelope[index + 1]
        offset = (0.5 * (envelope[index - 1] - envelope[index + 1]) / curvature
                  if curvature < 0 else 0.0)
        peaks.append(times[index] + max(-1.0, min(1.0, offset)) * dt)
    return peaks


def _spacing_values(peak_times):
    return [later - earlier for earlier, later in zip(peak_times, peak_times[1:])]


def _spacing_ratios(spacings):
    return [later / earlier for earlier, later in zip(spacings, spacings[1:])
            if earlier > 0]


def _normalized_sequence_distance(first, second):
    """Symmetric normalized L2 distance, zero-padding unequal sequences."""
    if not first and not second:
        return ""
    count = max(len(first), len(second))
    scale = max(
        math.sqrt(sum(value * value for value in first) / len(first)) if first else 0.0,
        math.sqrt(sum(value * value for value in second) / len(second)) if second else 0.0,
    )
    if scale == 0:
        return 0.0
    squared = sum(
        ((first[index] if index < len(first) else 0.0)
         - (second[index] if index < len(second) else 0.0)) ** 2
        for index in range(count)
    )
    return math.sqrt(squared / count) / scale


def _ratio_phi_rmse(ratios):
    return math.sqrt(sum((ratio - PHI) ** 2 for ratio in ratios) / len(ratios)) if ratios else ""


def _peak_set_convergence(resolutions):
    if len(resolutions) != 3:
        raise ValueError("scattering convergence requires exactly three resolutions")
    fine, finest = resolutions[1], resolutions[2]
    if fine["peak_count"] != finest["peak_count"] or not fine["peak_count"]:
        max_shift = ""
    else:
        max_shift = max(abs(fine["peak_times"][index] - finest["peak_times"][index])
                        for index in range(fine["peak_count"]))
    tolerance = 2 * finest["dt"]
    converged = max_shift != "" and max_shift <= tolerance
    return max_shift, tolerance, converged


def _scattering_verdict(reports, comparisons):
    if not reports or any(not report["peak_set_converged"] for report in reports):
        return "UNCONVERGED"
    if comparisons and all(
            comparison["normalized_sequence_distance"] != ""
            and comparison["normalized_sequence_distance"] >
            comparison["numerical_sequence_tolerance"] + 1e-12
            for comparison in comparisons):
        return "SEPARATED_IN_TESTED_PARAMETER_RANGE"
    return "FALSIFIED_IN_TESTED_PARAMETER_RANGE"


def scattering_runs(mass=1.0, chi=0.5, l_ang=1, a_A=1.0, a_B=PHI,
                    l_b=0.5, x_c=5.0, generation=4, coupling=1.0,
                    dx=0.15, duration=42.0, packet_width=2.0,
                    seed=496, shuffles=3):
    """Run matched finite-difference Fibonacci and control scattering tests."""
    values = (mass, chi, a_A, a_B, l_b, x_c, coupling, dx, duration, packet_width)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("scattering parameters must be finite")
    if mass <= 0 or not 0 <= chi < 1:
        raise ValueError("mass must be positive and chi must be in [0,1)")
    if coupling < 0 or a_A <= 0 or a_B <= 0:
        raise ValueError("coupling must be non-negative and gap scales positive")
    if not isinstance(l_ang, int) or isinstance(l_ang, bool) or l_ang < 0:
        raise ValueError("l_ang must be a non-negative integer")
    tau_kerr = mass * (1 + math.sqrt(1 - chi * chi))
    if l_b <= 0 or l_b >= min(a_A, a_B) * tau_kerr:
        raise ValueError("l_b must be positive and below both Kerr-scaled gaps")
    if dx > l_b / 3:
        raise ValueError("scatter-dx/4 must resolve l_b with at least 12 grid points")
    if dx <= 0 or duration <= 0 or packet_width <= 0:
        raise ValueError("dx, duration, and packet width must be positive")
    if not isinstance(shuffles, int) or isinstance(shuffles, bool) or not 1 <= shuffles <= 20:
        raise ValueError("shuffles must be an integer between 1 and 20")
    layouts = scattering_layouts(generation, a_A, a_B, tau_kerr, x_c, seed, shuffles)
    max_position = max(layout["positions"][-1] for layout in layouts)
    packet_center = max_position + 8 * packet_width
    observation_x = max_position + 2 * l_b
    x_min = min(-20 * mass, x_c - 20 * mass) - duration - 5 * mass
    x_max = packet_center + duration + 5 * mass
    energy_check = closed_wave_energy_check(dx=dx / 4, dt=0.2 * dx / 4)
    reports = []
    for layout in layouts:
        resolutions = []
        for spacing in (dx, dx / 2, dx / 4):
            count = math.ceil((x_max - x_min) / spacing) + 1
            grid = [x_min + index * spacing for index in range(count)]
            potential = scattering_potential(
                grid, mass, chi, l_ang, a_A, a_B, l_b, x_c,
                generation, coupling, layout["positions"],
            )
            dt = min(0.45 * spacing,
                     1.8 / math.sqrt(16 / (3 * spacing ** 2) + max(potential)))
            times, flux = _scattering_flux_trace(
                potential, x_min, spacing, dt, duration,
                packet_center, packet_width, observation_x,
            )
            smoothing_width = 0.5 * packet_width
            peaks = _flux_peaks(times, flux, smoothing_width)
            spacings = _spacing_values(peaks)
            ratios = _spacing_ratios(spacings)
            resolutions.append({
                "dx": spacing,
                "dt": dt,
                "peak_times": peaks,
                "spacings": spacings,
                "ratios": ratios,
                "ratio_phi_rmse": _ratio_phi_rmse(ratios),
                "peak_count": len(peaks),
                "smoothing_width": smoothing_width,
            })
        coarse, fine, finest = resolutions
        max_peak_shift, peak_time_tolerance, peak_set_converged = (
            _peak_set_convergence(resolutions))
        reports.append({
            "arrangement": layout["name"],
            "word": layout["letters"],
            "barrier_count": layout["barrier_count"],
            "optical_length": layout["optical_length"],
            "resolutions": resolutions,
            "peak_counts": [resolution["peak_count"] for resolution in resolutions],
            "max_fine_peak_time_shift": max_peak_shift,
            "fine_peak_time_tolerance": peak_time_tolerance,
            "peak_set_converged": peak_set_converged,
            "fine_to_finest_spacing_distance": _normalized_sequence_distance(
                fine["spacings"], finest["spacings"]),
        })

    fib = next(report for report in reports if report["arrangement"] == "fibonacci")
    fib_spacings = fib["resolutions"][2]["spacings"]
    fib_refinement_distance = fib["fine_to_finest_spacing_distance"]
    comparisons = []
    for report in reports:
        if report["arrangement"] == "fibonacci":
            continue
        control_spacings = report["resolutions"][2]["spacings"]
        distance = _normalized_sequence_distance(fib_spacings, control_spacings)
        refinement_distance = report["fine_to_finest_spacing_distance"]
        tolerance = max(
            (value for value in (fib_refinement_distance, refinement_distance)
             if value != ""),
            default=0.0,
        )
        comparisons.append({
            "control": report["arrangement"],
            "normalized_sequence_distance": distance,
            "numerical_sequence_tolerance": tolerance,
            "distinguishable": distance != "" and distance > tolerance + 1e-12,
        })
    verdict = _scattering_verdict(reports, comparisons)
    return {
        "reports": reports,
        "comparisons": comparisons,
        "verdict": verdict,
        "energy_check": energy_check,
        "parameters": {
            "mass": mass, "chi": chi, "l_ang": l_ang, "a_A": a_A, "a_B": a_B,
            "l_b": l_b, "x_c": x_c, "generation": generation, "coupling": coupling,
            "dx": dx, "duration": duration, "packet_width": packet_width,
            "seed": seed, "shuffles": shuffles,
        },
    }


SCATTERING_SWEEP_COUPLINGS = (0.25, 1.0)
SCATTERING_SWEEP_WIDTHS = (0.6, 0.9)


def scattering_parameter_sweep(dx=0.15, duration=42.0, packet_width=2.0,
                                shuffles=3, seed=496, **parameters):
    """Run every point in the predeclared Cartesian coupling/width grid."""
    results = []
    mass = parameters.get("mass", 1.0)
    for coupling in SCATTERING_SWEEP_COUPLINGS:
        for width_scale in SCATTERING_SWEEP_WIDTHS:
            width = width_scale * mass
            result = scattering_runs(
                dx=min(dx, width / 3), duration=duration, packet_width=packet_width,
                shuffles=shuffles, seed=seed, coupling=coupling, l_b=width,
                **parameters
            )
            result["sweep_point"] = {"coupling": coupling, "l_b": width}
            results.append(result)
    return results


def scattering_rows(result, sweep_point=None):
    """Flatten scattering results to honest CSV summary records."""
    sweep_point = sweep_point or {}
    coupling = sweep_point.get("coupling", result["parameters"]["coupling"])
    width = sweep_point.get("l_b", result["parameters"]["l_b"])
    rows = []
    for report in result["reports"]:
        finest = report["resolutions"][2]
        rows.append({
            "record_type": "run",
            "arrangement": report["arrangement"],
            "word": report["word"],
            "lambda": coupling,
            "l_b": width,
            "dx_levels": ";".join("{:.9g}".format(resolution["dx"])
                                  for resolution in report["resolutions"]),
            "dt_levels": ";".join("{:.9g}".format(resolution["dt"])
                                  for resolution in report["resolutions"]),
            "peak_counts_dx_dx2_dx4": ";".join(str(value) for value in report["peak_counts"]),
            "peak_times_dx4": ";".join("{:.9g}".format(value)
                                       for value in finest["peak_times"]),
            "spacing_sequence_dx4": ";".join("{:.9g}".format(value)
                                             for value in finest["spacings"]),
            "spacing_ratios_dx4": ";".join("{:.9g}".format(value)
                                           for value in finest["ratios"]),
            "ratio_phi_rmse_dx4": finest["ratio_phi_rmse"],
            "smoothing_width": finest["smoothing_width"],
            "barrier_count": report["barrier_count"],
            "optical_length": report["optical_length"],
            "max_fine_peak_time_shift": report["max_fine_peak_time_shift"],
            "fine_peak_time_tolerance": report["fine_peak_time_tolerance"],
            "fine_to_finest_spacing_distance": report["fine_to_finest_spacing_distance"],
            "peak_set_converged": report["peak_set_converged"],
            "energy_check_relative_drift": result["energy_check"]["relative_drift"],
            "verdict": result["verdict"],
        })
    for comparison in result["comparisons"]:
        rows.append({
            "record_type": "comparison",
            "arrangement": comparison["control"],
            "lambda": coupling,
            "l_b": width,
            "normalized_sequence_distance": comparison["normalized_sequence_distance"],
            "numerical_sequence_tolerance": comparison["numerical_sequence_tolerance"],
            "distinguishable": comparison["distinguishable"],
            "energy_check_relative_drift": result["energy_check"]["relative_drift"],
            "verdict": result["verdict"],
        })
    return rows


def _cell_scattering(value, dx, omega):
    """Scattering amplitudes of one constant-potential cell in free space."""
    q = cmath.sqrt(complex(omega * omega - value, 0.0))
    if abs(q) < 1e-14:
        cosine, sine_over_q = 1 + 0j, complex(dx)
        q_sine = 0j
    else:
        cosine = cmath.cos(q * dx)
        sine_over_q = cmath.sin(q * dx) / q
        q_sine = q * cmath.sin(q * dx)
    matrix = ((cosine, sine_over_q), (-q_sine, cosine))
    forward = (matrix[0][0] + 1j * omega * matrix[0][1],
               matrix[1][0] + 1j * omega * matrix[1][1])
    backward = (matrix[0][0] - 1j * omega * matrix[0][1],
                matrix[1][0] - 1j * omega * matrix[1][1])
    denominator = backward[1] - 1j * omega * backward[0]
    if abs(denominator) < 1e-300:
        raise ArithmeticError("cell transfer denominator underflowed")
    reflection = (1j * omega * forward[0] - forward[1]) / denominator
    transmission = forward[0] + reflection * backward[0]
    return reflection, reflection, transmission, transmission


def transfer_transmission(potential, dx, omega):
    """Return transmission, reflection probabilities, and unitarity residual."""
    if (not math.isfinite(dx) or dx <= 0 or not math.isfinite(omega)
            or omega <= 0 or any(not math.isfinite(value) or value < 0
                                 for value in potential)):
        raise ValueError("dx and omega must be positive; potential must be finite and nonnegative")
    scattering = (0j, 0j, 1 + 0j, 1 + 0j)
    for value in potential:
        cell = _cell_scattering(value, dx, omega)
        r_left, r_right, t_lr, t_rl = scattering
        cell_r_left, cell_r_right, cell_t_lr, cell_t_rl = cell
        denominator = 1 - r_right * cell_r_left
        if abs(denominator) < 1e-300:
            raise ArithmeticError("scattering-matrix composition denominator underflowed")
        scattering = (
            r_left + t_rl * cell_r_left * t_lr / denominator,
            cell_r_right + cell_t_lr * r_right * cell_t_rl / denominator,
            cell_t_lr * t_lr / denominator,
            t_rl * cell_t_rl / denominator,
        )
    reflection, _, transmission, _ = scattering
    transmission_probability = abs(transmission) ** 2
    reflection_probability = abs(reflection) ** 2
    return {
        "transmission_probability": transmission_probability,
        "reflection_probability": reflection_probability,
        "unitarity_residual": abs(transmission_probability + reflection_probability - 1),
    }


def _constant_potential_transfer_matrix(value, dx, omega):
    """Exact real unimodular transfer matrix for one constant-potential cell."""
    wave_number_squared = omega * omega - value
    if wave_number_squared > 0:
        wave_number = math.sqrt(wave_number_squared)
        cosine = math.cos(wave_number * dx)
        sine_over_wave_number = math.sin(wave_number * dx) / wave_number
        negative_wave_sine = -wave_number * math.sin(wave_number * dx)
    elif wave_number_squared < 0:
        decay_rate = math.sqrt(-wave_number_squared)
        cosine = math.cosh(decay_rate * dx)
        sine_over_wave_number = math.sinh(decay_rate * dx) / decay_rate
        negative_wave_sine = decay_rate * math.sinh(decay_rate * dx)
    else:
        cosine = 1.0
        sine_over_wave_number = dx
        negative_wave_sine = 0.0
    return ((cosine, sine_over_wave_number),
            (negative_wave_sine, cosine))


def _scattering_from_transfer_matrix(matrix, omega):
    def left_incidence(current):
        a, b = current[0]
        c, d = current[1]
        forward = (a + 1j * omega * b, c + 1j * omega * d)
        backward = (a - 1j * omega * b, c - 1j * omega * d)
        denominator = backward[1] - 1j * omega * backward[0]
        if abs(denominator) < 1e-300:
            raise ArithmeticError("transfer-matrix scattering denominator underflowed")
        reflection = (1j * omega * forward[0] - forward[1]) / denominator
        transmission = forward[0] + reflection * backward[0]
        return reflection, transmission

    # The reflected potential has transfer matrix J M^-1 J.
    # For det(M)=1 this is [[D,B],[C,A]].
    reflected_matrix = (
        (matrix[1][1], matrix[0][1]),
        (matrix[1][0], matrix[0][0]),
    )
    reflection_left, transmission = left_incidence(matrix)
    reflection_right, _ = left_incidence(reflected_matrix)
    return reflection_left, reflection_right, transmission, transmission


def transfer_matrix_transmission(potential, dx, omega):
    """Multiply each exact real cell pair, then stably compose cell scattering data."""
    if (not math.isfinite(dx) or dx <= 0 or not math.isfinite(omega)
            or omega <= 0 or any(not math.isfinite(value) or value < 0
                                 for value in potential)):
        raise ValueError("dx and omega must be positive; potential must be finite and nonnegative")
    if len(potential) % 2:
        raise ValueError("transfer-matrix subcell potential must contain cell pairs")

    scattering = (0j, 0j, 1 + 0j, 1 + 0j)
    for index in range(0, len(potential), 2):
        first = _constant_potential_transfer_matrix(potential[index], dx, omega)
        second = _constant_potential_transfer_matrix(potential[index + 1], dx, omega)
        # State vectors propagate rightward, so the second subcell multiplies first.
        cell_matrix = (
            (second[0][0] * first[0][0] + second[0][1] * first[1][0],
             second[0][0] * first[0][1] + second[0][1] * first[1][1]),
            (second[1][0] * first[0][0] + second[1][1] * first[1][0],
             second[1][0] * first[0][1] + second[1][1] * first[1][1]),
        )
        cell = _scattering_from_transfer_matrix(cell_matrix, omega)
        r_left, r_right, t_lr, t_rl = scattering
        cell_r_left, cell_r_right, cell_t_lr, cell_t_rl = cell
        composition_denominator = 1 - r_right * cell_r_left
        if abs(composition_denominator) < 1e-300:
            raise ArithmeticError("scattering-matrix composition denominator underflowed")
        scattering = (
            r_left + t_rl * cell_r_left * t_lr / composition_denominator,
            cell_r_right + cell_t_lr * r_right * cell_t_rl / composition_denominator,
            cell_t_lr * t_lr / composition_denominator,
            t_rl * cell_t_rl / composition_denominator,
        )
    reflection, _, transmission, _ = scattering
    transmission_probability = abs(transmission) ** 2
    reflection_probability = abs(reflection) ** 2
    return {
        "transmission_probability": transmission_probability,
        "reflection_probability": reflection_probability,
        "unitarity_residual": abs(transmission_probability + reflection_probability - 1),
    }


def _spectrum_barrier_values(positions, x_values, width, coupling):
    values = []
    for x in x_values:
        total = 0.0
        for center in positions:
            z = (x - center) / width
            if abs(z) < 0.5:
                total += math.exp(1 - 1 / (1 - 4 * z * z))
        values.append(coupling * total / (width * width))
    return values


def _spectrum_gauss_subcell_potentials(positions, cell_midpoints, dx, width, coupling):
    """Sample each smooth barrier with 2-point Gauss-Legendre nodes per cell."""
    offset = dx / (2 * math.sqrt(3.0))
    sample_points = [
        point
        for midpoint in cell_midpoints
        for point in (midpoint - offset, midpoint + offset)
    ]
    return _spectrum_barrier_values(positions, sample_points, width, coupling)


def _spectrum_layouts(generation, a_A, a_B, tau_kerr, x_c, seed_start, shuffles):
    """Build controls with distinct gap permutations modulo left-right reversal."""
    layouts = scattering_layouts(
        generation, a_A, a_B, tau_kerr, x_c, seed_start, shuffles=0)
    fib_word = layouts[0]["letters"]
    seen_gap_sequences = {min(fib_word, fib_word[::-1])}
    accepted = 0
    seed_candidate = seed_start
    attempts = 0
    max_seed_attempts = max(1000, shuffles * 100)
    while accepted < shuffles and attempts < max_seed_attempts:
        sequence = list(fib_word)
        random.Random(seed_candidate).shuffle(sequence)
        sequence = "".join(sequence)
        key = min(sequence, sequence[::-1])
        if key not in seen_gap_sequences:
            seen_gap_sequences.add(key)
            gaps = [a_A if letter == "A" else a_B for letter in sequence]
            positions = [x_c]
            for gap in gaps:
                positions.append(positions[-1] + gap * tau_kerr)
            positions[-1] = x_c + layouts[0]["optical_length"]
            candidate = {
                "name": "shuffled_seed_{}".format(seed_candidate),
                "letters": sequence,
                "gaps": gaps,
                "positions": positions,
                "barrier_count": len(positions),
                "optical_length": layouts[0]["optical_length"],
                "target_optical_length": layouts[0]["optical_length"],
                "seed": seed_candidate,
            }
            layouts.append(candidate)
            accepted += 1
        seed_candidate += 1
        attempts += 1
    if accepted != shuffles:
        raise ValueError(
            "could not generate {} distinct shuffled controls in {} seed attempts"
            .format(shuffles, max_seed_attempts)
        )
    return layouts


def _mirror_symmetrize_layout(layout, x_c):
    positions = sorted(set(layout["positions"] +
                           [2 * x_c - position for position in layout["positions"]]))
    return dict(layout, name=layout["name"] + "_mirror",
                positions=positions, barrier_count=len(positions),
                optical_length=positions[-1] - positions[0])


def _mirror_commutator_residual(potential):
    """For the symmetric nearest-neighbor closed-grid operator, [L,M] is diagonal."""
    return max((abs(potential[index] - potential[-1 - index])
                for index in range(len(potential))), default=0.0)


def _smallest_dirichlet_eigenvalue(potential, dx):
    """Find the lowest eigenvalue of the symmetric tridiagonal L_h by Sturm bisection."""
    if len(potential) < 2 or dx <= 0 or any(value < 0 for value in potential):
        raise ValueError("eigenvalue diagnostic requires nonnegative V and positive dx")
    diagonal = [2 / (dx * dx) + value for value in potential[1:-1]]
    if not diagonal:
        raise ValueError("closed grid must have at least one interior point")
    off_diagonal = -1 / (dx * dx)

    def count_below(value):
        pivot = diagonal[0] - value
        count = int(pivot < 0)
        for entry in diagonal[1:]:
            if abs(pivot) < 1e-30:
                pivot = -1e-30
            pivot = entry - value - off_diagonal * off_diagonal / pivot
            count += int(pivot < 0)
        return count

    low = 0.0
    high = max(diagonal) + 2 * abs(off_diagonal)
    for _ in range(80):
        middle = (low + high) / 2
        if count_below(middle) >= 1:
            high = middle
        else:
            low = middle
    return (low + high) / 2


def _log_transmission(probability):
    return math.log10(max(probability, 1e-300))


def _normalized_curve_distance(first, second):
    if len(first) != len(second) or not first:
        return ""
    scale = max(
        math.sqrt(math.fsum(value * value for value in first) / len(first)),
        math.sqrt(math.fsum(value * value for value in second) / len(second)),
    )
    if scale == 0:
        return 0.0
    return math.sqrt(math.fsum((a - b) ** 2 for a, b in zip(first, second)) / len(first)) / scale


def _spectrum_verdict(reports, comparisons, convergence_tolerance):
    if (not reports or
            any(report["refinement_max_log10_difference"] > convergence_tolerance
                for report in reports)):
        return "UNCONVERGED"
    if comparisons and all(
            comparison["normalized_log_curve_distance"] >
            comparison["numerical_distance_tolerance"] + 1e-12
            for comparison in comparisons):
        return "SEPARATED_IN_TESTED_PARAMETER_RANGE"
    return "FALSIFIED_IN_TESTED_PARAMETER_RANGE"


SPECTRUM_FREQUENCY_SCALES = tuple(0.2 + 0.1 * index for index in range(39))
SPECTRUM_GAP_THRESHOLDS = (0.1, 0.01)
SPECTRUM_CONVERGENCE_TOLERANCE = 0.05


def spectrum_runs(mass=1.0, chi=0.5, a_A=1.0, a_B=PHI, l_b=0.5,
                  x_c=5.0, generation=4, coupling=1.0, dx=0.1,
                  seed=496, shuffles=3, shuffle_seed_start=None):
    """Compare transfer-matrix spectra at dx and dx/2 for matched layouts."""
    values = (mass, chi, a_A, a_B, l_b, x_c, coupling, dx)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("spectrum parameters must be finite")
    if mass <= 0 or not 0 <= chi < 1 or coupling < 0:
        raise ValueError("mass must be positive, chi in [0,1), and lambda nonnegative")
    tau_kerr = mass * (1 + math.sqrt(1 - chi * chi))
    if (a_A <= 0 or a_B <= 0 or l_b <= 0
            or l_b >= min(a_A, a_B) * tau_kerr or dx <= 0):
        raise ValueError("gap scales and dx must be positive; l_b must be below both Kerr-scaled gaps")
    if dx > l_b / 2:
        raise ValueError("spectrum dx/2 must resolve l_b with at least four cells")
    if not isinstance(shuffles, int) or isinstance(shuffles, bool) or shuffles < 0:
        raise ValueError("shuffles must be a non-negative integer")
    if shuffle_seed_start is None:
        shuffle_seed_start = seed
    if (not isinstance(shuffle_seed_start, int)
            or isinstance(shuffle_seed_start, bool)
            or shuffle_seed_start < 0):
        raise ValueError("spectrum shuffle seed start must be a non-negative integer")
    layouts = _spectrum_layouts(
        generation, a_A, a_B, tau_kerr, x_c, shuffle_seed_start, shuffles)
    expanded = []
    for layout in layouts:
        expanded.extend((layout, _mirror_symmetrize_layout(layout, x_c)))
    reports = []
    for layout in expanded:
        resolution_data = []
        coarse_start = math.floor(
            (layout["positions"][0] - 2 * dx) / dx) * dx
        coarse_cells = math.ceil(
            (layout["positions"][-1] + 2 * dx - coarse_start) / dx)
        for spacing in (dx, dx / 2):
            cells = coarse_cells * (2 if spacing == dx / 2 else 1)
            start = coarse_start
            actual_dx = spacing
            midpoints = [start + (index + 0.5) * actual_dx for index in range(cells)]
            subcell_potential = _spectrum_gauss_subcell_potentials(
                layout["positions"], midpoints, actual_dx, l_b, coupling)
            probabilities = []
            reflections = []
            residuals = []
            log_curve = []
            for scale in SPECTRUM_FREQUENCY_SCALES:
                result = transfer_matrix_transmission(
                    subcell_potential, actual_dx / 2, scale / tau_kerr)
                probabilities.append(result["transmission_probability"])
                reflections.append(result["reflection_probability"])
                residuals.append(result["unitarity_residual"])
                log_curve.append(_log_transmission(result["transmission_probability"]))
            gap_fractions = {
                threshold: sum(value < threshold for value in probabilities) / len(probabilities)
                for threshold in SPECTRUM_GAP_THRESHOLDS
            }
            operator_dx = actual_dx
            eig_start = layout["positions"][0] - 3 * l_b
            eig_end = layout["positions"][-1] + 3 * l_b
            eig_count = max(12, math.ceil((eig_end - eig_start) / operator_dx) + 1)
            eig_dx = (eig_end - eig_start) / (eig_count - 1)
            eig_x = [eig_start + index * eig_dx for index in range(eig_count)]
            eig_potential = _spectrum_barrier_values(layout["positions"], eig_x, l_b, coupling)
            resolution_data.append({
                "dx": actual_dx,
                "transmission": probabilities,
                "reflection": reflections,
                "unitarity_max_residual": max(residuals, default=0.0),
                "log10_transmission": log_curve,
                "gap_fractions": gap_fractions,
                "eigenvalue_min": _smallest_dirichlet_eigenvalue(eig_potential, eig_dx),
                "mirror_commutator_residual": _mirror_commutator_residual(eig_potential),
            })
        coarse, fine = resolution_data
        refinement_error = max(
            abs(a - b) for a, b in zip(coarse["log10_transmission"],
                                        fine["log10_transmission"])
        )
        normalized_refinement_error = _normalized_curve_distance(
            coarse["log10_transmission"], fine["log10_transmission"])
        reports.append({
            "arrangement": layout["name"],
            "base_arrangement": layout["name"].replace("_mirror", ""),
            "mirror_symmetrized": layout["name"].endswith("_mirror"),
            "barrier_count": layout["barrier_count"],
            "optical_length": layout["optical_length"],
            "seed": layout.get("seed"),
            "resolutions": resolution_data,
            "refinement_max_log10_difference": refinement_error,
            "refinement_normalized_curve_distance": normalized_refinement_error,
        })

    comparisons = []
    for mirror in (False, True):
        fib = next(report for report in reports
                   if report["base_arrangement"] == "fibonacci"
                   and report["mirror_symmetrized"] == mirror)
        fib_curve = fib["resolutions"][1]["log10_transmission"]
        for report in reports:
            if report["mirror_symmetrized"] != mirror or report is fib:
                continue
            control_curve = report["resolutions"][1]["log10_transmission"]
            numerical_tolerance = max(
                fib["refinement_normalized_curve_distance"],
                report["refinement_normalized_curve_distance"],
            )
            comparisons.append({
                "fibonacci_layout": fib["arrangement"],
                "control": report["arrangement"],
                "seed": report["seed"],
                "normalized_log_curve_distance": _normalized_curve_distance(
                    fib_curve, control_curve),
                "numerical_distance_tolerance": numerical_tolerance,
            })
    verdict = _spectrum_verdict(
        reports, comparisons, SPECTRUM_CONVERGENCE_TOLERANCE)
    return {
        "reports": reports,
        "comparisons": comparisons,
        "verdict": verdict,
        "convergence_tolerance": SPECTRUM_CONVERGENCE_TOLERANCE,
        "frequency_scales": SPECTRUM_FREQUENCY_SCALES,
        "thresholds": SPECTRUM_GAP_THRESHOLDS,
    }


def spectrum_rows(result):
    rows = []
    for report in result["reports"]:
        coarse, fine = report["resolutions"]
        row = {
            "record_type": "spectrum",
            "arrangement": report["arrangement"],
            "mirror_symmetrized": report["mirror_symmetrized"],
            "barrier_count": report["barrier_count"],
            "optical_length": report["optical_length"],
            "seed": report["seed"],
            "dx_coarse": coarse["dx"],
            "dx_fine": fine["dx"],
            "unitarity_max_residual": max(
                coarse["unitarity_max_residual"], fine["unitarity_max_residual"]),
            "refinement_max_log10_difference": report["refinement_max_log10_difference"],
            "refinement_normalized_curve_distance":
                report["refinement_normalized_curve_distance"],
            "eigenvalue_min_dx": coarse["eigenvalue_min"],
            "eigenvalue_min_dx2": fine["eigenvalue_min"],
            "mirror_commutator_residual": fine["mirror_commutator_residual"],
            "frequency_scales": ";".join("{:.6g}".format(value)
                                         for value in result["frequency_scales"]),
            "log10_transmission_dx2": ";".join(
                "{:.9g}".format(value) for value in fine["log10_transmission"]),
        }
        for threshold in result["thresholds"]:
            key = "{:g}".format(threshold)
            row["gap_fraction_below_{}".format(key)] = fine["gap_fractions"][threshold]
        row["verdict"] = result["verdict"]
        rows.append(row)
    for comparison in result["comparisons"]:
        rows.append({
            "record_type": "control_comparison",
            "arrangement": comparison["control"],
            "fibonacci_layout": comparison["fibonacci_layout"],
            "seed": comparison["seed"],
            "normalized_log_curve_distance": comparison["normalized_log_curve_distance"],
            "numerical_distance_tolerance": comparison["numerical_distance_tolerance"],
            "verdict": result["verdict"],
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("operator", "waveform", "emergence", "scattering", "spectrum"), default="operator",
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
    parser.add_argument("--damping", type=float, default=-0.1,
                        help="non-positive emergence radial relaxation rate (default: -0.1)")
    parser.add_argument("--emergence-step", type=float, default=0.02,
                        help="maximum dimensionless emergence integration step in [0.001,0.1]")
    parser.add_argument("--mass", type=float, default=1.0, help="scattering mass M in natural units")
    parser.add_argument("--chi", type=float, default=0.5, help="scattering dimensionless spin in [0,1)")
    parser.add_argument("--l-ang", type=int, default=1, help="scattering scalar angular index")
    parser.add_argument("--a-a", type=float, default=1.0, help="dimensionless A-gap scale")
    parser.add_argument("--a-b", type=float, default=PHI, help="dimensionless B-gap scale")
    parser.add_argument("--l-b", type=float, default=0.5, help="scattering barrier width")
    parser.add_argument("--x-c", type=float, default=5.0, help="first scattering barrier tortoise coordinate")
    parser.add_argument("--scatter-generation", "--n", type=int, default=4,
                        help="Fibonacci substitution generation for scattering")
    parser.add_argument("--lambda", dest="scatter_coupling", type=float, default=1.0,
                        help="dimensionless scattering barrier coupling")
    parser.add_argument("--scatter-dx", type=float, default=0.15,
                        help="coarse spacing; dx/4 resolves l_b with at least 12 points by default")
    parser.add_argument("--scatter-duration", type=float, default=42.0,
                        help="scattering evolution duration")
    parser.add_argument("--spectrum-dx", type=float, default=0.1,
                        help="coarse spectrum transfer-matrix cell width")
    parser.add_argument("--spectrum-seed-start", type=int, default=None,
                        help="use consecutive deterministic seeds for spectrum shuffles")
    parser.add_argument("--packet-width", type=float, default=2.0,
                        help="incoming Gaussian packet width")
    parser.add_argument("--seed", type=int, default=496, help="seed for shuffled barrier controls")
    parser.add_argument("--shuffles", type=int, default=3, help="number of shuffled controls in [1,20]")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--nonlinear-coupling", type=float, default=0.0,
                       help="emergence cubic coupling, dimensionless in [0,4]")
    group.add_argument("--sweep", action="store_true",
                       help="run the fixed emergence grid or scattering lambda/l_b grid")
    parser.add_argument("--csv", metavar="PATH", help="write the output table to PATH instead of stdout")
    args = parser.parse_args()

    try:
        if args.binet_pairing and (args.mode != "operator" or args.boundary != "periodic"):
            raise ValueError("--binet-pairing requires --mode operator --boundary periodic")
        if args.mode == "emergence":
            rows = emergence_runs(args.steps, args.tau_0, args.damping,
                                  args.nonlinear_coupling, args.sweep, args.emergence_step)
        elif args.mode == "scattering":
            common = {
                "mass": args.mass, "chi": args.chi, "l_ang": args.l_ang,
                "a_A": args.a_a, "a_B": args.a_b, "x_c": args.x_c,
                "generation": args.scatter_generation,
            }
            if args.sweep:
                results = scattering_parameter_sweep(
                    dx=args.scatter_dx, duration=args.scatter_duration,
                    packet_width=args.packet_width, seed=args.seed,
                    shuffles=args.shuffles, **common
                )
                rows = [row for result in results
                        for row in scattering_rows(result, result["sweep_point"])]
            else:
                result = scattering_runs(
                    l_b=args.l_b, coupling=args.scatter_coupling,
                    dx=args.scatter_dx, duration=args.scatter_duration,
                    packet_width=args.packet_width, seed=args.seed,
                    shuffles=args.shuffles, **common
                )
                rows = scattering_rows(result)
        elif args.mode == "spectrum":
            result = spectrum_runs(
                mass=args.mass, chi=args.chi, a_A=args.a_a, a_B=args.a_b,
                l_b=args.l_b, x_c=args.x_c, generation=args.scatter_generation,
                coupling=args.scatter_coupling, dx=args.spectrum_dx, seed=args.seed,
                shuffles=args.shuffles,
                shuffle_seed_start=args.spectrum_seed_start,
            )
            rows = spectrum_rows(result)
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

    default_path = {"emergence": "results/emergence_results.csv"}.get(args.mode)
    path = args.csv or default_path
    if path:
        from pathlib import Path
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    output = open(path, "w", newline="", encoding="utf-8") if path else nullcontext(sys.stdout)
    with output as stream:
        fieldnames = (list(dict.fromkeys(key for row in rows for key in row))
                      if args.mode in ("scattering", "spectrum") else rows[0].keys())
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Fixed out-of-sample O3 catalog diagnostic using the existing warp pipeline."""

import argparse
from pathlib import Path

from gwosc.datasets import event_gps

import multi_event_stack as multi


CATALOG = {
    "GW190521": (142.0, 0.72),
    "GW190519_153544": (106.0, 0.79),
    "GW190706_222641": (99.0, 0.78),
    "GW190828_063405": (54.9, 0.75),
}
FIGURE_PATH = multi.ROOT / "analysis" / "blind_gwtc3_comparison.png"
SUMMARY_PATH = multi.ROOT / "results" / "blind_gwtc3_summary.csv"


def analyze_catalog(data_dir=None, skip_dq=False):
    """Run the predetermined catalog without adapting the pipeline to results."""
    if set(CATALOG) & set(multi.EVENTS):
        raise ValueError("the out-of-sample catalog overlaps the original event set")
    events = []
    for name, (mass, spin) in CATALOG.items():
        gps = float(event_gps(name))
        # GWOSC's event GPS is a single reference, not a detector arrival time.
        times = {"H1": gps, "L1": gps}
        events.append(multi.analyze_event(name, mass, spin, times, data_dir, skip_dq))
    return events, multi.stack_events(events, tuple(CATALOG))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, help="directory of EVENT_H1/L1.hdf5 files")
    parser.add_argument("--skip-dq", action="store_true", help="skip online DQ flag checks")
    args = parser.parse_args()
    events, stack = analyze_catalog(args.data_dir, args.skip_dq)
    multi.save_summary(events, stack, SUMMARY_PATH)
    multi.save_figure(events, stack, FIGURE_PATH)
    for event in events:
        result = event["coincidence"]
        i = event["index"]
        print(f"{event['name']}: k={event['frequencies'][i]:.6f}, "
              f"z={result['on'][i]:.6g}, p={result['p']:.6g} "
              f"({result['exceedances']}/{result['background_count']})")
    print(f"Stack: z={stack['on'][stack['index']]:.6g}, p={stack['p']:.6g}; "
          f"Fisher X2={stack['fisher_statistic']:.6g}, p={stack['fisher_p']:.6g}")
    print("Both detectors use the catalog GPS time, not measured arrival delays; "
          "the GW150914 sign convention is assumed, not verified for these events.")
    print(f"Saved {SUMMARY_PATH} and {FIGURE_PATH}")


if __name__ == "__main__":
    main()

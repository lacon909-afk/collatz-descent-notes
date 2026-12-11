"""Bound the start values needed to check arrival at n + 4 before descent."""

import argparse
from math import isqrt
from pathlib import Path
import subprocess
import tempfile


DEFAULT_STEPS = 65536
NATIVE_RESULTS = {
    131072: (7215024228, 601252016, (447, 2788008987), 0, None),
    262144: (7215583195, 601298597, (447, 2788008987), 0, None),
}


def start_bound(steps, quadratic=False):
    """Return the largest necessary start bound over all step and odd counts."""
    period = factor = 1
    odd_count = bound = 0
    for _ in range(steps):
        period <<= 1
        while 3 * factor < period:
            factor *= 3
            odd_count += 1

        # The largest bound on each side comes from the adjacent power of 3.
        gap = period - factor
        contraction_denominator = 3 * gap
        expansion_denominator = 3 * factor - period
        if quadratic:
            candidate = bound + 1
            linear = (odd_count - 12) * period
            if candidate * (contraction_denominator * candidate - linear) <= 4 * odd_count * period:
                discriminant = linear**2 + 48 * odd_count * period * gap
                bound = (linear + isqrt(discriminant)) // (6 * gap)
        elif odd_count * period >= (bound + 1) * contraction_denominator:
            bound = odd_count * period // contraction_denominator
        if 4 * period >= (bound + 1) * expansion_denominator:
            bound = 4 * period // expansion_denominator
    return bound


def orbit_status(start, steps, value, clock=0):
    target = start + 4
    for clock in range(clock + 1, steps + 1):
        value = (3 * value + 1) >> 1 if value & 1 else value >> 1
        if value < start:
            return "descent", clock
        if value == target:
            return "entry", clock
    return "pending", steps


def check_orbits(steps, bound):
    starts = range(39, bound + 1, 12)  # first n >= 28 with n = 3 (mod 12)
    latest_descent = (0, None)
    unresolved = 0
    first_entry = None
    for start in starts:
        status, clock = orbit_status(start, steps, start)
        if status == "descent":
            if clock > latest_descent[0]:
                latest_descent = (clock, start)
        elif status == "entry":
            arrival = (clock, start)
            if first_entry is None or arrival < first_entry:
                first_entry = arrival
        else:
            unresolved += 1
    return len(starts), latest_descent, unresolved, first_entry


def check_orbits_native(steps, bound):
    maximum = (1 << 64) - 1
    if bound > maximum - 12 or steps >= maximum:
        return check_orbits(steps, bound)
    source = Path(__file__).with_name("entry_clock_worker.cpp")
    with tempfile.TemporaryDirectory() as directory:
        program = Path(directory) / "entry_clock_worker.exe"
        subprocess.run(["g++", "-std=c++17", "-O3", str(source), "-o", str(program)], check=True)
        output = subprocess.check_output([str(program), str(bound), str(steps)], text=True)

    unresolved = 0
    first_entry = None
    latest = (0, None)
    deferred_descents = []
    for line in output.splitlines():
        reason, *fields = line.split()
        values = tuple(map(int, fields))
        if reason == "summary":
            count, latest_clock, latest_start = values
            latest = (latest_clock, latest_start if latest_clock else None)
            continue
        start = values[0]
        if reason == "overflow":
            value, prior_clock = values[1:]
            reason, clock = orbit_status(start, steps, value, prior_clock)
        elif reason == "entry":
            clock = values[1]
        if reason == "entry":
            arrival = (clock, start)
            if first_entry is None or arrival < first_entry:
                first_entry = arrival
        elif reason == "descent":
            deferred_descents.append((clock, start))
        else:
            assert reason == "pending"
            unresolved += 1
    for descent in deferred_descents:
        if descent[0] > latest[0] or (descent[0] == latest[0] and descent[1] < latest[1]):
            latest = descent
    assert count == len(range(39, bound + 1, 12))
    return count, latest, unresolved, first_entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--native", action="store_true", help="use the compiled replay and quadratic bound")
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("--steps must be positive")
    assert start_bound(31) == 293
    assert check_orbits(31, 293)[-1] is None
    bound = start_bound(args.steps, quadratic=args.native)
    replay = check_orbits_native if args.native else check_orbits
    count, latest, unresolved, entry = replay(args.steps, bound)
    if args.steps == DEFAULT_STEPS and not args.native:
        assert (bound, count, latest, unresolved, entry) == (
            285822786, 23818563, (395, 217740015), 0, None
        )
    if args.native and args.steps in NATIVE_RESULTS:
        assert (bound, count, latest, unresolved, entry) == NATIVE_RESULTS[args.steps]
    print(f"Clock limit: {args.steps:,}. Start bound: {bound:,}. Checked: {count:,}.")
    print(f"Latest observed first descent: {latest}. Unresolved at limit: {unresolved:,}.")
    if entry is None:
        print("No arrival at n + 4 before first descent within the clock limit.")
    else:
        print(f"First arrival (step, start): {entry}.")


if __name__ == "__main__":
    main()

"""Time two native moment implementations on identical fixtures, alternating order."""

import argparse
import json
import statistics
import subprocess
from pathlib import Path


def benchmark(fixtures, linear, blocked, repetitions):
    programs = {
        "linear_gmp": str(linear.resolve()),
        "blocked_flint": str(blocked.resolve()),
    }
    for line in fixtures.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        n, p, b, c = map(int, line.split())
        seconds = {name: [] for name in programs}
        reference = None
        for rep in range(repetitions):
            order = list(programs)
            if rep % 2:
                order.reverse()
            for name in order:
                result = json.loads(
                    subprocess.check_output(
                        [programs[name], "1"], input=line + "\n", text=True
                    )
                )
                if (result["n"], result["p"]) != (n, p) or len(result["results"]) != 7:
                    raise ValueError("unexpected benchmark output")
                if reference is None:
                    reference = result["results"]
                elif reference != result["results"]:
                    raise ValueError(f"mismatching outputs for degree {n}")
                seconds[name].append(result["seconds"])
        medians = {
            name: statistics.median(samples) for name, samples in seconds.items()
        }
        print(
            json.dumps(
                {
                    "n": n,
                    "p": str(p),
                    "bits": p.bit_length(),
                    "b": str(b),
                    "c": str(c),
                    "samples_seconds": seconds,
                    "median_seconds": medians,
                    "linear_over_blocked": medians["linear_gmp"]
                    / medians["blocked_flint"],
                    "results": list(map(str, reference)),
                }
            ),
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("--linear", type=Path, default=Path("./radical_linear"))
    parser.add_argument("--block", type=Path, default=Path("./radical_block"))
    parser.add_argument("--repeat", type=int, default=5)
    args = parser.parse_args()
    if args.repeat <= 0:
        parser.error("--repeat must be positive")
    benchmark(args.fixtures, args.linear, args.block, args.repeat)

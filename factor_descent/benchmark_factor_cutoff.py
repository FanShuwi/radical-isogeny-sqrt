"""Compare a factored radical step with a single square-root block, over F_p.

The fixed 512-bit primes are 3 mod 4. The Tate curves are normalizations of
y²=x³−x with a point of the specified exact order. Chosen alpha is given
to both algorithms. This comparison measures the Python implementation only.
"""
import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter

from curve import Curve
from radical_fast import full_step


def run(repetitions):
    fixtures=json.loads(Path(__file__).with_name("benchmark_512_fixtures.json").read_text())
    for f in fixtures:
        layers=f["factors"]
        n=f["degree"]
        timings=[[],[]]
        expected=None
        for i in range(repetitions):
            for j in (i%2,1-i%2):
                factors=layers if j==0 else [n]
                Curve.add.cache_clear()
                start=perf_counter()
                result=full_step(f["b"],f["c"],f["p"],factors,f["alpha"])
                timings[j].append(perf_counter()-start)
                if expected is None:
                    expected=result
                assert expected==result
        print(json.dumps({
            "p_bits": f["p"].bit_length(), "n":n, "factorization": layers,
            "factor_seconds":timings[0], "single_block_seconds":timings[1],
            "median_factor_seconds":median(timings[0]),
            "median_single_block_seconds":median(timings[1]),
            "median_ratio":median(timings[1])/median(timings[0])
        }),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repetitions",type=int,default=3)
    repetitions=parser.parse_args().repetitions
    if repetitions<1:
        parser.error("repetitions must be positive")
    run(repetitions)

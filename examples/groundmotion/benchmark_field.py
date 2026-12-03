"""Compare repeated single-IMT evaluation and shared-context fields.

Run: python examples/groundmotion/benchmark_field.py --spacing 0.02
Timings include Python overhead, not plotting or disk I/O. Optional
tracemalloc measures traced allocations, not total process RSS.
"""

from __future__ import annotations

import argparse
import platform
from statistics import median
from time import perf_counter
import tracemalloc

import numpy as np

from scenario_field import IMTS, build_case
from shakelab.groundmotion.field import compute_field


def measure(operation, repeats):
    times = []
    for _ in range(repeats):
        start = perf_counter()
        operation()
        times.append(perf_counter() - start)
    return median(times)


def peak_memory(operation):
    tracemalloc.start()
    try:
        operation()
        _, peak = tracemalloc.get_traced_memory()
        return peak / 1024**2
    finally:
        tracemalloc.stop()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=float, default=0.02)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--memory", action="store_true")
    args = parser.parse_args(argv)
    if not 0 < args.spacing <= 0.5 or args.repeat < 1:
        parser.error("Use positive spacing <= 0.5 and repeat >= 1.")
    event, sites, provider = build_case(args.spacing)
    params = sites.to_parameters(flat=True)

    def direct():
        return {
            imt: provider.evaluate(
                imt, sites.mesh, event, site_parameters=params,
            )
            for imt in IMTS
        }

    def batch():
        return provider.evaluate_many(
            IMTS, sites.mesh, event, site_parameters=params,
        )

    def field():
        return compute_field(event, sites, provider, IMTS)

    # Warm up caches and verify equivalence before timing.
    reference = direct()
    shared = batch()
    spatial = field()
    for imt in IMTS:
        for component, values in zip(
            ("median", "sigma_ln"), reference[imt],
        ):
            np.testing.assert_allclose(
                getattr(shared.layers[imt], component), values,
                rtol=1e-12, atol=0,
            )
            np.testing.assert_allclose(
                getattr(spatial[imt], component).ravel(), values,
                rtol=1e-12, atol=0,
            )

    print(f"Python {platform.python_version()}, NumPy {np.__version__}")
    print(platform.platform())
    print(f"Mesh {sites.shape}, {sites.size} nodes, {len(IMTS)} IMTs")
    print(f"Median of {args.repeat} warm-cache repetitions")
    timings = {}
    for name, operation in (
        ("direct", direct), ("batch", batch), ("field", field),
    ):
        timings[name] = measure(operation, args.repeat)
        message = f"{name}: {timings[name]:.4f} s"
        if args.memory:
            message += f"; traced peak {peak_memory(operation):.2f} MiB"
        print(message)
    print(f"Direct / batch: {timings['direct']/timings['batch']:.2f}x")
    print(f"Direct / field: {timings['direct']/timings['field']:.2f}x")
    print("NUMERICAL EQUIVALENCE PASSED")


if __name__ == "__main__":
    main()

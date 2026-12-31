"""Independent MATPOWER input, sparse Ybus and scalar branch-power comparison."""

import hashlib
import io
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np
import scipy
from pypower.api import ppoption, runopf
from scipy.sparse import csr_matrix

CASE = Path("cases/case118.m")
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", "target")) / "release"
RUNS = 11
REPEATS = 8192


def output(*cmd, data=None):
    return subprocess.check_output(cmd, input=data, text=True).strip()


def read_case(path):
    text = path.read_text()
    case = {
        "version": "2",
        "baseMVA": float(text.split("mpc.baseMVA =", 1)[1].split(";")[0]),
    }
    for key in ("bus", "branch", "gen", "gencost"):
        raw = text.split(f"mpc.{key} = [", 1)[1].split("];", 1)[0]
        case[key] = np.loadtxt(io.StringIO(raw.replace(";", "")), comments="%")
    return case


def verify_opf():
    options = ppoption(
        VERBOSE=0, OUT_ALL=0, OPF_VIOLATION=1e-9, PDIPM_GRADTOL=1e-9, PDIPM_COMPTOL=1e-9
    )
    errors = {}
    for n in (9, 14, 118):
        path = Path(f"cases/case{n}.m")
        case = read_case(path)
        # PIPS cannot concatenate its empty thermal block when all rates
        # are zero. Use PYPOWER's case14 convention and verify it is slack.
        unlimited = case["branch"][:, 5] == 0
        case["branch"][unlimited, 5] = 9900.0
        ref = runopf(case, options)
        if not ref["success"]:
            raise RuntimeError(f"PYPOWER failed for {path}")
        flow = ref["branch"][unlimited, 13:17].reshape(-1, 2)
        if np.any(np.linalg.norm(flow, axis=1) >= 9900 - 1):
            raise ArithmeticError("artificial PYPOWER ceiling near binding")
        for mode in ("polar", "rect"):
            lines = output(TARGET / "acopf-cli", mode, path).splitlines()
            bus = np.loadtxt(lines[3 : 3 + n], delimiter=",")
            gen = np.loadtxt(lines[4 + n :], delimiter=",")
            cost = float(lines[0].split(",")[1])
            np.testing.assert_allclose(cost, ref["f"], atol=1e-5, rtol=0)
            np.testing.assert_array_equal(bus[:, 0], ref["bus"][:, 0])
            np.testing.assert_array_equal(gen[:, 1], ref["gen"][:, 0])
            np.testing.assert_allclose(
                bus[:, 1:], ref["bus"][:, [7, 8, 13, 14]], atol=1e-6, rtol=0
            )
            np.testing.assert_allclose(
                gen[:, 2:], ref["gen"][:, 1:3], atol=2e-5, rtol=0
            )
            errors[f"case{n}_{mode}"] = abs(cost - ref["f"])
    print("PYPOWER maximum absolute cost error", max(errors.values()))
    return errors


def network():
    case = read_case(CASE)
    bus, line, base = case["bus"], case["branch"], case["baseMVA"]
    line = line[line[:, 10] == 1]
    index = {v: k for k, v in enumerate(bus[:, 0])}
    i, j = (np.array([index[x] for x in line[:, col]]) for col in (0, 1))
    mag, angle = bus[:, 7], np.deg2rad(bus[:, 8])
    # MATPOWER uses online generator setpoints at voltage-controlled buses.
    for gen in case["gen"]:
        idx = index[gen[0]]
        if gen[7] > 0 and bus[idx, 1] in (2, 3):
            mag[idx] = gen[5]
    gs, bs = bus[:, 4] / base, bus[:, 5] / base
    r, x, b = line[:, 2:5].T
    tap = np.where(line[:, 8] == 0, 1, line[:, 8])
    shift = np.deg2rad(line[:, 9])
    data = io.StringIO()
    print(len(bus), len(line), RUNS, REPEATS, file=data)
    np.savetxt(data, np.column_stack((mag, angle, gs, bs)), fmt="%.17g")
    np.savetxt(data, np.column_stack((i, j, r, x, b, tap, shift)), fmt="%.17g")

    y = 1 / (r + 1j * x)
    a = tap * np.exp(1j * shift)
    diag = y + 0.5j * b
    k = np.arange(len(bus))
    entries = np.r_[diag / tap**2, -y / a.conj(), -y / a, diag, gs + 1j * bs]
    ybus = csr_matrix((entries, (np.r_[i, i, j, j, k], np.r_[i, j, i, j, k])))
    return mag, angle, ybus, data.getvalue()


def python_kernel(mag, angle, ybus):
    voltage = mag * np.exp(1j * angle)
    return voltage * (ybus @ voltage).conj()


def measure_python(mag, angle, ybus):
    samples = []
    for _ in range(RUNS + 1):
        start = time.perf_counter_ns()
        for _ in range(REPEATS):
            s = python_kernel(mag, angle, ybus)
        samples.append(time.perf_counter_ns() - start)
    return samples[1:], np.column_stack((s.real, s.imag))


def native(raw):
    lines = raw.splitlines()
    return list(map(int, lines[:RUNS])), np.loadtxt(lines[RUNS:])


def main():
    errors = verify_opf()
    cc = TARGET / "reference"
    flags = ["-std=c11", "-O3", "-Wall", "-Wextra", "-Werror"]
    output("clang", *flags, "benchmarks/reference.c", "-lm", "-o", cc)
    mag, angle, ybus, data = network()
    measurements = {
        "rust": native(output(TARGET / "bench", CASE, str(RUNS), str(REPEATS))),
        "c": native(output(cc, data=data)),
        "scipy": measure_python(mag, angle, ybus),
    }
    ref = measurements["scipy"][1]
    results = {}
    for name, (blocks, pq) in measurements.items():
        if not np.isfinite(pq).all() or len(blocks) != RUNS or min(blocks) <= 0:
            raise ValueError(f"invalid results from {name}")
        np.testing.assert_allclose(pq, ref, rtol=0, atol=1e-11)
        fixed = np.rint(pq * 1e9).astype("<i8")
        results[name] = {
            "median_ns": statistics.median(blocks) / REPEATS,
            "block_ns": blocks,
            "max_abs_error_vs_scipy_pu": float(np.max(np.abs(pq - ref))),
            "checksum_sha256": hashlib.sha256(fixed.tobytes()).hexdigest(),
            "sum_nanopu": fixed.sum(axis=0).tolist(),
        }
    if len({m["checksum_sha256"] for m in results.values()}) != 1:
        raise ArithmeticError("fixed-point P/Q checksums differ")
    cpu = platform.processor()
    if sys.platform == "darwin":
        cpu = output("sysctl", "-n", "machdep.cpu.brand_string")
    elif sys.platform.startswith("linux"):
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.partition(":")[2].strip()
                break
    report = {
        "utc": datetime.now(UTC).isoformat(),
        "host": [platform.system(), platform.release(), platform.machine(), cpu],
        "rustc": output("rustc", "--version"),
        "clang": output("clang", "--version").splitlines()[0],
        "clang_flags": flags,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pypower": version("pypower"),
        "opf_absolute_cost_error": errors,
        "case": str(CASE),
        "input_sha256": hashlib.sha256(CASE.read_bytes()).hexdigest(),
        "kernel": "polar voltages to nodal P,Q (pu), SciPy preassembled CSR Ybus",
        "checksum": "interleaved P,Q in bus order, nearest 1e-9 pu, little-endian i64",
        "warmup_blocks": 1,
        "measured_blocks": RUNS,
        "calls_per_block": REPEATS,
        "results": results,
        "rust_speedup": {
            name: results[name]["median_ns"] / results["rust"]["median_ns"]
            for name in ("c", "scipy")
        },
    }
    Path("benchmarks/results.json").write_text(json.dumps(report, indent=2) + "\n")
    for name, result in results.items():
        print(f"{name} {result['median_ns']:.3f} ns {result['checksum_sha256']}")
    print("Rust speedup", report["rust_speedup"])


if __name__ == "__main__":
    main()

"""Chronological XB comparison, independent AC residuals and OPF parity."""

import csv
import hashlib
import io
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
import tomllib
from datetime import UTC, datetime, timedelta
from importlib.metadata import version
from pathlib import Path

import numpy as np
import scipy
from pypower.api import ppoption, runopf, runpf
from pypower.ext2int import ext2int
from pypower.makeB import makeB
from pypower.makeYbus import makeYbus
from scipy.sparse.linalg import splu

CASE = Path("cases/case9.m")
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", "target")) / "release"
RUNS = 7
PROFILES = [Path(f"data/{ba}_hourly_2025.csv") for ba in ("ercot", "pjm")]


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


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def profiles():
    manifest = Path("data/MANIFEST.md").read_text()
    summary, factors = {}, []
    for path in PROFILES:
        sha = digest(path)
        if not any(sha in line and path.name in line for line in manifest.splitlines()):
            raise ValueError(f"manifest digest mismatch for {path}")
        with path.open() as f:
            reader = csv.DictReader(f)
            rows = list(reader)
        if len(rows) != 8760 or len(reader.fieldnames) != 6:
            raise ValueError(f"unexpected dimensions for {path}")
        for k, row in enumerate(rows):
            stamp = datetime(2025, 1, 1) + timedelta(hours=k)
            if int(row["hour_idx"]) != k or row["lst_timestamp"] != stamp.strftime(
                "%Y-%m-%d %H:%M"
            ):
                raise ValueError(f"bad timestamp at {k} in {path}")
        values = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(2, 3, 4, 5))
        load, wind, solar, vre = values.T
        if not np.isfinite(values).all() or load.min() <= 0:
            raise ValueError(f"invalid observation in {path}")
        np.testing.assert_allclose(wind + solar, vre, rtol=0, atol=1e-8)
        net = load - vre
        summary[str(path)] = {
            "sha256": sha,
            "hours": len(load),
            "demand_mwh": float(load.sum()),
            "wind_solar_mwh": float(vre.sum()),
            "peak_mw": float(load.max()),
            "peak_lst": rows[load.argmax()]["lst_timestamp"],
            "peak_net_mw": float(net.max()),
            "peak_net_lst": rows[net.argmax()]["lst_timestamp"],
        }
        factors.append(load / load.max())
    return summary, factors


def network(factors):
    case = ext2int(read_case(CASE))
    bus, line, gen = (case[k] for k in ("bus", "branch", "gen"))
    base = case["baseMVA"]
    regulated = gen[:, 0].astype(int)
    angle = np.flatnonzero(bus[:, 1] != 3)
    mag = np.flatnonzero(bus[:, 1] == 1)
    if not np.array_equal(regulated, np.flatnonzero(bus[:, 1] != 1)):
        raise ValueError(
            "comparison requires one generator per regulated bus in bus order"
        )
    bus[regulated, 7] = gen[:, 5]
    y = makeYbus(base, bus, line)[0].tocsr()
    bp, bq = makeB(base, bus, line, 2)
    bp = bp[angle, :][:, angle].tocsc()
    bq = bq[mag, :][:, mag].tocsc()
    p, q = -bus[:, 2:4].T / base
    p[regulated] += gen[:, 1] / base
    bounds = np.zeros((len(bus), 2))
    bounds[regulated] = gen[:, [4, 3]] / base
    vm, va = bus[:, 7], np.deg2rad(bus[:, 8])

    data = io.StringIO()
    print(len(bus), len(line), RUNS, sum(map(len, factors)), file=data)
    for k, row in enumerate(bus):
        print(
            int(row[1]),
            vm[k],
            va[k],
            *(row[4:6] / base),
            p[k],
            q[k],
            *bounds[k],
            file=data,
        )
    for row in line:
        print(
            int(row[0]),
            int(row[1]),
            *row[2:5],
            row[8] or 1,
            np.deg2rad(row[9]),
            file=data,
        )
    for matrix in (bp, bq):
        matrix.sort_indices()
        print(matrix.nnz, *matrix.indptr, file=data)
        for idx, value in zip(matrix.indices, matrix.data):
            print(idx, value, file=data)
    for trace in factors:
        for h, scale in enumerate(trace):
            print(scale, int(h == 0), file=data)
    return data.getvalue(), (
        vm,
        va,
        y,
        p,
        q,
        angle,
        mag,
        regulated,
        bounds,
        splu(bp),
        splu(bq),
    )


def measure_python(factors, prepared):
    v0, a0, y, p, q, angles, mags, reg, bounds, bp, bq = prepared
    vm, va = v0.copy(), a0.copy()
    out = np.empty((sum(map(len, factors)), len(vm), 2))
    samples = []
    for _ in range(RUNS + 1):
        start = time.perf_counter_ns()
        h = 0
        for trace in factors:
            vm[:] = v0
            va[:] = a0
            for scale in trace:
                ps, qs = p * scale, q * scale
                for _iteration in range(100):
                    v = vm * np.exp(1j * va)
                    power = v * (y @ v).conj()
                    dp = (ps - power.real)[angles]
                    if (
                        abs(dp).max() <= 1e-12
                        and abs((qs - power.imag)[mags]).max() <= 1e-12
                    ):
                        break
                    va[angles] += bp.solve(dp / vm[angles])
                    v = vm * np.exp(1j * va)
                    dq = qs - (v * (y @ v).conj()).imag
                    vm[mags] += bq.solve(dq[mags] / vm[mags])
                else:
                    raise ArithmeticError(f"XB convergence failure at {h}")
                qg = (power.imag - qs)[reg]
                if (qg < bounds[reg, 0] - 1e-9).any() or (
                    qg > bounds[reg, 1] + 1e-9
                ).any():
                    raise ArithmeticError(f"Q limit at {h}")
                out[h, :, 0], out[h, :, 1] = vm, va
                h += 1
        samples.append(time.perf_counter_ns() - start)
    return samples[1:], out.reshape(-1, 2)


def compile_c():
    # Resolve the exact vendored headers and archives used by the Rust binary.
    meta = json.loads(
        output("cargo", "metadata", "--locked", "--offline", "--format-version=1")
    )
    klu = next(p for p in meta["packages"] if p["name"] == "klu_sys")
    vendor = Path(klu["manifest_path"]).parent / "vendor"
    build = output(
        "cargo", "build", "--release", "--bins", "--locked", "--message-format=json"
    )
    messages = map(json.loads, build.splitlines())
    lib = next(
        m["out_dir"]
        for m in messages
        if m.get("package_id") == klu["id"] and "out_dir" in m
    )
    includes = [f"-I{vendor / k / 'Include'}" for k in ("KLU", "AMD", "COLAMD", "BTF")]
    includes.append(f"-I{vendor / 'SuiteSparse_config'}")
    flags = ["-std=c11", "-O3", "-mcpu=native", "-Wall", "-Wextra", "-Werror"]
    if platform.machine() in ("x86_64", "AMD64"):
        flags[2] = "-march=native"
    libs = [
        "-lklu",
        "-lklu_common",
        "-lamd",
        "-lcolamd",
        "-lbtf",
        "-lsuitesparseconfig",
        "-lm",
    ]
    output(
        "clang",
        *flags,
        *includes,
        "benchmarks/reference.c",
        f"-L{lib}",
        *libs,
        "-o",
        TARGET / "reference",
    )
    return flags, klu["version"]


def native(raw):
    lines = raw.splitlines()
    return list(map(int, lines[:RUNS])), np.loadtxt(lines[RUNS:])


def residual(pairs, factors, prepared):
    vm, va, y, p, q, a, m, reg, bounds, _, _ = prepared
    buses = pairs.reshape(-1, len(vm), 2)
    np.testing.assert_allclose(buses[:, reg, 0] - vm[reg], 0, atol=1e-12)
    slack = np.setdiff1d(reg, a)
    np.testing.assert_allclose(buses[:, slack, 1] - va[slack], 0, atol=1e-12)
    v = buses[:, :, 0] * np.exp(1j * buses[:, :, 1])
    s = v * (y @ v.T).T.conj()
    scale = np.concatenate(factors)[:, None]
    dp = s.real - scale * p
    dq = s.imag - scale * q
    if (dq[:, reg] < bounds[reg, 0] - 1e-9).any() or (
        dq[:, reg] > bounds[reg, 1] + 1e-9
    ).any():
        raise ArithmeticError("regulator limit violation")
    err = max(abs(dp[:, a]).max(), abs(dq[:, m]).max())
    if not err <= 1e-10:
        raise ArithmeticError(f"AC mismatch {err}")
    return float(err)


def newton_comparison(factors, pairs):
    """Cross-check peak and trough hours with a different nonlinear algorithm."""
    options = ppoption(VERBOSE=0, OUT_ALL=0, PF_ALG=1, PF_TOL=1e-12)
    offset = 0
    checks = {}
    for path, trace in zip(PROFILES, factors):
        for hour in (int(trace.argmin()), int(trace.argmax())):
            case = read_case(CASE)
            case["bus"][:, 2:4] *= trace[hour]
            case["gen"][:, 1] *= trace[hour]
            solution, success = runpf(case, options)
            if not success:
                raise ArithmeticError(f"Newton failed for {path} hour {hour}")
            ref = solution["bus"][:, 7:9].copy()
            ref[:, 1] = np.deg2rad(ref[:, 1])
            found = pairs.reshape(-1, len(ref), 2)[offset + hour]
            np.testing.assert_allclose(found, ref, rtol=0, atol=1e-10)
            checks[f"{path.stem}_{hour}"] = {
                "max_abs_vm_error_pu": float(abs(found[:, 0] - ref[:, 0]).max()),
                "max_abs_va_error_rad": float(abs(found[:, 1] - ref[:, 1]).max()),
            }
        offset += len(trace)
    return checks


def main():
    errors = verify_opf()
    inputs, factors = profiles()
    flags, klu = compile_c()
    data, prepared = network(factors)
    measurements = {
        "rust": native(output(TARGET / "bench", CASE, str(RUNS), *PROFILES)),
        "clang": native(output(TARGET / "reference", data=data)),
        "scipy": measure_python(factors, prepared),
    }
    ref = measurements["scipy"][1]
    rust = measurements["rust"][1]
    checks = newton_comparison(factors, rust)
    results = {}
    for name, (samples, pairs) in measurements.items():
        if not np.isfinite(pairs).all() or len(samples) != RUNS or min(samples) <= 0:
            raise ValueError(f"invalid results from {name}")
        np.testing.assert_allclose(pairs, ref, rtol=0, atol=1e-10)
        np.testing.assert_allclose(pairs, rust, rtol=0, atol=1e-10)
        delta = abs(pairs - ref).max(axis=0)
        vs_rust = abs(pairs - rust).max(axis=0)
        fixed = np.rint(pairs * 1e8).astype("<i8")
        results[name] = {
            "median_ms": statistics.median(samples) / 1e6,
            "samples_ns": samples,
            "max_abs_vm_error_pu": float(delta[0]),
            "max_abs_va_error_rad": float(delta[1]),
            "max_abs_vm_vs_rust_pu": float(vs_rust[0]),
            "max_abs_va_vs_rust_rad": float(vs_rust[1]),
            "max_ac_mismatch_pu": residual(pairs, factors, prepared),
            "checksum_sha256": hashlib.sha256(fixed.tobytes()).hexdigest(),
            "fixed_sums": fixed.sum(axis=0).tolist(),
        }
    if len({m["checksum_sha256"] for m in results.values()}) != 1:
        raise ArithmeticError("rounded voltage checksums differ")
    for result in results.values():
        result["rust_speedup"] = result["median_ms"] / results["rust"]["median_ms"]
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
        "logical_cpus": os.cpu_count(),
        "threads_per_solver": 1,
        "rustc": output("rustc", "--version"),
        "rustflags": os.getenv("RUSTFLAGS", ""),
        "klu_sys": klu,
        "clang": output("clang", "--version").splitlines()[0],
        "clang_flags": flags,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pypower": version("pypower"),
        "Rscript": shutil.which("Rscript"),
        "opf_absolute_cost_error": errors,
        "pypower_newton_vs_rust_xb": checks,
        "release_profile": tomllib.loads(Path("Cargo.toml").read_text())["profile"][
            "release"
        ],
        "parity_reference": "scipy",
        "absolute_tolerance": 1e-10,
        "case": str(CASE),
        "input_sha256": digest(CASE),
        "profiles": inputs,
        "bus_hours": len(ref),
        "kernel": "chronological XB AC flow, 1e-12 pu stopping tolerance, KLU vs SciPy SuperLU",
        "checksum": "vm pu, va rad in profile/hour/bus order, nearest 1e-8, little-endian i64",
        "warmup_blocks": 1,
        "measured_blocks": RUNS,
        "results": results,
    }
    dest = (
        Path("benchmarks/results.json")
        if "--record" in sys.argv
        else TARGET / "results.json"
    )
    dest.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for name, result in results.items():
        print(
            name,
            result["median_ms"],
            "ms",
            result["rust_speedup"],
            "x",
            result["checksum_sha256"],
        )


if __name__ == "__main__":
    main()

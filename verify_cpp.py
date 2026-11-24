#!/usr/bin/env python3
"""Run a second exact certificate checker implemented in dependency-free C++17.

The finite parameter sets are reconstructed by scripts/finite_reduction.py.
The C++ implementation shares no finite-field arithmetic with verify.py:
it checks Rabin irreducibility, every original root equation, independence,
and six explicit derivative solutions for each certificate exponent.

Usage: python3 verify_cpp.py --report verification/cpp_summary.json
Requirements: Python 3.10+ and a C++17 compiler (g++ by default).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from scripts.finite_reduction import build_manifest


ROOT = Path(__file__).resolve().parent
DATA_FILES = {
    "prime": "data/prime/certificates.jsonl",
    "composite": "data/composite/certificates.jsonl",
    "example": "data/noncoprime/noncoprime_family.jsonl",
}
EXPECTED_COUNTS = {"prime": 2864, "composite": 203, "example": 19}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def integer(value: object, name: str) -> int:
    require(type(value) is int, f"{name} must be an integer")
    return value


def polynomial(value: object, name: str) -> str:
    require(isinstance(value, str) and value.startswith("0x"),
            f"{name} must be a hexadecimal string")
    require(len(value) > 2 and all(c in "0123456789abcdefABCDEF" for c in value[2:]),
            f"{name} has invalid hexadecimal characters")
    return hex(int(value, 16))


def prepare_stream(path: Path) -> dict:
    manifest = build_manifest()
    fields: dict[int, str] = {}
    rows: list[tuple[str, dict]] = []
    equations = 0
    unique_targets: set[tuple[int, int]] = set()
    for category, filename in DATA_FILES.items():
        data_path = ROOT / filename
        targets = {tuple(x) for x in manifest[category]["certificate_pairs"]}
        require(len(targets) == EXPECTED_COUNTS[category], "Unexpected reconstructed target count")
        seen: set[tuple[int, int]] = set()
        for line_number, line in enumerate(data_path.read_text().splitlines(), 1):
            if not line.strip():
                continue
            record = json.loads(line)
            require(isinstance(record, dict), "Certificate record must be an object")
            n = integer(record["n"], "n")
            t = integer(record["t"], "t")
            key = (n, t)
            require(key not in seen, f"Duplicate {category} target {key}")
            seen.add(key)
            unique_targets.add(key)
            modulus = polynomial(record["modulus"], "modulus")
            if n in fields:
                require(fields[n] == modulus, f"Conflicting moduli at degree {n}")
            else:
                fields[n] = modulus
            coefficient = polynomial(record["coefficient_c"], "coefficient_c")
            root_t = integer(record.get("root_t", t), "root_t")
            roots = record["kernel_basis"]
            require(isinstance(roots, list) and len(roots) >= 3,
                    f"At least three roots required at {key}")
            roots = [polynomial(z, "root") for z in roots]
            equations += len(roots)
            rows.append((category, {"n": n, "t": t, "root_t": root_t,
                                    "c": coefficient, "roots": roots}))
        require(seen == targets,
                f"{category} target coverage differs from the mathematical reduction")
    require(len(fields) == 259, "Unexpected field-modulus count")
    require(len(rows) == 3086, "Unexpected category-record count")
    require(len(unique_targets) == 3075, "Unexpected distinct-target count")
    require(equations == 9280, "Unexpected root-equation count")
    with path.open("w", encoding="ascii") as out:
        out.write("E 259 2864 203 19 9280\n")
        for n, modulus in sorted(fields.items()):
            out.write(f"F {n} {modulus}\n")
        for category, record in rows:
            roots = record["roots"]
            values = ["C", category, record["n"], record["t"], record["root_t"],
                      record["c"], len(roots), *roots]
            out.write(" ".join(map(str, values)) + "\n")
    return {"field_moduli": len(fields), "category_records": len(rows),
            "distinct_targets": len(unique_targets), "root_equations": equations,
            "derivative_equations": 6 * len(rows),
            "main_classification_records": 3067,
            "main_classification_derivative_equations": 6 * 3067}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="g++", help="C++17 compiler executable")
    parser.add_argument("--report", type=Path,
                        default=ROOT / "verification/cpp_summary.json",
                        help="Write an exact verification report as JSON")
    args = parser.parse_args()
    started = time.perf_counter()
    args.report.parent.mkdir(parents=True, exist_ok=True)
    # Invalidate a previous successful report before attempting any new work.
    # Interrupted runs retain "running"; caught failures replace it by "failed".
    args.report.write_text(json.dumps({"schema_version": 1, "status": "running"}) + "\n")
    try:
        compiler = shutil.which(args.compiler)
        require(compiler is not None, f"Compiler not found: {args.compiler}")
        source = ROOT / "scripts/check_certificates.cpp"
        with tempfile.TemporaryDirectory(prefix="bcc-apn-cpp-") as temp:
            temp_dir = Path(temp)
            stream = temp_dir / "certificates.txt"
            counts = prepare_stream(stream)
            binary = temp_dir / "check_certificates"
            compile_command = [compiler, "-O3", "-std=c++17", "-Wall", "-Wextra",
                               str(source), "-o", str(binary)]
            subprocess.run(compile_command, check=True)
            with stream.open("rb") as inp:
                result = subprocess.run([str(binary)], stdin=inp, capture_output=True,
                                        text=True, check=True)
            print(result.stdout, end="")
            if result.stderr:
                print(result.stderr, end="", file=sys.stderr)
            checked_inputs = [*DATA_FILES.values(), "scripts/finite_reduction.py",
                              "scripts/check_certificates.cpp", "verify_cpp.py"]
            report = {
                "schema_version": 1, "status": "PASS",
                "scope": ("Reconstructed finite target coverage; independent C++ binary-field "
                          "Rabin tests, original root equations, linear independence, and six "
                          "direct derivative identities per certificate at root_t."),
                "counts": counts,
                "compiler": subprocess.run([compiler, "--version"], check=True,
                                           capture_output=True, text=True).stdout.splitlines()[0],
                "compiler_flags": ["-O3", "-std=c++17", "-Wall", "-Wextra"],
                "stdout": result.stdout,
                "inputs_sha256": {name: sha256(ROOT / name) for name in checked_inputs},
                "flattened_input_sha256": sha256(stream),
                "elapsed_seconds": round(time.perf_counter() - started, 6),
            }
        args.report.write_text(json.dumps(report, indent=2) + "\n")
        print(f"Report written to {args.report}")
    except Exception as exc:
        args.report.write_text(json.dumps({"schema_version": 1, "status": "failed",
                                          "error": str(exc),
                                          "elapsed_seconds": round(time.perf_counter() - started, 6)},
                                         indent=2) + "\n")
        raise
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, KeyError, json.JSONDecodeError, OSError,
            subprocess.CalledProcessError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        if isinstance(exc, subprocess.CalledProcessError) and exc.stderr:
            print(exc.stderr, file=sys.stderr)
        raise SystemExit(1)

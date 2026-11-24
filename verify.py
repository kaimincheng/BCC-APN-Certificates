#!/usr/bin/env python3
"""Independently verify the complete finite supplement with standard Python.

The default run reconstructs the finite parameter sets, validates both the
archived and newly reconstructed analytic exclusions, proves irreducibility
of every binary modulus, and checks all supplied root equations and binary
independence conditions.  Search-history metadata is not a proof premise.

Run: python3 verify.py
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
import time


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))
from finite_reduction import (  # noqa: E402
    all_degree_composite_scope, build_manifest, check_exclusion, prime_divisors, summary,
)


class VerificationError(ValueError):
    """A mathematical or coverage condition has failed."""


def require(condition: bool, message: str) -> None:
    # Explicit checks remain active even when Python is started with -O.
    if not condition:
        raise VerificationError(message)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_jsonl(path: Path) -> list[dict]:
    rows = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError as exc:
            raise VerificationError(f"{path.name}:{lineno}: malformed JSON") from exc
        require(isinstance(row, dict), f"{path.name}:{lineno}: expected JSON object")
        rows.append(row)
    return rows


def check_coverage(rows: list[dict], expected: set[tuple[int, int]],
                   label: str) -> None:
    keys = []
    for row in rows:
        require(type(row.get("n")) is int and type(row.get("t")) is int,
                f"{label}: n and t must be integers")
        keys.append((row["n"], row["t"]))
    require(len(keys) == len(set(keys)), f"{label}: duplicate target key")
    actual = set(keys)
    require(actual == expected,
            f"{label}: coverage mismatch; missing={sorted(expected-actual)[:8]}, "
            f"unexpected={sorted(actual-expected)[:8]}")


def check_input_fingerprints() -> dict[str, str]:
    manifest = json.loads((ROOT / "data_manifest.json").read_text(encoding="utf-8"))
    require(manifest.get("schema_version") == 1, "Unsupported data manifest schema")
    expected_paths = {
        "data/arithmetic/original_candidates.jsonl",
        "data/arithmetic/removal_decisions.jsonl",
        "data/prime/certificates.jsonl",
        "data/composite/certificates.jsonl",
        "data/noncoprime/noncoprime_family.jsonl",
    }
    result = {}
    for entry in manifest["datasets"]:
        name = entry["path"]
        require(name in expected_paths and name not in result,
                "Unknown or duplicate input-manifest path")
        path = ROOT / name
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        require(digest == entry["sha256"], f"SHA-256 mismatch: {name}")
        require(len(data) == entry["size_bytes"], f"Size mismatch: {name}")
        require(sum(bool(line.strip()) for line in data.splitlines()) == entry["records"],
                f"Record count mismatch: {name}")
        result[name] = digest
    require(set(result) == expected_paths, "Incomplete input manifest")
    return result


def check_archived_exclusions(rebuilt: dict) -> dict:
    candidates = read_jsonl(ROOT / "data/arithmetic/original_candidates.jsonl")
    expected = {tuple(pair) for pair in rebuilt["composite"]["candidates"]}
    check_coverage(candidates, expected, "Archived composite candidates")
    decisions = read_jsonl(ROOT / "data/arithmetic/removal_decisions.jsonl")
    check_coverage(decisions, expected, "Archived analytic decisions")
    endpoint_keys = set()
    counts = Counter()
    for row in decisions:
        n, t = row["n"], row["t"]
        witness = row.get("C_E_or_direct_witness") or row.get("quadratic_Q_witness")
        if not witness:
            endpoint_keys.add((n, t))
            continue
        if witness["type"] == "direct_curve":
            record = {"n": n, "t": t, "t_used": t, "criterion": "direct_curve"}
        else:
            orientation = witness["orientation"]
            require(orientation in ("original", "reflected"), "Unknown orientation")
            u = t if orientation == "original" else n + 1 - t
            require(witness["index_used"] == u, "Archived reflected index mismatch")
            positive = (witness["type"] == "exact_positive_inverse"
                        or witness.get("sign") == "positive")
            if witness["type"] != "exact_positive_inverse":
                require(witness.get("sign") in ("positive", "negative"), "Unknown sign")
            bounds = {"C": "cubic", "Q": "quadratic",
                      "E_negative": "compact", "E_positive": "compact",
                      "C_positive_inverse": "positive_inverse"}
            name = witness["bound"]
            require(name in bounds, "Unknown archived Betti bound")
            if name == "E_negative":
                require(not positive, "Negative compact bound used with positive sign")
            if name == "E_positive":
                require(positive, "Positive compact bound used with negative sign")
            record = {"n": n, "t": t, "t_used": u, "criterion": "explicit_betti",
                      "epsilon": 1 if positive else -1,
                      "r": witness["r"], "s": witness["s"],
                      "k": witness["k"], "d": witness["d"], "bound": bounds[name]}
        check_exclusion(record)
        counts[record.get("bound", record["criterion"])] += 1
    require(endpoint_keys == {tuple(pair) for pair in rebuilt["composite"]["certificate_pairs"]},
            "Archived decisions leave a different terminal parameter set")
    return dict(counts)


def binary_remainder(a: int, p: int) -> int:
    """Ordinary polynomial long division over F2, encoded by nonnegative ints."""
    require(a >= 0 and p > 0, "Invalid polynomial remainder input")
    while a.bit_length() >= p.bit_length():
        a ^= p << (a.bit_length() - p.bit_length())
    return a


def binary_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, binary_remainder(a, b)
    return a


class BinaryQuotient:
    """Exact arithmetic in F2[X]/(p), with independently tabulated squaring.

    Squaring is F2-linear.  We compute the images of the basis vectors
    1,X,...,X^(n-1) by elementary modular shifts, then tabulate each group
    of eight basis vectors.  No external finite-field implementation is
    used, and no assumption of irreducibility is needed by the arithmetic.
    """

    def __init__(self, modulus: int, n: int):
        require(type(n) is int and n >= 2, "Invalid quotient degree")
        require(type(modulus) is int and modulus.bit_length() == n + 1,
                "Modulus has wrong degree")
        require(modulus & 1 == 1, "Modulus has zero constant coefficient")
        self.p, self.n = modulus, n
        self.byte_length = (n + 7) // 8
        basis = []
        current = 1
        for _ in range(n):
            basis.append(current)
            current <<= 2
            current = binary_remainder(current, modulus)
        self.square_tables = []
        for start in range(0, n, 8):
            images = basis[start:start + 8] + [0] * max(0, start + 8 - n)
            table = [0] * 256
            for value in range(1, 256):
                bit = value & -value
                table[value] = table[value ^ bit] ^ images[bit.bit_length() - 1]
            self.square_tables.append(table)

    def square(self, a: int) -> int:
        result = 0
        for table, value in zip(self.square_tables,
                                a.to_bytes(self.byte_length, "little")):
            result ^= table[value]
        return result

    def multiply(self, a: int, b: int) -> int:
        result = 0
        while b:
            bit = b & -b
            result ^= a << (bit.bit_length() - 1)
            b ^= bit
        return binary_remainder(result, self.p)

    def frobenius(self, a: int, exponent: int) -> int:
        for _ in range(exponent):
            a = self.square(a)
        return a

    def prove_irreducible(self) -> None:
        """Rabin criterion: X^(2^n)=X, and the prime-divisor gcd checks."""
        checkpoints = {self.n // p for p in prime_divisors(self.n)}
        value = 2  # the residue of X
        for exponent in range(1, self.n + 1):
            value = self.square(value)
            if exponent in checkpoints:
                require(binary_gcd(self.p, value ^ 2) == 1,
                        f"Reducible modulus in degree {self.n}: gcd checkpoint {exponent}")
        require(value == 2, f"Rabin final Frobenius identity fails in degree {self.n}")


def independent_binary_vectors(vectors: list[int]) -> bool:
    """Binary Gaussian elimination, independent of the archived subset-sum check."""
    pivots = {}
    for vector in vectors:
        remainder = vector
        while remainder:
            pivot = remainder.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = remainder
                break
            remainder ^= pivots[pivot]
        if remainder == 0:
            return False
    return True


def parse_hex(text: str, label: str) -> int:
    require(isinstance(text, str) and text.startswith("0x"), f"{label}: expected hex string")
    try:
        value = int(text, 16)
    except ValueError as exc:
        raise VerificationError(f"{label}: malformed hexadecimal integer") from exc
    require(value >= 0, f"{label}: negative polynomial encoding")
    return value


def check_certificate(row: dict, quotient: BinaryQuotient) -> int:
    n, t = row["n"], row["t"]
    root_t = row.get("root_t", t)
    require(type(n) is int and type(t) is int and n % 2 == 1 and 2 <= t < n,
            "Invalid certificate target")
    require(type(root_t) is int and root_t in (t, n + 1 - t), "Invalid certificate index")
    require(quotient.n == n and quotient.p == parse_hex(row["modulus"], "modulus"),
            "Certificate supplied with wrong quotient")
    c = parse_hex(row["coefficient_c"], "coefficient_c")
    require(0 < c < 1 << n, "Coefficient c is zero or is not reduced")
    raw_roots = row["kernel_basis"]
    require(isinstance(raw_roots, list) and len(raw_roots) >= 3,
            "Fewer than three supplied roots")
    roots = [parse_hex(z, "kernel_basis entry") for z in raw_roots]
    require(all(0 <= z < 1 << n for z in roots), "Root is not reduced modulo p")
    require(independent_binary_vectors(roots), "Supplied roots are linearly dependent")
    for index, z in enumerate(roots):
        left = quotient.square(z) ^ z
        right = quotient.multiply(c, quotient.frobenius(z, root_t))
        require(left == right,
                f"Original root equation fails for (n,t)=({n},{t}), root {index + 1}")
    return len(roots)


def self_test() -> dict:
    """Small positive check and six concrete rejection checks."""
    good = {"n": 7, "t": 3, "modulus": "0x83", "coefficient_c": "0x1",
            "kernel_basis": ["0x14", "0x16", "0x12"]}
    field = BinaryQuotient(0x83, 7)
    field.prove_irreducible()
    require(check_certificate(good, field) == 3, "Positive self-test failed")
    rejected = []

    def expect_failure(name, fn):
        try:
            fn()
        except VerificationError:
            rejected.append(name)
        else:
            raise VerificationError("Negative self-test was accepted: " + name)

    corrupt = dict(good, kernel_basis=["0x15", "0x16", "0x12"])
    dependent = dict(good, kernel_basis=["0x14", "0x16", "0x2"])
    zero_c = dict(good, coefficient_c="0x0")
    expect_failure("corrupted_root", lambda: check_certificate(corrupt, field))
    expect_failure("dependent_roots", lambda: check_certificate(dependent, field))
    expect_failure("zero_coefficient", lambda: check_certificate(zero_c, field))
    expect_failure("reducible_modulus", lambda: BinaryQuotient(0x81, 7).prove_irreducible())
    expect_failure("duplicate_key", lambda: check_coverage([good, good], {(7, 3)}, "self-test"))
    expect_failure("missing_key", lambda: check_coverage([], {(7, 3)}, "self-test"))
    return {"positive_certificate": {"n": 7, "t": 3}, "rejections_checked": rejected}


def check_all_certificates(rebuilt: dict) -> tuple[dict, int, int]:
    files = {"prime": "data/prime/certificates.jsonl",
             "composite": "data/composite/certificates.jsonl",
             "example": "data/noncoprime/noncoprime_family.jsonl"}
    groups = defaultdict(list)
    statistics = {}
    distinct_targets = set()
    for category, filename in files.items():
        rows = read_jsonl(ROOT / filename)
        targets = {tuple(pair) for pair in rebuilt[category]["certificate_pairs"]}
        check_coverage(rows, targets, category)
        statistics[category] = {
            "records": len(rows), "root_equations": 0,
            "degree_count": len({row["n"] for row in rows}),
            "maximum_degree": max(row["n"] for row in rows),
            "basis_length_counts": dict(sorted(Counter(len(row["kernel_basis"]) for row in rows).items())),
            "reflected_certificates": sum(row.get("root_t", row["t"]) != row["t"] for row in rows),
        }
        for row in rows:
            n = row["n"]
            p = parse_hex(row["modulus"], "modulus")
            groups[n, p].append((category, row))
            distinct_targets.add((n, row["t"]))

    checked_records = 0
    for field_number, ((n, p), rows) in enumerate(sorted(groups.items()), 1):
        field = BinaryQuotient(p, n)
        field.prove_irreducible()
        for category, row in rows:
            statistics[category]["root_equations"] += check_certificate(row, field)
            checked_records += 1
        # Only one squaring table is retained at a time.
        del field
        if field_number % 25 == 0 or field_number == len(groups):
            print(f"Checked {field_number}/{len(groups)} moduli; "
                  f"{checked_records} certificate records", flush=True)
    return statistics, len(groups), len(distinct_targets)


def write_tex_statistics(report: dict, path: Path) -> None:
    stats = report["certificate_checks"]
    p, c, e = stats["prime"], stats["composite"], stats["example"]
    values = {
        "PrimeCertificateCount": p["records"],
        "PrimeCertificateDegreeCount": p["degree_count"],
        "PrimeCertificateMaxDegree": p["maximum_degree"],
        "PrimeRootEquationCount": p["root_equations"],
        "CompositeCertificateCount": c["records"],
        "CompositeCertificateDegreeCount": c["degree_count"],
        "CompositeCertificateMaxDegree": c["maximum_degree"],
        "CompositeRootEquationCount": c["root_equations"],
        "MainCertificateCount": p["records"] + c["records"],
        "MainRootEquationCount": p["root_equations"] + c["root_equations"],
        "ExampleCertificateCount": e["records"],
        "ExampleRootEquationCount": e["root_equations"],
        "ExampleCertificateMaxDegree": e["maximum_degree"],
        "DistinctFieldModulusCount": report["distinct_field_moduli_checked"],
    }
    text = "% Generated only after a complete successful exact verification.\n"
    text += "% Input manifest SHA-256: " + report["data_manifest_sha256"] + "\n"
    text += "".join(f"\\newcommand{{\\{name}}}{{{value}}}\n" for name, value in values.items())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run only the small rejection checks")
    parser.add_argument("--write-tex-stats", action="store_true",
                        help="write paper/verification_stats.tex after complete success")
    parser.add_argument("--report", type=Path,
                        default=ROOT / "verification/python_summary.json")
    args = parser.parse_args()
    started = time.monotonic()
    if args.self_test:
        self_test_result = self_test()
        print(json.dumps({"status": "self_test_passed", **self_test_result}, indent=2))
        return 0

    report_path = args.report.resolve()
    report_path.parent.mkdir(parents=True, exist_ok=True)
    # A new run never leaves an older success report at the output location.
    report_path.write_text(json.dumps({"status": "running"}) + "\n", encoding="utf-8")
    try:
        self_test_result = self_test()
        fingerprints = check_input_fingerprints()
        print("Reconstructing prime and composite reductions using exact integers...", flush=True)
        rebuilt = build_manifest()
        all_degree_scope, all_degree_statistics = all_degree_composite_scope()
        require(all_degree_scope == {tuple(pair) for pair in rebuilt["composite"]["candidates"]},
                "All-degree composite scope disagrees with shape/CRT reconstruction")
        stored = json.loads((ROOT / "data/reduction_manifest.json").read_text(encoding="utf-8"))
        require(stored == rebuilt, "Reconstructed reduction manifest differs from stored manifest")
        targets = json.loads((ROOT / "data/targets.json").read_text(encoding="utf-8"))
        expected_targets = {"schema_version": 1,
                            **{category: rebuilt[category]["certificate_pairs"]
                               for category in ("prime", "composite", "example")}}
        require(targets == expected_targets, "Target manifest differs from fresh reconstruction")
        archived_counts = check_archived_exclusions(rebuilt)
        reduction_summary = summary(rebuilt)
        print(json.dumps(reduction_summary, indent=2), flush=True)
        certificate_stats, field_count, distinct_targets = check_all_certificates(rebuilt)
        report = {
            "status": "all_checks_passed",
            "verified_at_utc": datetime.now(timezone.utc).isoformat(),
            "python_version": platform.python_version(),
            "elapsed_seconds": round(time.monotonic() - started, 6),
            "verification_scope": "Complete reduction reconstruction and every supplied certificate",
            "arithmetic": "Exact integer and binary polynomial arithmetic; no third-party packages",
            "self_test": self_test_result,
            "finite_reductions": reduction_summary,
            "independent_all_degree_scope": all_degree_statistics,
            "archived_analytic_exclusions": archived_counts,
            "certificate_checks": certificate_stats,
            "distinct_field_moduli_checked": field_count,
            "distinct_target_pairs": distinct_targets,
            "total_category_records": sum(item["records"] for item in certificate_stats.values()),
            "total_root_equations": sum(item["root_equations"] for item in certificate_stats.values()),
            "data_manifest_sha256": sha256(ROOT / "data_manifest.json"),
            "input_sha256": fingerprints,
            "verifier_sha256": sha256(Path(__file__).resolve()),
            "finite_reduction_source_sha256": sha256(ROOT / "scripts/finite_reduction.py"),
            "reduction_manifest_sha256": sha256(ROOT / "data/reduction_manifest.json"),
            "kernel_claim": "At least the number of supplied independent roots; exact kernel dimensions are not asserted",
        }
        report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        if args.write_tex_stats:
            write_tex_statistics(report, ROOT / "paper/verification_stats.tex")
        print(json.dumps(report, indent=2, sort_keys=True), flush=True)
        return 0
    except Exception as exc:
        report_path.write_text(json.dumps({"status": "failed", "error": str(exc),
                                          "elapsed_seconds": time.monotonic() - started},
                                         indent=2) + "\n", encoding="utf-8")
        raise


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (VerificationError, ValueError, KeyError, OSError) as exc:
        print(f"VERIFICATION FAILED: {exc}", file=sys.stderr)
        raise SystemExit(1)

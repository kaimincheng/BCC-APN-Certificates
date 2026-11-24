#!/usr/bin/env python3
"""Reconstruct the finite reductions using only exact integer arithmetic.

This implementation is independent of the finite-field witness search.  It
records a specific proved criterion for each analytically excluded pair.
No third-party Python package, numerical approximation, or stored list of
unresolved parameters is needed to reconstruct the result.
"""

from __future__ import annotations

import argparse
import json
from math import comb, gcd, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def primes_below(limit: int) -> list[int]:
    """Return all primes strictly smaller than limit by an integer sieve."""
    sieve = bytearray(b"\x01") * limit
    if limit:
        sieve[0] = 0
    if limit > 1:
        sieve[1] = 0
    for p in range(2, isqrt(max(0, limit - 1)) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return [p for p in range(2, limit) if sieve[p]]


def prime_divisors(n: int) -> list[int]:
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out.append(n)
    return out


def allowed(m: int) -> set[int]:
    return {2, m - 1, (m + 1) // 2}


def normalize(n: int, t: int) -> int:
    return min(t, n - t + 1)


def crt_coprime(a: int, m: int, b: int, n: int) -> int:
    """The residue x mod mn with x=a mod m and x=b mod n."""
    if gcd(m, n) != 1:
        raise ValueError("CRT moduli must be coprime")
    return (a + m * (((b - a) * pow(m, -1, n)) % n)) % (m * n)


def relation(n: int, t: int, u: int, epsilon: int,
             r: int, s: int, criterion: str) -> dict:
    """Make and check a normalized signed relation record."""
    numerator = epsilon * r * u - s
    if numerator % n:
        raise ValueError("Invalid congruence")
    k = numerator // n
    if gcd(gcd(r, s), k) != 1:
        raise ValueError("Relation triple has not been normalized")
    d = gcd(r, s)
    if n % d or gcd(k, d) != 1:
        raise ValueError("Invalid reduced common divisor")
    return {"n": n, "t": t, "t_used": u, "criterion": criterion,
            "epsilon": epsilon, "r": r, "s": s, "k": k, "d": d}


def prime_reduction() -> dict:
    degrees = primes_below(911)[1:]
    candidates = []
    exclusions = []
    survivors = []
    for n in degrees:
        initial = set(range(3, (n - 1) // 2 + 1))
        candidates.extend((n, t) for t in sorted(initial))
        records = {}
        for t in sorted(initial):
            if n >= 4 * t - 2:
                records[t] = {"n": n, "t": t, "t_used": t,
                              "criterion": "direct_curve"}
        for r in range(3, n // 24 + 1):
            if n > 24 * r + 22:
                u = pow(r, -1, n)
                t = normalize(n, u)
                if t in initial and t not in records:
                    records[t] = relation(n, t, u, 1, r, 1,
                                          "positive_inverse_linear")
        for r in range(2, n // 24 + 1):
            for s in range(1, n // 18 + 1):
                if gcd(r, s) != 1 or n <= 24 * r + 18 * s + 22:
                    continue
                for epsilon in (-1, 1):
                    if epsilon == 1 and not (r >= 3 and s < r):
                        continue
                    u = (epsilon * s * pow(r, -1, n)) % n
                    t = normalize(n, u)
                    if t in initial and t not in records:
                        records[t] = relation(n, t, u, epsilon, r, s,
                                              "signed_linear")
        exclusions.extend(records[t] for t in sorted(records))
        survivors.extend((n, t) for t in sorted(initial - records.keys()))
    return {"degrees": degrees, "candidates": candidates,
            "analytic_exclusions": exclusions, "certificate_pairs": survivors}


def composite_candidates() -> tuple[list[int], list[tuple[int, int]], dict]:
    powers = {3: range(2, 6), 5: range(2, 5), 7: range(2, 5),
              11: range(2, 4), 13: range(2, 4), 17: range(2, 4),
              19: range(2, 4), 23: [2], 29: [2], 31: [2], 37: [2],
              41: [2], 43: [2], 47: [2]}
    degrees, pairs = set(), set()
    shape_counts = {"prime_power": 0, "distinct_semiprime": 0, "nine_q": 0}

    def add(n: int, ts) -> None:
        degrees.add(n)
        for t in ts:
            t %= n
            if 2 <= t < n and t not in allowed(n):
                pairs.add((n, normalize(n, t)))

    for p, es in powers.items():
        for e in es:
            n, m = p ** e, p ** (e - 1)
            add(n, (a * m + b for a in range(p) for b in sorted(allowed(m))))
            shape_counts["prime_power"] += 1
    for p in primes_below(42):
        if p < 5:
            continue
        qmax = 66 * p + 22 if p <= 19 else (20 * p + 22) // (p - 22)
        for q in primes_below(qmax + 1):
            if q <= p:
                continue
            add(p * q, (crt_coprime(a, p, b, q)
                        for a in sorted(allowed(p)) for b in sorted(allowed(q))))
            shape_counts["distinct_semiprime"] += 1
    for q in primes_below(74):
        if q < 5:
            continue
        add(9 * q, (crt_coprime(a, 9, b, q)
                    for a in sorted(allowed(9)) for b in sorted(allowed(q))))
        shape_counts["nine_q"] += 1

    # Check every maximal proper subfield degree, not just the CRT moduli.
    for n, t in pairs:
        for p in prime_divisors(n):
            if t % (n // p) not in allowed(n // p):
                raise ValueError("A candidate violates a proper subfield restriction")
    return sorted(degrees), sorted(pairs), shape_counts


def all_degree_composite_scope() -> tuple[set[tuple[int, int]], dict]:
    """Independent scope reconstruction from every bounded odd composite n.

    This does not use the table of prime powers, the list of permitted
    factorization shapes, or CRT.  Only the proved numerical exclusions
    and direct residue checks on every maximal proper subfield are used.
    To avoid scanning irrelevant integers t, we enumerate the three
    allowed residue classes for the largest proper subfield first.
    """
    scope = set()
    counts = {"odd_composite_degrees_examined": 0, "divisor_lift_exclusions": 0,
              "prime_power_vector_exclusions": 0, "semiprime_vector_exclusions": 0}
    for n in range(9, 24245, 2):
        ps = prime_divisors(n)
        if ps == [n]:
            continue
        counts["odd_composite_degrees_examined"] += 1
        if any(n // p > 66 * p + 22 for p in ps):
            counts["divisor_lift_exclusions"] += 1
            continue
        if len(ps) == 1 and (ps[0] - 18) * (n // ps[0]) > 33 * ps[0] - 11:
            counts["prime_power_vector_exclusions"] += 1
            continue
        if len(ps) == 2 and ps[0] * ps[1] == n:
            p, q = ps
            if (p - 22) * q > 20 * p + 22:
                counts["semiprime_vector_exclusions"] += 1
                continue
        maximal_degrees = [n // p for p in ps]
        m = max(maximal_degrees)
        for residue in allowed(m):
            for lift in range(n // m):
                t = residue + lift * m
                if not 3 <= t <= (n - 1) // 2 or t in allowed(n):
                    continue
                if all(t % degree in allowed(degree) for degree in maximal_degrees):
                    scope.add((n, t))
    counts["candidate_pairs"] = len(scope)
    counts["nonempty_degrees"] = len({n for n, t in scope})
    return scope, counts


def betti_bound(name: str, r: int, s: int, epsilon: int) -> int:
    if name == "cubic":
        N = 4 * r + 3 * s + 4
        return comb(N - 1, r) * 4 ** N
    if name == "compact":
        degree = 2 ** (r + s) if epsilon == -1 else 2 ** r + 2 ** s - 1
        return comb(r + 3, 3) * (max(degree, r + 8) + 1) ** (r + 4)
    if name == "quadratic":
        N = 5 * r + 3 * s + 7
        return comb(N - 1, r) * 3 ** N
    if name == "positive_inverse":
        if epsilon != 1 or s != 1:
            raise ValueError("Positive inverse bound outside its range")
        return comb(4 * r + 3, r) * 4 ** (4 * r + 4)
    raise ValueError("Unknown Betti bound: " + name)


def passing_bound(n: int, r: int, s: int,
                  epsilon: int, quadratic: bool) -> str | None:
    d = gcd(r, s)
    # If B >= 2**L, then B-1 >= 2**(L-1).  These integer lower
    # bounds only reject impossible tests; acceptance always uses B itself.
    choices = [("cubic", 8 * r + 6 * s + 8),
               ("compact", (r + s) * (r + 4) if epsilon == -1
                else r * (r + 4))]
    if epsilon == 1 and s == 1:
        choices.append(("positive_inverse", 8 * r + 8))
    if quadratic:
        # 3**2 > 2**3 implies 3**N >= 2**floor(3N/2).
        choices.append(("quadratic", 3 * (5 * r + 3 * s + 7) // 2))
    for name, lower_exponent in choices:
        if 2 * d * (lower_exponent - 1) >= n:
            continue
        B = betti_bound(name, r, s, epsilon)
        if (B - 1) ** (2 * d) < (1 << n):
            return name
    return None


def composite_exclusion(n: int, t: int, quadratic: bool) -> dict | None:
    if n >= 4 * t - 2:
        return {"n": n, "t": t, "t_used": t, "criterion": "direct_curve"}
    # For every displayed explicit bound, B-1 >= 2**(6r).  A passing
    # test therefore needs n > 12dr.  Every passing negative s is <n,
    # so only its least positive residue needs consideration.  A relation
    # triple with common factor reduces to a smaller r already searched.
    for r in range(2, n // 12 + 1):
        for u in (t, n - t + 1):
            for epsilon in (-1, 1):
                s = (epsilon * r * u) % n
                if not s or (epsilon == 1 and not (r >= 3 and s < r)):
                    continue
                k = (epsilon * r * u - s) // n
                if gcd(gcd(r, s), k) != 1:
                    continue
                name = passing_bound(n, r, s, epsilon, quadratic)
                if name is not None:
                    record = relation(n, t, u, epsilon, r, s, "explicit_betti")
                    record["bound"] = name
                    return record
    return None


def check_exclusion(record: dict) -> None:
    """Independently check every hypothesis of a recorded exclusion."""
    n, t, u = record["n"], record["t"], record["t_used"]
    if n < 3 or n % 2 != 1 or not 3 <= t <= (n - 1) // 2:
        raise ValueError("Invalid normalized target")
    if u not in (t, n - t + 1):
        raise ValueError("Invalid reflection")
    criterion = record["criterion"]
    if criterion == "direct_curve":
        if u < 3 or n < 4 * u - 2:
            raise ValueError("Direct curve criterion fails")
        return
    epsilon, r, s = record["epsilon"], record["r"], record["s"]
    if epsilon not in (-1, 1) or s < 1:
        raise ValueError("Invalid sign or s")
    if (epsilon == -1 and r < 2) or (epsilon == 1 and not (r >= 3 and s < r)):
        raise ValueError("Cover rank or sign hypotheses fail")
    k, d = record["k"], record["d"]
    if epsilon * r * u - s != k * n or gcd(gcd(r, s), k) != 1:
        raise ValueError("Invalid primitive relation triple")
    if d != gcd(r, s) or n % d or d % 2 != 1:
        raise ValueError("Invalid gcd parameter")
    r0, s0, n0 = r // d, s // d, n // d
    if (gcd(k, d) != 1 or gcd(r0, s0) != 1 or gcd(k, r0) != 1
            or gcd(n0, r0) != 1 or n0 < r0):
        raise ValueError("Reduced gcd or trace threshold fails")
    if criterion == "signed_linear":
        if d != 1 or not n > 24 * r + 18 * s + 22:
            raise ValueError("Primitive linear criterion fails")
    elif criterion == "positive_inverse_linear":
        if epsilon != 1 or s != 1 or not n > 24 * r + 22:
            raise ValueError("Positive inverse linear criterion fails")
    elif criterion == "explicit_betti":
        B = betti_bound(record["bound"], r, s, epsilon)
        if not (B - 1) ** (2 * d) < (1 << n):
            raise ValueError("Exact Betti inequality fails")
    else:
        raise ValueError("Unknown exclusion criterion")


def build_manifest() -> dict:
    prime = prime_reduction()
    degrees, candidates, counts = composite_candidates()
    records, before_quadratic, survivors = [], [], []
    for n, t in candidates:
        record = composite_exclusion(n, t, quadratic=False)
        if record is None:
            before_quadratic.append((n, t))
            record = composite_exclusion(n, t, quadratic=True)
        if record is None:
            survivors.append((n, t))
        else:
            records.append(record)
    for record in prime["analytic_exclusions"] + records:
        check_exclusion(record)
    composite = {"degrees": degrees, "degree_shape_counts": counts,
                 "candidates": candidates, "analytic_exclusions": records,
                 "pre_quadratic_certificate_pairs": before_quadratic,
                 "certificate_pairs": survivors}
    example = {"certificate_pairs": [(9 * k, 3 * k - 1) for k in range(3, 40, 2)]}
    result = {"schema_version": 1, "prime": prime,
              "composite": composite, "example": example}
    # Ensure JSON roundtrips have a canonical representation (lists, not tuples).
    return json.loads(json.dumps(result))


def summary(manifest: dict) -> dict:
    out = {}
    for category in ("prime", "composite", "example"):
        part = manifest[category]
        targets = part["certificate_pairs"]
        item = {"certificate_count": len(targets),
                "certificate_degree_count": len({n for n, t in targets}),
                "maximum_certificate_degree": max(n for n, t in targets)}
        if "candidates" in part:
            item.update({"candidate_count": len(part["candidates"]),
                         "candidate_degree_count": len({n for n, t in part["candidates"]}),
                         "analytic_exclusion_count": len(part["analytic_exclusions"]),
                         "maximum_candidate_degree": max(n for n, t in part["candidates"]),
                         "listed_degree_count": len(part["degrees"])})
        out[category] = item
    out["composite"]["pre_quadratic_certificate_count"] = len(
        manifest["composite"]["pre_quadratic_certificate_pairs"])
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="write data/reduction_manifest.json and targets.json")
    args = parser.parse_args()
    manifest = build_manifest()
    if args.write:
        (ROOT / "data").mkdir(exist_ok=True)
        path = ROOT / "data" / "reduction_manifest.json"
        path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        targets = {"schema_version": 1}
        targets.update({key: manifest[key]["certificate_pairs"]
                        for key in ("prime", "composite", "example")})
        (ROOT / "data" / "targets.json").write_text(
            json.dumps(targets, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary(manifest), indent=2))


if __name__ == "__main__":
    main()

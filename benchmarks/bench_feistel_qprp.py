"""Benchmark / exploration tables for feistel-qprp-lab.

Run: python3 benchmarks/bench_feistel_qprp.py
All numbers are exact fractions unless marked float.  Runtime is
dominated by the q=4 transcript DP at b=2.
"""

import sys
import time
from fractions import Fraction
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from feistel_qprp_lab import (  # noqa: E402
    adaptive_two_query_advantage,
    collision_probability,
    derivative_collision_analytic,
    derivative_collision_probability,
    min_half_bits_for_bound,
    nonadaptive_advantage,
    paper_bound_qprp,
    paper_bound_qsprp,
    permutation_distribution_b1,
    random_function_simon_expected,
    random_perm_derivative_collision,
    random_perm_distribution,
    random_perm_simon_expected,
    simon_expected_probabilities,
    transcript_distribution,
    tv_distance,
)

TABLE_NO = 0


def table(title):
    global TABLE_NO
    TABLE_NO += 1
    print(f"\n== Bang {TABLE_NO}: {title} ==", flush=True)


def fmt(fr):
    return f"{fr} (~{float(fr):.4f})"


def main():
    start = time.time()

    table("b=1: phan bo hoan vi toan phan theo so vong")
    uniform = {tuple((x // 2, x % 2) for x in perm): Fraction(1, 24)
               for perm in permutations(range(4))}
    for r in range(1, 7):
        dist = permutation_distribution_b1(r)
        print(f"r={r} support={len(dist)}/24 TV={fmt(tv_distance(dist, uniform))} "
              f"maxP={fmt(max(dist.values()))}")

    for b, q in ((2, 2), (3, 2), (2, 3), (2, 4)):
        table(f"TV transcript co dien b={b} q={q} truy van thuan")
        queries = [("F", (i, 0)) for i in range(q)]
        for r in range(1, 7):
            print(f"r={r} TV={fmt(nonadaptive_advantage(b, r, queries))}")

    table("TV truy van hon hop / nguoc, b=2")
    for name, queries in (
            ("F+I", [("F", (0, 0)), ("I", (0, 0))]),
            ("F+F+I", [("F", (0, 0)), ("F", (1, 0)), ("I", (0, 0))]),
            ("I+I", [("I", (0, 0)), ("I", (1, 0))])):
        row = [str(nonadaptive_advantage(2, r, queries)) for r in range(1, 7)]
        print(name, row)

    table("Advantage thich ung 2 truy van toi uu, b=2 (so voi khong thich ung)")
    queries = [("F", (0, 0)), ("F", (1, 0))]
    for r in range(1, 7):
        print(f"r={r} F->F={fmt(adaptive_two_query_advantage(2, r))} "
              f"F->I={fmt(adaptive_two_query_advantage(2, r, second_direction='I'))} "
              f"nonadapt={fmt(nonadaptive_advantage(2, r, queries))}")

    table("Xac suat va cham dao ham g(0)=g(1), b=2, theo vong")
    print(f"random perm baseline: {fmt(random_perm_derivative_collision(2))}")
    print("random function baseline: 1/4")
    for r in range(1, 7):
        print(f"r={r} P={fmt(derivative_collision_probability(2, r, 1))}")

    table("Va cham dao ham giai tich r=3,4 cho b lon hon")
    for b in (2, 3, 4, 5, 6, 8):
        # r=4 analytic enumerates f2 on <=4 points: keep b <= 4 there;
        # random-perm baseline enumerates left halves: keep b <= 5
        r4 = fmt(derivative_collision_analytic(b, 4, 1)) if b <= 4 else "-"
        rp = fmt(random_perm_derivative_collision(b)) if b <= 5 else "-"
        print(f"b={b} r=3: {fmt(derivative_collision_analytic(b, 3, 1))} "
              f"r=4: {r4} RP: {rp}")

    table("Simon: E[P(y=0)] dao ham 3 vong vs baseline")
    for b in (2, 3, 4, 5):
        print(f"b={b} Feistel={fmt(simon_expected_probabilities(b)[0])} "
              f"random-func={fmt(random_function_simon_expected(b)[0])} "
              f"random-perm={fmt(random_perm_simon_expected(b)[0])}")

    table("P(g dung 2-to-1) va P(s1=0) cho dao ham 3 vong")
    for b in (2, 3, 4, 5, 6):
        n = 1 << b
        p = Fraction(n - 1, n)
        for i in range(n // 2):
            p *= Fraction(n - i, n)
        print(f"b={b} P(2-to-1)={fmt(p)} P(s1=0)=1/{n}")

    table("Va cham nua trai hai truy van (0,0),(1,0)")
    for b in (2, 3):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        rp = random_perm_distribution(b, queries)
        print(f"b={b} random-perm={fmt(collision_probability(rp, 0, 1))}")
        for r in range(1, 7):
            dist = transcript_distribution(b, r, queries)
            print(f"  r={r} P={fmt(collision_probability(dist, 0, 1))}")

    table("Can loi the cua bai bao (float): 4 vong qPRP / 5 vong qSPRP")
    for b in (32, 64, 128):
        for q in (1, 100, 10000):
            print(f"b={b} q={q} qPRP<={paper_bound_qprp(b, q):.3e} "
                  f"qSPRP<={paper_bound_qsprp(b, q):.3e}")

    table("b toi thieu de can cua bai bao < 1 va < 1/2")
    for q in (1, 10, 100, 1000, 1000000):
        print(f"q={q} qPRP: b>={min_half_bits_for_bound(q, 1.0)}/"
              f"{min_half_bits_for_bound(q, 0.5)} "
              f"qSPRP: b>={min_half_bits_for_bound(q, 1.0, True)}/"
              f"{min_half_bits_for_bound(q, 0.5, True)}")

    table("Ti le TV q=2 khi them vong (b=1,2,3)")
    queries = [("F", (0, 0)), ("F", (1, 0))]
    for b in (1, 2, 3):
        tvs = [nonadaptive_advantage(b, r, queries) for r in range(1, 7)]
        ratios = [f"{float(tvs[i + 1] / tvs[i]):.3f}" for i in range(5)]
        print(f"b={b} TV={[str(t) for t in tvs]} ratios={ratios}")

    print(f"\nTong thoi gian: {time.time() - start:.1f} giay, {TABLE_NO} bang")


if __name__ == "__main__":
    main()

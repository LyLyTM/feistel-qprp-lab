"""Exact small-case laboratory for the Luby-Rackoff Feistel construction.

Motivated by Ritam Bhaumik, "4-round (resp. 5-round) Luby-Rackoff
Construction is--indeed--a qPRP (resp. qSPRP)" (arXiv:2612.31358,
submitted 18 Dec 2026): four balanced Feistel rounds suffice for
adaptive quantum PRP security (advantage at most
1000 (q+1)^3 / 2^(b/2) for b-bit halves and q forward superposition
queries) and five rounds for quantum strong PRP security (advantage
at most 104 q^2 / 2^(b/2)); both round counts are optimal, so
superposition access costs exactly one extra round in each model.

This lab does NOT reproduce the quantum proof.  It computes, exactly
(with fractions.Fraction) and at tiny half-block sizes b = 1, 2, 3,
the quantities that surround the theorem:

* the exact distribution of classical query transcripts (forward,
  inverse, or mixed) of an r-round Feistel network with independent
  uniform round functions, by dynamic programming over the joint
  state of all queries round by round;
* total-variation distance to a uniformly random permutation, i.e.
  the exact advantage of the best non-adaptive classical
  distinguisher for a fixed query set, plus the exact optimal
  two-query adaptive advantage;
* the Simon-type derivative statistic behind the known quantum
  attacks on 3 rounds (Kuwakado-Morii): for
  g(x) = L_r(x, 0) xor L_r(x, 1) the exact period/collision
  probabilities for r = 1..6 and the exact expected Simon sampling
  distribution, compared with random-function and
  random-permutation baselines;
* where the paper's advantage bounds become non-vacuous.

Everything uses only the standard library.  A half-block value is an
int in range(2**b); a block is a pair (L, R).  One Feistel round with
round function f is (L, R) -> (R, L xor f(R)).
"""

from collections import Counter
from functools import lru_cache
from math import factorial
from fractions import Fraction
from itertools import product

__all__ = [
    "feistel",
    "feistel_inverse",
    "all_round_functions",
    "transcript_distribution",
    "random_perm_distribution",
    "tv_distance",
    "nonadaptive_advantage",
    "adaptive_two_query_advantage",
    "permutation_distribution_b1",
    "derivative_values",
    "derivative_collision_probability",
    "derivative_collision_analytic",
    "simon_sample_distribution",
    "simon_expected_probabilities",
    "random_function_simon_expected",
    "random_perm_derivative_collision",
    "random_perm_simon_expected",
    "paper_bound_qprp",
    "paper_bound_qsprp",
    "min_half_bits_for_bound",
    "collision_probability",
]


def _check_block(b, block):
    n = 1 << b
    L, R = block
    if not (0 <= L < n and 0 <= R < n):
        raise ValueError(f"block {block} out of range for b={b}")


def feistel(block, round_functions):
    """Apply an r-round balanced Feistel network.

    round_functions[i] is a tuple/list f with f[x] in range(N).
    """
    L, R = block
    for f in round_functions:
        L, R = R, L ^ f[R]
    return (L, R)


def feistel_inverse(block, round_functions):
    """Invert feistel(block, round_functions)."""
    L, R = block
    for f in reversed(round_functions):
        # forward round was (l, r) -> (r, l ^ f(r)); so l = R ^ f(L), r = L
        L, R = R ^ f[L], L
    return (L, R)


def all_round_functions(b):
    """All functions {0..2^b-1} -> {0..2^b-1} as tuples."""
    n = 1 << b
    return list(product(range(n), repeat=n))


def transcript_distribution(b, r, queries):
    return _transcript_distribution_cached(b, r, tuple(queries))


@lru_cache(maxsize=None)
def _transcript_distribution_cached(b, r, queries):
    """Exact distribution of answers to a fixed set of queries.

    queries is a list of (direction, block) with direction 'F'
    (forward: answer p(block)) or 'I' (inverse: answer p^-1(block)).
    Returns a dict mapping the tuple of answer blocks to a Fraction
    probability, over independent uniform round functions.

    DP over rounds i = 1..r over the joint state of all query
    chains.  A forward query chain starts at its block; an inverse
    query chain starts at its unknown answer v (enumerated over all
    blocks) and is constrained to end at its block, which correctly
    shares round functions between forward and inverse queries.
    At each round we branch over all assignments of f_i on the
    points actually queried, which is exact because unqueried
    values are irrelevant.
    """
    n = 1 << b
    for direction, block in queries:
        if direction not in ("F", "I"):
            raise ValueError(direction)
        _check_block(b, block)
    # A forward query is a chain starting at its block; an inverse
    # query (answer v with p(v) = block) is a chain starting at the
    # unknown v, enumerated over all blocks, with final state
    # constrained to equal block.  The weight of paths with a given
    # v equals Prob[p(v) = block and forward answers], because the
    # branch weights below are exactly the probabilities of the
    # queried round-function values.  Summing over v gives 1.
    #
    # Integer weights: a branch querying k points has probability
    # n^-k; scale by n^q per round so weights stay integral, then
    # divide by n^(r q) at the end.  Blocks are encoded as ints
    # (L << b) | R inside the DP.
    q = len(queries)
    blocks = list(range(n * n))
    inverse_positions = [i for i, (d, _) in enumerate(queries) if d == "I"]
    inverse_blocks = [queries[i][1] for i in inverse_positions]
    # state key: (current encoded states tuple, tuple of inverse answers)
    weighted = {}
    for vs in product(blocks, repeat=len(inverse_positions)):
        # distinct inverse blocks need distinct answers and vice versa
        if len(set(vs)) != len(set(inverse_blocks)):
            continue
        if any((vs[i] == vs[j]) != (inverse_blocks[i] == inverse_blocks[j])
               for i in range(len(vs)) for j in range(len(vs))):
            continue
        starts = []
        v_iter = iter(vs)
        for direction, block in queries:
            if direction == "F":
                starts.append((block[0] << b) | block[1])
            else:
                starts.append(next(v_iter))
        key = (tuple(starts), vs)
        weighted[key] = weighted.get(key, 0) + 1
    for _round in range(r):
        new = {}
        for (state, vs), weight in weighted.items():
            for nxt, multiplier in _transitions(b, state):
                key = (nxt, vs)
                new[key] = new.get(key, 0) + weight * multiplier
        weighted = new
    denom = n ** (r * q)
    result = {}
    for (state, vs), weight in weighted.items():
        answers = []
        v_iter = iter(vs)
        ok = True
        for (direction, block), final in zip(queries, state):
            if direction == "F":
                answers.append((final >> b, final & (n - 1)))
            else:
                if final != ((block[0] << b) | block[1]):
                    ok = False
                    break
                v = next(v_iter)
                answers.append((v >> b, v & (n - 1)))
        if not ok:
            continue
        key = tuple(answers)
        result[key] = result.get(key, Fraction(0)) + Fraction(weight, denom)
    assert sum(result.values()) == 1
    return result


@lru_cache(maxsize=None)
def _transitions(b, state):
    """All one-round successors of an encoded joint state.

    Returns tuple of (next_state, multiplier) where multiplier is
    n^(q-k), k = number of distinct round-function points queried,
    so that branch probability = multiplier / n^q.
    """
    n = 1 << b
    mask = n - 1
    points = sorted({s & mask for s in state})
    index = {p: i for i, p in enumerate(points)}
    multiplier = n ** (len(state) - len(points))
    out = {}
    for values in product(range(n), repeat=len(points)):
        nxt = tuple(((s & mask) << b) | ((s >> b) ^ values[index[s & mask]])
                    for s in state)
        out[nxt] = out.get(nxt, 0) + multiplier
    return tuple(out.items())


def random_perm_distribution(b, queries):
    return _random_perm_distribution_cached(b, tuple(queries))


@lru_cache(maxsize=None)
def _random_perm_distribution_cached(b, queries):
    """Exact answer distribution for a uniformly random permutation.

    Forward query (x) fixes p(x) = answer; inverse query (y) fixes
    p(answer) = y.  Answers are uniform over tuples consistent with
    a partial bijection extending all constraints.
    """
    n = 1 << b
    m = n * n
    blocks = [(L, R) for L in range(n) for R in range(n)]
    results = {}

    def rec(i, used_in, used_out, answers):
        if i == len(queries):
            # weight = number of permutations extending the partial
            # bijection determined by the answers; tuples that force
            # later answers determine fewer pairs and are likelier
            key = tuple(answers)
            results[key] = results.get(key, 0) + factorial(m - len(used_in))
            return
        direction, block = queries[i]
        if direction == "F":
            if block in used_in:
                # repeated forward query: answer forced
                answers.append(used_in[block])
                rec(i + 1, used_in, used_out, answers)
                answers.pop()
                return
            for out in blocks:
                if out in used_out:
                    continue
                used_in[block] = out
                used_out[out] = block
                answers.append(out)
                rec(i + 1, used_in, used_out, answers)
                answers.pop()
                del used_in[block]
                del used_out[out]
        else:
            if block in used_out:
                answers.append(used_out[block])
                rec(i + 1, used_in, used_out, answers)
                answers.pop()
                return
            for inp in blocks:
                if inp in used_in:
                    continue
                used_in[inp] = block
                used_out[block] = inp
                answers.append(inp)
                rec(i + 1, used_in, used_out, answers)
                answers.pop()
                del used_in[inp]
                del used_out[block]

    rec(0, {}, {}, [])
    total = sum(results.values())
    assert total > 0
    return {k: Fraction(v, total) for k, v in results.items()}


def tv_distance(dist_a, dist_b):
    """Total variation distance (1/2 L1) between two distributions."""
    keys = set(dist_a) | set(dist_b)
    return sum(abs(dist_a.get(k, Fraction(0)) - dist_b.get(k, Fraction(0)))
               for k in keys) / 2


def nonadaptive_advantage(b, r, queries):
    """Exact best non-adaptive distinguishing advantage for fixed queries."""
    return tv_distance(transcript_distribution(b, r, queries),
                       random_perm_distribution(b, queries))


def adaptive_two_query_advantage(b, r, first=("F", (0, 0)),
                                 second_direction="F"):
    """Exact optimal advantage of an adaptive two-query distinguisher.

    The first query is fixed; after seeing its answer y the adversary
    chooses the second query (any block, in the given direction)
    optimally, then decides.  Advantage =
        (1/2) * sum_y max_x sum_z |P_F(y, z) - P_R(y, z)|
    where x ranges over second-query blocks.  Repeating the first
    query is allowed but never helps.
    """
    n = 1 << b
    blocks = [(L, R) for L in range(n) for R in range(n)]
    # joint distributions per second-query choice
    joints = []
    for block in blocks:
        queries = [first, (second_direction, block)]
        joints.append((transcript_distribution(b, r, queries),
                       random_perm_distribution(b, queries)))
    total = Fraction(0)
    for y in blocks:
        best = Fraction(0)
        for dist_f, dist_r in joints:
            s = sum(abs(dist_f.get((y, z), Fraction(0))
                        - dist_r.get((y, z), Fraction(0)))
                    for z in blocks)
            if s > best:
                best = s
        total += best
    return total / 2


def permutation_distribution_b1(r):
    """Exact distribution over permutations of 4 blocks for b = 1.

    Enumerates all tuples of round functions.  Returns dict mapping
    the image tuple (p(0,0), p(0,1), p(1,0), p(1,1)) to Fraction.
    """
    funcs = all_round_functions(1)
    blocks = [(0, 0), (0, 1), (1, 0), (1, 1)]
    counts = Counter()
    for tup in product(funcs, repeat=r):
        counts[tuple(feistel(blk, tup) for blk in blocks)] += 1
    total = sum(counts.values())
    return {k: Fraction(v, total) for k, v in counts.items()}


def derivative_values(b, r, round_functions, c0=0, c1=1):
    """g(x) = L_r(x, c0) xor L_r(x, c1) for x in range(2^b)."""
    return tuple(
        feistel((x, c0), round_functions)[0]
        ^ feistel((x, c1), round_functions)[0]
        for x in range(1 << b)
    )


def derivative_collision_probability(b, r, s):
    """Exact Prob[g(x) = g(x xor s)] for a fixed x (take x = 0), s != 0,
    via the transcript DP on the four queries
    (0,0), (0,1), (s,0), (s,1).  Feasible for b <= 2 (and b = 3,
    small r); see derivative_collision_analytic for r <= 4, any b.
    """
    if s == 0:
        return Fraction(1)
    queries = [("F", (0, 0)), ("F", (0, 1)), ("F", (s, 0)), ("F", (s, 1))]
    dist = transcript_distribution(b, r, queries)
    prob = Fraction(0)
    for (a, bb, c, d), p in dist.items():
        if (a[0] ^ bb[0]) == (c[0] ^ d[0]):
            prob += p
    return prob


def derivative_collision_analytic(b, r, s):
    """Exact Prob[g(0) = g(s)] for r <= 4 and any b, s != 0.

    r = 1: g is constant 1.  r = 2: g(x) = f1(0) xor f1(1), constant.
    r = 3: g(x) = 1 xor f2(x xor a) xor f2(x xor a xor s1) with
    a = f1(0), s1 = f1(0) xor f1(1) uniform; g is s1-periodic
    (Kuwakado-Morii).  Collision at shift s holds surely if
    s1 in {0, s}, else iff an xor of f2 at four distinct points
    vanishes, probability 1/N.
    r = 4: g(x) = s1 xor f3(f2(x xor a)) xor f3(1 xor f2(x xor a xor s1)).
    Condition on s1 and on f2 at the (at most four) relevant points;
    the collision equation is an xor of f3 at four points = 0, which
    holds with probability 1 if every point occurs an even number of
    times and 1/N otherwise.
    """
    n = 1 << b
    if s == 0 or r <= 2:
        return Fraction(1)
    if r == 3:
        return Fraction(2, n) + (1 - Fraction(2, n)) / n
    if r == 4:
        total = Fraction(0)
        for s1 in range(n):
            # f2 arguments relative to t = a: {0, s1, s, s xor s1}
            args = [0, s1, s, s ^ s1]
            distinct = sorted(set(args))
            # enumerate f2 on distinct arguments
            sub = Fraction(0)
            for values in product(range(n), repeat=len(distinct)):
                f2 = dict(zip(distinct, values))
                # f3 points in g(0) xor g(s):
                pts = [f2[0], 1 ^ f2[s1], f2[s], 1 ^ f2[s ^ s1]]
                odd = [p for p in set(pts) if pts.count(p) % 2 == 1]
                sub += Fraction(1) if not odd else Fraction(1, n)
            total += sub / (n ** len(distinct))
        return total / n
    raise ValueError("analytic formula only for r <= 4")


def simon_sample_distribution(g, b):
    """Exact Simon sampling distribution for a function g on b bits.

    One Simon sample: prepare uniform superposition over x, compute
    g, measure the g register, apply Hadamard, measure y.
    P(y) = (1/N^2) sum_v |sum_{x: g(x)=v} (-1)^{x.y}|^2.
    Returns dict y -> Fraction.
    """
    n = 1 << b
    preimages = {}
    for x, v in enumerate(g):
        preimages.setdefault(v, []).append(x)
    out = {}
    for y in range(n):
        total = 0
        for xs in preimages.values():
            s = sum(1 if bin(x & y).count("1") % 2 == 0 else -1 for x in xs)
            total += s * s
        out[y] = Fraction(total, n * n)
    return out


def simon_expected_probabilities(b):
    """Expected Simon sample probabilities for the 3-round derivative g,
    averaged over round functions.

    With s1 = f1(0) xor f1(1): if s1 = 0 (probability 1/N) then g is
    constant and the sample is y = 0 surely.  If s1 != 0, g is
    s1-periodic with representative values iid uniform, and for
    y != 0, E[P(y) | s1] = 2(N-1)/N^2 if y.s1 = 0 else 0.
    Averaging s1 uniform gives, for y != 0,
    E[P(y)] = (N-2)(N-1)/N^3, and E[P(0)] by complement.
    Returns (P(y=0), P(y!=0) for a specific y).
    """
    n = 1 << b
    p_nonzero = Fraction((n - 2) * (n - 1), n ** 3)
    p_zero = 1 - (n - 1) * p_nonzero
    return p_zero, p_nonzero


def random_function_simon_expected(b):
    """Expected Simon probabilities when g is a uniform random function.

    E[P(y)] = (N-1)/N^2 for y != 0 and (2N-1)/N^2 for y = 0.
    """
    n = 1 << b
    return Fraction(2 * n - 1, n * n), Fraction(n - 1, n * n)


def random_perm_derivative_collision(b):
    """Exact Prob[g(0) = g(s)] (s != 0) when the oracle is a uniform
    random permutation and g(x) = L(x,0) xor L(x,1).

    Four distinct inputs give four distinct outputs sampled without
    replacement.  Enumerate left halves (l1..l4) with
    l1 xor l2 = l3 xor l4 and count right-half assignments making
    the four output blocks distinct: within each left-half class of
    size k, right halves must be distinct: (N)_k choices.
    """
    n = 1 << b
    falling = [1]
    for k in range(1, 5):
        falling.append(falling[-1] * (n - k + 1))
    favourable = 0
    for l1, l2, l3 in product(range(n), repeat=3):
        l4 = l1 ^ l2 ^ l3
        classes = Counter([l1, l2, l3, l4])
        ways = 1
        for size in classes.values():
            ways *= falling[size]
        favourable += ways
    total = 1
    m = n * n
    for k in range(4):
        total *= (m - k)
    return Fraction(favourable, total)


def random_perm_simon_expected(b):
    """Expected Simon probabilities for g from a random permutation.

    For y != 0, E[P(y)] = (1/N^2) [ N + p_eq * (-N) ] where p_eq is
    Prob[g(x) = g(x')] for x != x' (the signed pair sum over
    x != x' equals -N).  P(0) by complement.
    """
    n = 1 << b
    p_eq = random_perm_derivative_collision(b)
    p_nonzero = Fraction(1, n) * (1 - p_eq)
    p_zero = 1 - (n - 1) * p_nonzero
    return p_zero, p_nonzero


def paper_bound_qprp(b, q):
    """Bhaumik's 4-round qPRP bound 1000 (q+1)^3 / 2^(b/2), as float."""
    return 1000.0 * (q + 1) ** 3 / 2.0 ** (b / 2)


def paper_bound_qsprp(b, q):
    """Bhaumik's 5-round qSPRP bound 104 q^2 / 2^(b/2), as float."""
    return 104.0 * q * q / 2.0 ** (b / 2)


def min_half_bits_for_bound(q, target, strong=False):
    """Smallest b with the paper's bound below target (float compare)."""
    b = 1
    while True:
        bound = paper_bound_qsprp(b, q) if strong else paper_bound_qprp(b, q)
        if bound < target:
            return b
        b += 1


def collision_probability(dist, index_a, index_b, half=0):
    """Prob[answers[index_a][half] == answers[index_b][half]]."""
    return sum(p for answers, p in dist.items()
               if answers[index_a][half] == answers[index_b][half])

#!/usr/bin/env python3
#
# SPDX-FileCopyrightText: © 2026 Nathan Amoussou <nathan.amoussou@etu.univ-cotedazur.fr>
#
# SPDX-License-Identifier: Apache-2.0

"""
ROAR-NET API model of the Quadratic Assignment Problem.

The problem is described in the README of the parent folder. An instance is
given by a size n and two non-negative integer n x n matrices, a flow matrix F
between facilities and a distance matrix D between locations. A solution is a
permutation pi, where pi(i) is the location assigned to facility i, and its
objective value is

    sum_i sum_j F[i][j] * D[pi(i)][pi(j)]

which is to be minimised. Every permutation is feasible.

Permutations are represented as lists of locations indexed by facility, and
both facilities and locations are numbered from 0 here, whereas the instance
and solution file formats number locations from 1.

Two neighbourhoods are provided: the swap of the locations of two facilities,
as the local neighbourhood, and the cyclic shift of every location, as the
perturbation neighbourhood (for Marrouche EA).
"""

from __future__ import annotations

import logging
import math
import random
import sys
from collections.abc import Iterable, Sequence
from logging import getLogger
from typing import Literal, Self, TextIO, final

from roar_net_api.operations import (
    SupportsApplyMove,
    SupportsApplyMoveRightEnd,
    SupportsCopySolution,
    SupportsLocalNeighbourhood,
    SupportsMoves,
    SupportsMovesRightEndCloser,
    SupportsMovesRightEndFarther,
    SupportsObjectiveValue,
    SupportsObjectiveValueIncrement,
    SupportsPerturbationNeighbourhood,
    SupportsRandomMove,
    SupportsRandomMoveRightEndCloser,
    SupportsRandomMovesWithoutReplacement,
    SupportsRandomSolution,
    SupportsSegment,
    SupportsSegmentLength,
    SupportsSegmentLengthIncrementRightEnd,
)

log = getLogger(__name__)

# ---------------------------------- Helpers ---------------------------------


def sparse_fisher_yates_iter(n: int) -> Iterable[int]:
    """
    Sparse Fisher-Yates sampler, yielding a random permutation of 0, ..., n-1
    one value at a time. See <https://doi.org/10.48550/arXiv.2104.05091>.
    """
    p: dict[int, int] = dict()
    for i in range(n - 1, -1, -1):
        r = random.randrange(i + 1)
        yield p.get(r, r)
        if i != r:
            p[r] = p.get(i, i)


def unordered_pair(x: int) -> tuple[int, int]:
    """
    Return the pair (r, s) with r < s that the non-negative integer x indexes,
    pairs being enumerated as (0,1), (0,2), (1,2), (0,3), (1,3), (2,3), ...

    This maps 0, ..., n(n-1)/2 - 1 onto the pairs of facilities of a problem of
    size n, so that sampling pairs amounts to sampling integers. The inversion
    follows the one commented in the tsp example of roar-net-api-py, which
    needs offsets and a special case because not every pair is a valid 2-opt
    move, whereas every pair of facilities is a valid swap here.
    """
    s = (1 + math.isqrt(1 + 8 * x)) // 2
    return x - s * (s - 1) // 2, s


def cycle_ids(p: list[int]) -> tuple[list[int], int]:
    """
    Return the cycle id of every element of the permutation p, the cycles
    being numbered 0, 1, ... in order of their smallest element, and the
    number of cycles. O(n).
    """
    cid = len(p) * [-1]
    count = 0
    for r in range(len(p)):
        if cid[r] < 0:
            i = r
            while cid[i] < 0:
                cid[i] = count
                i = p[i]
            count += 1
    return cid, count



def _pair_sums(
    pi: Sequence[int],
    fk: Sequence[int],
    ftk: Sequence[int],
    dk: Sequence[int],
    dtk: Sequence[int],
    fr: Sequence[int],
    ftr: Sequence[int],
    DR: Sequence[int],
    DTR: Sequence[int],
    fs: Sequence[int],
    fts: Sequence[int],
    DS: Sequence[int],
    DTS: Sequence[int],
) -> tuple[int, int]:
    """
    Return the Burkard-Rendl sums over every j of the pairs (k, r) and
    (k, s), for `SwapMove._update_deltas`, in one O(n) loop that reads the
    entries of k once for both. With x in {r, s}, the term of j is

      (f[k][j] - f[x][j])(d[π(x)][π(j)] - d[π(k)][π(j)])
        + (f[j][k] - f[j][x])(d[π(j)][π(x)] - d[π(j)][π(k)]),

    where fk = f[k], ftk = f[.][k], dk = d[π(k)], dtk = d[.][π(k)], fx = f[x],
    ftx = f[.][x], DX[j] = d[π(x)][π(j)] and DTX[j] = d[π(j)][π(x)].
    """
    tr = ts = 0
    for j in range(len(pi)):
        c = pi[j]
        g, h, x, y = dk[c], dtk[c], fk[j], ftk[j]
        tr += (x - fr[j]) * (DR[j] - g) + (y - ftr[j]) * (DTR[j] - h)
        ts += (x - fs[j]) * (DS[j] - g) + (y - fts[j]) * (DTS[j] - h)
    return tr, ts

# --------------------------------- Solution ---------------------------------


@final
class Solution(SupportsCopySolution, SupportsObjectiveValue):
    def __init__(
        self,
        problem: Problem,
        permutation: list[int],
        objective: int,
        deltas: list[list[int]] | None,
    ):
        self.problem = problem
        # permutation[i] is the location assigned to facility i, from 0
        self.permutation = permutation
        self.objective = objective
        # Taillard delta matrix
        # e.g.:
        # [[],
        # [Δ01],
        # [Δ02, Δ12],
        # [Δ03, Δ13, Δ23]]
        self.deltas = deltas

    def __str__(self) -> str:
        return " ".join(str(location + 1) for location in self.permutation)

    def to_textio(self, f: TextIO) -> None:
        """
        Write the solution to a text I/O destination `f` in the format of the
        problem statement, where locations are numbered from 1.
        """
        f.write(f"{self.problem.n} {self.objective}\n{self}\n")

    def copy_solution(self) -> Self:
        # For GA potentially lot of copies, will have to look for techniques to speed up
        deltas = None if self.deltas is None else [row.copy() for row in self.deltas]
        return self.__class__(
            self.problem, self.permutation.copy(), self.objective, deltas
        )

    def objective_value(self) -> int:
        """
        Return the objective value of the solution, which is held rather than
        computed. Every permutation is feasible, so it is never undefined.
        """
        # python -O to drop the assertion
        assert self.objective == self.problem._evaluate(self.permutation)
        return self.objective


# --------------------------------- Segment ----------------------------------


@final
class HammingSegment(SupportsSegmentLength):
    """
    Segment under the Hamming distance, the number of facilities whose
    locations differ between the two ends.
    """

    def __init__(
        self,
        neighbourhood: SwapNeighbourhood,
        t0: list[int],
        t1: list[int],
        tt: list[int],
        length: int,
    ):
        self.neighbourhood = neighbourhood
        self.t0 = t0  # Left end permutation
        self.t1 = t1  # Right end permutation
        self.tt = tt
        self.length = length

    def segment_length(self) -> int:
        # python -O to drop the assertion
        assert self.length == sum(self.tt[i] != i for i in range(len(self.tt)))
        return self.length

    def _increment(self, r: int, s: int) -> int:
        """Return the length increment of swapping r and s in the right end."""
        t0, t1 = self.t0, self.t1
        return (t1[s] != t0[r]) + (t1[r] != t0[s]) - (t1[r] != t0[r]) - (t1[s] != t0[s])

    def _swap(self, r: int, s: int) -> None:
        """Swap r and s in the right end, and update the length. O(1)."""
        self.length += self._increment(r, s)
        tt, t1 = self.tt, self.t1
        tt[r], tt[s] = tt[s], tt[r]
        t1[r], t1[s] = t1[s], t1[r]

    def _closer_pairs(self) -> Iterable[tuple[int, int]]:
        """
        Yield the pairs (r, s), r < s, whose swap brings the right end closer,
        that is, puts at least one facility at its location in the left end.
        """
        tt = self.tt
        for r in range(len(tt)):
            s = tt[r]
            # For second guard, consider e.g. tt = [1, 0, 2]. Without it, would
            # generate ((0, 1), (0, 1)), duplicate.
            if s != r and not (tt[s] == r and s < r):
                yield min(r, s), max(r, s)

    def _random_closer_pair(self) -> tuple[int, int] | None:
        """
        Return a uniformly random pair (r, s), r < s, among those of
        `_closer_pairs`, or None if there is none. O(n), from the list of
        closer pairs, which is O(n) for Hamming.
        """
        pairs = list(self._closer_pairs())
        return random.choice(pairs) if pairs else None

    def _farther_pairs(self) -> Iterable[tuple[int, int]]:
        """
        Yield the pairs (r, s), r < s, whose swap moves the right end farther
        (increment +1 or +2), i.e., displaces at least one facility that is
        currently at its left-end location (tt[i] == i).
        """
        tt = self.tt
        n = len(tt)
        is_fixed = [tt[i] == i for i in range(n)]
        for r in range(n):
            if is_fixed[r]:
                for s in range(r + 1, n):
                    yield r, s
            else:
                for s in range(r + 1, n):
                    if is_fixed[s]:
                        yield r, s


@final
class CayleySegment(SupportsSegmentLength):
    """
    Segment under the Cayley distance, the least number of swaps from one end
    to the other, which is n minus the number of cycles of tt. A swap within a
    cycle splits it, and brings the right end closer by 1; a swap across two
    cycles merges them, and moves it away by 1.

    The segment keeps the cycle id of every element of tt, `cid`, so that
    whether two elements share a cycle is an O(1) test. Ids are arbitrary
    integers, equal for the elements of a same cycle and distinct across
    cycles; a split takes a fresh id from `next_id`.
    """

    def __init__(
        self,
        neighbourhood: SwapNeighbourhood,
        t0: list[int],
        t1: list[int],
        tt: list[int],
        length: int,
        cid: list[int],
        next_id: int,
    ):
        self.neighbourhood = neighbourhood
        self.t0 = t0  # Left end permutation
        self.t1 = t1  # Right end permutation
        self.tt = tt
        self.length = length
        self.cid = cid  # Cycle id of every element of tt
        self.next_id = next_id
        # python -O to drop the assertion
        assert next_id > max(cid, default=-1)

    def _cid_valid(self) -> bool:
        """Whether cid labels the cycles of tt exactly. O(n), for assertions."""
        # cid and the canonical ids must match one to one
        ref, count = cycle_ids(self.tt)
        return len(set(zip(ref, self.cid))) == count == len(set(self.cid))

    def segment_length(self) -> int:
        # python -O to drop the assertion
        assert self.length == len(self.tt) - cycle_ids(self.tt)[1] and self._cid_valid()
        return self.length

    def _increment(self, r: int, s: int) -> int:
        """Return the length increment of swapping r and s in the right end. O(1)."""
        return -1 if self.cid[r] == self.cid[s] else 1

    def _swap(self, r: int, s: int) -> None:
        """
        Swap r and s in the right end, and update the length and the cycle
        ids. Only the cycle of r is relabelled: on a split, the new cycle of r
        takes a fresh id; on a merge, the cycle of r takes the id of the cycle
        of s, before the swap joins them. O(L), L the length of the cycle of r.

        Relabelling the shorter of the two cycles instead would bound this by
        O(min) and a run of merges by O(n log n), but finding it walks both
        cycles in step. On random VDS- and crossover-like walks that cost
        more than it saved, and either way it is negligible next to a scan of
        the moves or an update of the delta table.
        """
        tt, t1, cid = self.tt, self.t1, self.cid
        merge = cid[r] != cid[s]
        if merge:
            new_id = cid[s]
            self.length += 1
        else:
            # Split: swap first, so that the walk below covers r's new cycle
            tt[r], tt[s] = tt[s], tt[r]
            new_id = self.next_id
            self.next_id += 1
            self.length -= 1
        i = r
        while True:
            cid[i] = new_id
            i = tt[i]
            if i == r:
                break
        if merge:
            tt[r], tt[s] = tt[s], tt[r]
        t1[r], t1[s] = t1[s], t1[r]
        # python -O to drop the assertion
        assert self._cid_valid()

    def _closer_pairs(self) -> Iterable[tuple[int, int]]:
        """
        Yield the pairs (r, s), r < s, within a same cycle of tt. O(n) to group
        the elements by cycle, then O(1) per pair, sum_c L_c (L_c - 1) / 2 over
        the cycles c.
        """
        groups: dict[int, list[int]] = {}
        for i, c in enumerate(self.cid):
            groups.setdefault(c, []).append(i)
        # Each group lists its elements in increasing order
        for group in groups.values():
            for j in range(1, len(group)):
                s = group[j]
                for i in range(j):
                    yield group[i], s

    def _random_closer_pair(self) -> tuple[int, int] | None:
        """
        Return a uniformly random pair (r, s), r < s, within a same cycle of
        tt, or None if there is none, without listing the O(n^2) closer
        pairs. A cycle c of length L_c is picked with weight L_c(L_c - 1)/2,
        its number of pairs, then two of its elements uniformly, so every
        closer pair has probability 1/W, W the sum of the weights. O(n): one
        pass over cid to count the cycles, then a walk along the picked one.
        """
        cid, tt = self.cid, self.tt
        size: dict[int, int] = {}
        first: dict[int, int] = {}  # One element of each cycle
        for i, c in enumerate(cid):
            if c in size:
                size[c] += 1
            else:
                size[c] = 1
                first[c] = i
        total = 0
        for length in size.values():
            total += length * (length - 1) // 2
        if total == 0:
            return None
        # A cycle with weight L(L - 1)/2, by a cumulative search
        x = random.randrange(total)
        for c, length in size.items():
            w = length * (length - 1) // 2
            if x < w:
                break
            x -= w
        # Two distinct positions along it, reached by walking it from first[c]
        i, j = sorted(random.sample(range(length), 2))
        e = first[c]
        for _ in range(i):
            e = tt[e]
        r = e
        for _ in range(j - i):
            e = tt[e]
        return (r, e) if r < e else (e, r)

    def _farther_pairs(self) -> Iterable[tuple[int, int]]:
        """
        Yield the pairs (r, s), r < s, across two different cycles of tt, in
        the order of `SwapNeighbourhood.moves`. O(n^2), one id comparison per
        pair of facilities.
        """
        cid = self.cid
        for s in range(1, len(cid)):
            cs = cid[s]
            for r in range(s):
                if cid[r] != cs:
                    yield r, s


Segment = HammingSegment | CayleySegment


# ----------------------------------- Move -----------------------------------


@final
class SwapMove(
    SupportsApplyMove[Solution],
    SupportsObjectiveValueIncrement[Solution],
    SupportsSegmentLengthIncrementRightEnd[Segment],
    SupportsApplyMoveRightEnd[Segment],
):
    def __init__(self, neighbourhood: SwapNeighbourhood, r: int, s: int):
        assert r != s
        # The delta table is indexed [s][r] with r < s
        if r > s:
            r, s = s, r
        self.neighbourhood = neighbourhood
        self.r = r
        self.s = s

    def __str__(self) -> str:
        return f"Move: exchange the locations of facilities {self.r} and {self.s} (numbered from 0)"

    def _update_deltas(self, solution: Solution, delta: int) -> None:
        """
        Update the delta table of the solution after the move has been
        applied, `delta` being the value the move had before. Called by
        `apply_move` once the locations have been exchanged, so π below is the
        new permutation. O(n^2) in all, in two passes. The first one uses
        Taillard's formula, for every pair (u, v) disjoint from {r, s}.
        Then, the 2(n-2) pairs sharing one facility with (r, s) are recomputed
        with Burkard and Rendl's formula, O(n) each.
        """
        problem, pi, deltas = solution.problem, solution.permutation, solution.deltas
        assert deltas is not None
        r, s, n = self.r, self.s, problem.n
        f, ft, d, dt = problem.flow, problem.flow_t, problem.distance, problem.distance_t
        fr, fs, ftr, fts = f[r], f[s], ft[r], ft[s]
        pr, ps = pi[r], pi[s]
        dr, ds, dtr, dts = d[pr], d[ps], dt[pr], dt[ps]
        # d[π(x)][π(j)] and d[π(j)][π(x)] for x = r, s, for every j
        DR = [dr[c] for c in pi]
        DS = [ds[c] for c in pi]
        DTR = [dtr[c] for c in pi]
        DTS = [dts[c] for c in pi]

        # Pass 1: Taillard, over all pairs
        A = [fr[k] - fs[k] for k in range(n)]
        B = [DS[k] - DR[k] for k in range(n)]
        C = [ftr[k] - fts[k] for k in range(n)]
        E = [DTS[k] - DTR[k] for k in range(n)]
        for v in range(1, n):
            row, av, bv, cv, ev = deltas[v], A[v], B[v], C[v], E[v]
            for u in range(v):
                row[u] += (A[u] - av) * (B[u] - bv) + (C[u] - cv) * (E[u] - ev)

        # Pass 2: Burkard-Rendl for the pairs (k, r) and (k, s), with one loop
        # over j per k (`_pair_sums`); the sums run over every j, then the
        # terms of j = k and j = x are taken out and those within {k, x}
        # added, as in `Problem._swap_delta_gen`
        VR, VS = n * [0], n * [0]
        for k in range(n):
            fk, ftk, a = f[k], ft[k], pi[k]
            dk, dtk = d[a], dt[a]
            tr, ts = _pair_sums(pi, fk, ftk, dk, dtk, fr, ftr, DR, DTR, fs, fts, DS, DTS)
            tr -= (fk[k] - fr[k]) * (DR[k] - dk[a]) + (ftk[k] - ftr[k]) * (DTR[k] - dtk[a])
            tr -= (fk[r] - fr[r]) * (DR[r] - dk[pr]) + (ftk[r] - ftr[r]) * (DTR[r] - dtk[pr])
            VR[k] = tr + (fk[k] - fr[r]) * (DR[r] - dk[a]) + (fk[r] - fr[k]) * (DR[k] - dk[pr])
            ts -= (fk[k] - fs[k]) * (DS[k] - dk[a]) + (ftk[k] - fts[k]) * (DTS[k] - dtk[a])
            ts -= (fk[s] - fs[s]) * (DS[s] - dk[ps]) + (ftk[s] - fts[s]) * (DTS[s] - dtk[ps])
            VS[k] = ts + (fk[k] - fs[s]) * (DS[s] - dk[a]) + (fk[s] - fs[k]) * (DS[k] - dk[ps])

        # Store by range of k, in the [larger][smaller] table (r < s)
        deltas[r][:r] = VR[:r]  # k < r
        deltas[s][:r] = VS[:r]  # k < r
        deltas[s][r + 1 : s] = VS[r + 1 : s]  # r < k < s
        for k in range(r + 1, n):  # k > r (k = s is overwritten below)
            deltas[k][r] = VR[k]
        for k in range(s + 1, n):  # k > s
            deltas[k][s] = VS[k]
        deltas[s][r] = -delta

    def objective_value_increment(self, solution: Solution) -> int:
        """
        Return the delta of the objective value that applying the move would
        cause, without modifying the solution. A O(1) lookup when the solution
        carries its delta table and the O(n) formula otherwise.
        """
        if solution.deltas is None:
            return solution.problem._swap_delta(solution.permutation, self.r, self.s)
        return solution.deltas[self.s][self.r]

    def apply_move(self, solution: Solution) -> Solution:
        """
        Exchange the locations of the two facilities in place, and update the
        objective value held by the solution, and its delta table if it has
        one.
        """
        delta = self.objective_value_increment(solution)
        solution.objective += delta
        pi, r, s = solution.permutation, self.r, self.s
        pi[r], pi[s] = pi[s], pi[r]
        if solution.deltas is not None:
            self._update_deltas(solution, delta)
        return solution

    def segment_length_increment_right_end(self, segment: Segment) -> int:
        assert self.neighbourhood.problem is segment.neighbourhood.problem
        return segment._increment(self.r, self.s)

    def apply_move_right_end(self, segment: Segment) -> Segment:
        assert self.neighbourhood.problem is segment.neighbourhood.problem
        segment._swap(self.r, self.s)
        return segment


@final
class RollMove(
    SupportsApplyMove[Solution],
    SupportsObjectiveValueIncrement[Solution],
):
    """
    Shift the location of every facility by k places, cyclically: facility i
    moves from location pi(i) to (pi(i) + k) mod n, for k in 1, ..., n-1.

    This rotates the values of the permutation, not its positions. On the
    inverse representation (list of facilities indexed by location), it is a
    roll of the list by k places to the right, which is the perturbation of
    Marrouche 2025. Rolling by k to the left is rolling by n-k to the right, so
    this single convention covers every shift, and k = 0, the identity, is
    excluded. DOI: 10.1007/s12065-025-01100-3

    This implementation re-evaluates the objective value in full, in O(n^2),
    and rebuilds the delta table, when the solution carries one, in O(n^3).
    """

    def __init__(self, neighbourhood: RollNeighbourhood, k: int):
        self.neighbourhood = neighbourhood
        self.k = k

    def __str__(self) -> str:
        return f"Move: shift the location of every facility by {self.k} places"

    def _rolled(self, solution: Solution) -> list[int]:
        """Return the permutation the move leads to, in O(n)."""
        n, k = solution.problem.n, self.k
        return [(location + k) % n for location in solution.permutation]

    def objective_value_increment(self, solution: Solution) -> int:
        """
        Return the delta of the objective value that applying the move would
        cause, without modifying the solution. An O(n^2) evaluation of the
        rolled permutation, so that a move can be accepted or rejected
        without copying nor applying anything.
        """
        rolled = self._rolled(solution)
        return solution.problem._evaluate(rolled) - solution.objective

    def apply_move(self, solution: Solution) -> Solution:
        """
        Shift every location in place, and recompute the objective value held
        by the solution, and its delta table if it has one, from scratch.
        """
        problem = solution.problem
        rolled = self._rolled(solution)
        solution.permutation[:] = rolled  # In-place for good practice
        solution.objective = problem._evaluate(rolled)
        if solution.deltas is not None:
            solution.deltas = problem._delta_matrix(rolled)
        return solution


# ------------------------------- Neighbourhood ------------------------------


@final
class SwapNeighbourhood(
    SupportsMoves[Solution, SwapMove],
    SupportsRandomMovesWithoutReplacement[Solution, SwapMove],
    SupportsRandomMove[Solution, SwapMove],
    SupportsSegment[Solution, Segment],
    SupportsMovesRightEndCloser[Segment, SwapMove],
    SupportsMovesRightEndFarther[Segment, SwapMove],
    SupportsRandomMoveRightEndCloser[Segment, SwapMove],
):
    """
    The neighbourhood in which the neighbours of a solution are the
    permutations obtained by exchanging the locations of two facilities.
    """

    def __init__(self, problem: Problem):
        self.problem = problem

    def moves(self, solution: Solution) -> Iterable[SwapMove]:
        """Yield every move of the neighbourhood, in a fixed order."""
        assert self.problem is solution.problem
        for s in range(1, self.problem.n):
            for r in range(s):
                yield SwapMove(self, r, s)

    def random_moves_without_replacement(
        self, solution: Solution
    ) -> Iterable[SwapMove]:
        """
        Yield every move of the neighbourhood exactly once, in a uniformly
        random order, one at a time.

        Pairs are drawn by sampling their index, so that no list of moves is
        ever built and stopping early costs only what has been consumed.
        """
        assert self.problem is solution.problem
        n = self.problem.n
        for x in sparse_fisher_yates_iter(n * (n - 1) // 2):
            r, s = unordered_pair(x)
            yield SwapMove(self, r, s)

    def random_move(self, solution: Solution) -> SwapMove | None:
        """
        Return a move drawn uniformly at random, or None when the problem is
        too small for the neighbourhood to contain any.
        """
        assert self.problem is solution.problem
        n = self.problem.n
        if n < 2:
            return None
        r, s = unordered_pair(random.randrange(n * (n - 1) // 2))
        return SwapMove(self, r, s)

    def segment(self, solution0: Solution, solution1: Solution) -> Segment:
        assert self.problem is solution0.problem is solution1.problem
        t0 = solution0.permutation
        t1 = solution1.permutation
        n = self.problem.n
        # Facility of each location in t0
        t0i = n * [0]
        for i in range(n):
            t0i[t0[i]] = i
        # Relabelled right end
        tt = [t0i[t1[i]] for i in range(n)]
        if self.problem.metric == "hamming":
            length = sum(tt[i] != i for i in range(n))
            return HammingSegment(self, t0.copy(), t1.copy(), tt, length)
        cid, count = cycle_ids(tt)
        return CayleySegment(self, t0.copy(), t1.copy(), tt, n - count, cid, count)

    def moves_right_end_closer(self, segment: Segment) -> Iterable[SwapMove]:
        assert self.problem is segment.neighbourhood.problem
        # SwapMove expects r < s, as the delta table is indexed [s][r]
        for r, s in segment._closer_pairs():
            yield SwapMove(self, r, s)

    def moves_right_end_farther(self, segment: Segment) -> Iterable[SwapMove]:
        assert self.problem is segment.neighbourhood.problem
        # SwapMove expects r < s, as the delta table is indexed [s][r]
        for r, s in segment._farther_pairs():
            yield SwapMove(self, r, s)

    def random_move_right_end_closer(self, segment: Segment) -> SwapMove | None:
        """
        Return a uniformly random move that brings the right end closer, or
        None if the ends are equal. O(n) for both metrics.
        """
        assert self.problem is segment.neighbourhood.problem
        pair = segment._random_closer_pair()
        return None if pair is None else SwapMove(self, *pair)


@final
class RollNeighbourhood(
    SupportsMoves[Solution, RollMove],
    SupportsRandomMovesWithoutReplacement[Solution, RollMove],
    SupportsRandomMove[Solution, RollMove],
):
    """
    The perturbation neighbourhood, in which the n-1 neighbours of a solution
    are the permutations obtained by shifting the location of every facility
    by the same number k of places, cyclically, for k in 1, ..., n-1.
    """

    def __init__(self, problem: Problem):
        self.problem = problem

    def moves(self, solution: Solution) -> Iterable[RollMove]:
        """Yield every move of the neighbourhood, in a fixed order."""
        assert self.problem is solution.problem
        for k in range(1, self.problem.n):
            yield RollMove(self, k)

    def random_moves_without_replacement(
        self, solution: Solution
    ) -> Iterable[RollMove]:
        """
        Yield every move of the neighbourhood exactly once, in a uniformly
        random order, one at a time.
        """
        assert self.problem is solution.problem
        # Fisher-Yates on n-1 then +1 to remove the k == 0 trivial move
        for x in sparse_fisher_yates_iter(self.problem.n - 1):
            yield RollMove(self, x + 1)

    def random_move(self, solution: Solution) -> RollMove | None:
        """
        Return a move drawn uniformly at random among the n-1 non-zero
        shifts, or None when the problem is too small for the neighbourhood
        to contain any.
        """
        assert self.problem is solution.problem
        n = self.problem.n
        if n < 2:
            return None
        return RollMove(self, random.randrange(1, n))


# --------------------------------- Problem ----------------------------------


@final
class Problem(
    SupportsLocalNeighbourhood[SwapNeighbourhood],
    SupportsPerturbationNeighbourhood[RollNeighbourhood],
    SupportsRandomSolution[Solution],
):
    def __init__(
        self,
        flow: Sequence[Sequence[int]],
        distance: Sequence[Sequence[int]],
        name: str = "unnamed",
        fast_evaluation: bool = True,
        metric: Literal["hamming", "cayley"] = "hamming",
    ):
        if metric not in ("hamming", "cayley"):
            raise ValueError(f"metric must be 'hamming' or 'cayley', found {metric!r}")
        self.flow = tuple(tuple(row) for row in flow)
        self.distance = tuple(tuple(row) for row in distance)
        self.name = name
        self.n = len(self.flow)
        self.flow_t: tuple[tuple[int, ...], ...] = tuple(zip(*self.flow))
        self.distance_t: tuple[tuple[int, ...], ...] = tuple(zip(*self.distance))
        self._swap_delta = self._swap_delta_gen
        # Whether solutions carry a table of the deltas of every exchange,
        # maintained after each move so that an increment is a lookup rather
        # than an O(n) computation. Off, deltas are computed on request.
        self.fast_evaluation = fast_evaluation
        self.metric = metric
        self.l_nbhood: SwapNeighbourhood | None = None
        self.p_nbhood: RollNeighbourhood | None = None

    def __str__(self) -> str:
        rows = lambda matrix: "\n".join(" ".join(map(str, row)) for row in matrix)
        return f"{self.n}\n\n{rows(self.flow)}\n\n{rows(self.distance)}"

    def _evaluate(self, permutation: Sequence[int]) -> int:
        """
        Return the objective value of a permutation, computed from scratch.

        This is the O(n^2) evaluation. Local search relies on the O(n)
        increment of a swap instead, and only needs this one to evaluate an
        initial solution.
        """
        f, d, n = self.flow, self.distance, self.n
        return sum(
            f[i][j] * d[permutation[i]][permutation[j]]
            for i in range(n)
            for j in range(n)
        )

    def _swap_delta_gen(self, pi: Sequence[int], r: int, s: int) -> int:
        """
        Return the objective value delta of exchanging the locations of
        facilities r and s in the permutation pi, with Burkard and Rendl 1984's
        O(n) formula. Valid for any matrices, symmetric or not, with any
        diagonals. DOI: 10.1016/0377-2217(84)90231-5

        With a = π(r), b = π(s) and c = π(k), the terms of each k ∉ {r, s}
        group into two products,

          (f[r][k] - f[s][k])(d[b][c] - d[a][c]) + (f[k][r] - f[k][s])(d[c][b] - d[c][a]),

        and the transposes turn the columns into rows hoisted out of the loop.
        The loop runs over all k, without a branch, and the terms of k = r
        and k = s are taken out afterwards.
        """
        a, b = pi[r], pi[s]
        fr, fs, ftr, fts = self.flow[r], self.flow[s], self.flow_t[r], self.flow_t[s]
        da, db, dta, dtb = self.distance[a], self.distance[b], self.distance_t[a], self.distance_t[b]
        total = 0
        for k in range(self.n):
            c = pi[k]
            total += (fr[k] - fs[k]) * (db[c] - da[c]) + (ftr[k] - fts[k]) * (dtb[c] - dta[c])
        # Terms of k = r (c = a) and k = s (c = b), wrongly in the sum
        total -= (fr[r] - fs[r]) * (db[a] - da[a]) + (ftr[r] - fts[r]) * (dtb[a] - dta[a])
        total -= (fr[s] - fs[s]) * (db[b] - da[b]) + (ftr[s] - fts[s]) * (dtb[b] - dta[b])
        # Terms of the pairs within {r, s}
        return total + (fr[r] - fs[s]) * (db[b] - da[a]) + (fr[s] - fs[r]) * (db[a] - da[b])

    def _delta_matrix(self, permutation: Sequence[int]) -> list[list[int]]:
        """
        Return the objective value deltas of every swap, computed from
        scratch, as a triangular table whose entry [s][r], for r < s, is the
        increment of exchanging the locations of facilities r and s.

        This is O(n^3), n(n-1)/2 deltas of O(n) each, and is only done
        when a solution is created or rolled.
        """
        return [
            [self._swap_delta(permutation, r, s) for r in range(s)]
            for s in range(self.n)
        ]

    def local_neighbourhood(self) -> SwapNeighbourhood:
        """
        Return the neighbourhood in which two solutions are neighbours when
        one is obtained from the other by swapping the locations of two
        facilities.
        """
        if self.l_nbhood is None:
            self.l_nbhood = SwapNeighbourhood(self)
        return self.l_nbhood

    def perturbation_neighbourhood(self) -> RollNeighbourhood:
        """
        Return the neighbourhood in which two solutions are neighbours when
        one is obtained from the other by shifting the location of every
        facility by the same number of places, cyclically.
        """
        if self.p_nbhood is None:
            self.p_nbhood = RollNeighbourhood(self)
        return self.p_nbhood

    def random_solution(self) -> Solution:
        """
        Return a solution drawn uniformly at random, to be used as a starting
        point. Every permutation is feasible, so shuffling is enough.

        This is the only place where the objective value, and the increment
        table when fast_evaluation is set, are computed from scratch, since the
        solution it returns has no predecessor to derive them from.
        """
        permutation = random.sample(range(self.n), self.n)
        # permutation = list(range(self.n))
        # random.shuffle(permutation)
        deltas = self._delta_matrix(permutation) if self.fast_evaluation else None
        return Solution(self, permutation, self._evaluate(permutation), deltas)

    @classmethod
    def from_textio(cls, f: TextIO, name: str = "unnamed") -> Self:
        """
        Create a problem from a text I/O source `f` in the format of the
        problem statement, that is, n followed by the n^2 entries of the flow
        matrix and the n^2 entries of the distance matrix, both in row-major
        order and separated by any whitespace.
        """
        values = list(map(int, f.read().split()))
        if not values:
            raise ValueError("Invalid instance: no data")

        n, entries = values[0], values[1:]
        if n <= 0:
            raise ValueError(
                f"Invalid instance: the problem size must be positive, found {n}"
            )
        if len(entries) != 2 * n * n:
            raise ValueError(
                f"Invalid instance: expected {2 * n * n} matrix entries after n = {n}, found {len(entries)}"
            )
        if any(v < 0 for v in entries):
            raise ValueError("Invalid instance: matrix entries must be non-negative")

        flow = [entries[i * n : (i + 1) * n] for i in range(n)]
        offset = n * n
        distance = [entries[offset + i * n : offset + (i + 1) * n] for i in range(n)]
        return cls(flow, distance, name)


if __name__ == "__main__":
    import roar_net_api.algorithms as alg

    logging.basicConfig(
        stream=sys.stderr,
        level="INFO",
        format="%(levelname)s;%(asctime)s;%(message)s",
    )

    problem = Problem.from_textio(sys.stdin)

    # There is no constructive interface yet, so the search starts at random.
    solution = problem.random_solution()
    log.info(f"Objective value of the initial solution: {solution.objective_value()}")

    solution = alg.sa(problem, solution, 10.0, 100.0)
    # solution = alg.rls(problem, solution, 10.0)
    # solution = alg.first_improvement(problem, solution)
    # solution = alg.best_improvement(problem, solution)
    log.info(f"Objective value after local search: {solution.objective_value()}")

    solution.to_textio(sys.stdout)

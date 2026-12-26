"""Exact solution of the 60-codon model, without BioNetGen.

The model is a finite Markov chain whose state is the list of ribosome positions on the mRNA and
which neighboring pairs are collided. Its transitions are written here from the text and Eqs. 2-8
and 16-19 of Park and Subramaniam (2019). Nothing is read from the BNGL file or its XML. The
stationary distribution is computed numerically, so the results carry no sampling error.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

FOOTPRINT = 10
K_ELONG, K_TERM, K_STALL = 10.0, 1.0, 0.1
# abortive termination rate constants: (not hit, hit from back, hit from front, both), Fig. 3
MODELS = {
    "TJ": (0.0, 0.0, 0.0, 0.0),
    "SAT": (0.02, 0.02, 0.0, 0.0),
    "CSAT": (0.0, 1.0, 0.0, 1.0),
    "CAT": (0.0, 0.0, 1.0, 1.0),
}


@dataclass
class Rates:
    protein: float  # full-length proteins per second
    aborted: float
    bound: float  # mean number of ribosomes on the mRNA
    collided: float  # mean number of collided pairs
    residual: float  # largest net probability flow into a state, /s


class Chain:
    """States are (positions, collided): codons from the leading ribosome back, and for each
    ribosome whether the one behind it has hit it."""

    def __init__(self, length: int = 60, first_stall: int = 36) -> None:
        self.length, self.first_stall = length, first_stall
        empty = ((), ())
        index = {empty: 0}
        states = [empty]
        rows: list[tuple[int, int, str, int]] = []  # from, to, kind, codon or abort class
        for i, state in enumerate(states):  # `states` grows while it is read
            for target, kind, detail in self._moves(*state):
                if target not in index:
                    index[target] = len(states)
                    states.append(target)
                rows.append((i, index[target], kind, detail))
        self.n = len(states)
        self.source, self.target = (np.array([r[j] for r in rows]) for j in (0, 1))
        self.kind = np.array([r[2] for r in rows])
        self.detail = np.array([r[3] for r in rows])
        self.bound = np.array([len(p) for p, _ in states], float)
        self.collided = np.array([sum(h) for _, h in states], float)
        # every move except removal of a ribosome increases this number
        progress = [2 * sum(p) + sum(h) for p, h in states]
        self.order = np.argsort(progress, kind="stable")
        self.rank = np.empty(self.n, int)
        self.rank[self.order] = np.arange(self.n)

    def _moves(self, pos, hit):
        # the start region is blocked while a ribosome is on codons 1 to 10
        if not pos or pos[-1] > FOOTPRINT:
            yield ((*pos, 1), (*hit, False)), "init", 0
        for i, x in enumerate(pos):
            back, front = hit[i], i > 0 and hit[i - 1]
            gone = self._without(pos, hit, i)
            yield gone, "abort", back + 2 * front
            if x == self.length:
                yield gone, "term", 0
            elif not front and i > 0 and pos[i - 1] == x + FOOTPRINT:
                yield (pos, (*hit[: i - 1], True, *hit[i:])), "elong", x  # collision
            elif not front:  # a step forward leaves the ribosome behind, if any
                yield (
                    ((*pos[:i], x + 1, *pos[i + 1 :]), (*hit[:i], False, *hit[i + 1 :])),
                    "elong",
                    x,
                )

    @staticmethod
    def _without(pos, hit, i):
        flags = list(hit)
        if i > 0:
            flags[i - 1] = False
        del flags[i]
        return (*pos[:i], *pos[i + 1 :]), tuple(flags)

    def solve(self, k_init: float, model: str = "CSAT", n_stall: int = 6) -> Rates:
        codon_rate = np.full(self.length + 1, K_ELONG)
        codon_rate[self.first_stall : self.first_stall + n_stall] = n_stall * K_STALL
        rate = np.select(
            [self.kind == "init", self.kind == "term", self.kind == "elong"],
            [k_init, K_TERM, codon_rate[np.where(self.kind == "elong", self.detail, 0)]],
            np.array(MODELS[model])[np.where(self.kind == "abort", self.detail, 0)],
        )
        out = np.bincount(self.source, rate, self.n)
        flow = sp.csc_matrix((rate, (self.target, self.source)), (self.n, self.n))
        balance = flow - sp.diags(out)
        # Initiation, elongation and collision only lead to later states in self.order, so with
        # removal set aside the balance is triangular. Solve it exactly for a given removal flow
        # and repeat: one pass follows the chain from one removal of a ribosome to the next.
        removal = np.isin(self.kind, ("term", "abort"))
        forward = np.where(removal, 0.0, rate)
        triangle = sp.csc_matrix(
            (-forward, (self.rank[self.target], self.rank[self.source])), (self.n, self.n)
        ) + sp.diags(out[self.order])
        lu = splu(
            triangle.tocsc(),
            permc_spec="NATURAL",
            diag_pivot_thresh=0,
            options={"SymmetricMode": True},
        )
        back = sp.csr_matrix(
            (rate[removal], (self.target[removal], self.source[removal])), (self.n, self.n)
        )
        p = np.full(self.n, 1 / self.n)
        for _ in range(5000):
            new = np.empty(self.n)
            new[self.order] = lu.solve((back @ p)[self.order])
            new /= new.sum()
            change, p = np.abs(new - p).sum(), new
            if change < 1e-12:
                break
        else:
            raise RuntimeError("no convergence")
        flux = rate * p[self.source]
        return Rates(
            protein=flux[self.kind == "term"].sum(),
            aborted=flux[self.kind == "abort"].sum(),
            bound=p @ self.bound,
            collided=p @ self.collided,
            residual=np.abs(balance @ p).max(),
        )

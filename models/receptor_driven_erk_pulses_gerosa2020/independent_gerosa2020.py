"""Independent SciPy integration of a MARM1 network (Gerosa et al., 2020).

Level-1 check for verify_gerosa2020.ipynb. It reads a `.net` file that BioNetGen generated,
rebuilds dy/dt = S r(y) from scratch and integrates it with SciPy's implicit Runge-Kutta
method (Radau) on an analytic sparse Jacobian. Nothing here calls BioNetGen's run_network,
which uses CVODE. Every rate law of MARM1 is a constant, so the right-hand side is pure mass
action; the functions in the model are output mappings, reproduced in `outputs`.

`network_signature` reduces a network to {(reactants, products): summed rate constant} keyed
by species pattern, so two networks can be compared whatever order their species come in.
"""

from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix

MATH = {"ln": math.log, "exp": math.exp, "__builtins__": {}}


class Network:
    """Species, constant rates, stoichiometry and observables of a `.net` file."""

    def __init__(self, path: str | Path):
        self.params: dict[str, float] = {}
        self.species: list[str] = []
        self.observables: dict[str, dict[int, float]] = {}
        self.reactions: list[tuple[tuple[int, ...], tuple[int, ...], float]] = []
        seeds, block = [], None
        for raw in Path(path).read_text().splitlines():
            line = raw.split("#", 1)[0].strip()
            if line.startswith("begin "):
                block = line[6:]
            elif line.startswith("end "):
                block = None
            elif line and block == "parameters":
                _, name, expression = line.split(None, 2)
                self.params[name] = self.evaluate(expression)
            elif line and block == "species":
                _, pattern, amount = line.split(None, 2)
                self.species.append(pattern)
                seeds.append(self.evaluate(amount))
            elif line and block == "reactions":
                _, left, right, rate = line.split(None, 3)
                self.reactions.append(
                    (self.indices(left), self.indices(right), self.evaluate(rate))
                )
            elif line and block == "groups":
                _, name, *members = line.split()
                weights: dict[int, float] = defaultdict(float)
                for item in members[0].split(",") if members else []:
                    factor, _, index = item.rpartition("*")
                    weights[int(index) - 1] += float(factor or 1)
                self.observables[name] = dict(weights)
        self.y0 = np.array(seeds)
        self.fixed = np.array([s.split("::")[-1].startswith("$") for s in self.species])
        self._assemble()

    def evaluate(self, expression: str) -> float:
        return float(eval(expression.replace("^", "**"), MATH, self.params))

    @staticmethod
    def indices(text: str) -> tuple[int, ...]:
        return tuple(sorted(int(i) - 1 for i in text.split(",") if int(i) > 0))

    def index(self, pattern: str) -> int:
        names = [clean(s) for s in self.species]
        return names.index(pattern)

    def _assemble(self) -> None:
        n, m = len(self.species), len(self.reactions)
        rows, cols, values = [], [], []
        self.k = np.array([rate for *_, rate in self.reactions])
        # Pad reactant lists to two entries; slot n is a constant 1.
        self.first = np.full(m, n)
        self.second = np.full(m, n)
        for j, (left, right, _) in enumerate(self.reactions):
            if len(left) > 2:
                raise ValueError("MARM1 has no reaction of order above two")
            if left:
                self.first[j] = left[0]
            if len(left) == 2:
                self.second[j] = left[1]
            for i in left:
                rows.append(i), cols.append(j), values.append(-1.0)
            for i in right:
                rows.append(i), cols.append(j), values.append(1.0)
        S = csc_matrix((values, (rows, cols)), shape=(n, m)).tolil()
        S[self.fixed, :] = 0.0
        self.S = S.tocsr()
        self.S.eliminate_zeros()
        self.O = np.zeros((len(self.observables), n))
        for row, weights in enumerate(self.observables.values()):
            for i, w in weights.items():
                self.O[row, i] = w

    def rhs(self, _t: float, y: np.ndarray) -> np.ndarray:
        z = np.append(y, 1.0)
        return self.S @ (self.k * z[self.first] * z[self.second])

    def jacobian(self, _t: float, y: np.ndarray) -> csc_matrix:
        n, m = len(y), len(self.k)
        z = np.append(y, 1.0)
        j = np.arange(m)
        dr = csc_matrix(
            (
                np.concatenate([self.k * z[self.second], self.k * z[self.first]]),
                (np.concatenate([j, j]), np.concatenate([self.first, self.second])),
            ),
            shape=(m, n + 1),
        )
        return (self.S @ dr[:, :n]).tocsc()

    def integrate(self, y0, times, rtol=1e-6, atol=1e-10) -> np.ndarray:
        """States (time, species) at `times`, starting from y0 at times[0].

        Tighter tolerances stall near the steady state: forward and reverse fluxes there reach
        2e4 uM/h and cancel, so round-off in dy/dt exceeds the requested local error.
        """
        solution = solve_ivp(
            self.rhs,
            (times[0], times[-1]),
            y0,
            method="Radau",
            t_eval=times,
            jac=self.jacobian,
            rtol=rtol,
            atol=atol,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution.y.T

    def outputs(self, states: np.ndarray) -> dict[str, np.ndarray]:
        """Observables, plus the model's output functions written out independently."""
        out = dict(zip(self.observables, (states @ self.O.T).T, strict=True))
        cell = 6.02214076e23 * 1e-12 * 1e-6  # molecules/cell per uM
        for name in ("BRAF", "CRAF", "RAS", "MEK", "DUSP", "EGFR", "GRB2", "SPRY", "SOS1", "ERK"):
            out[f"t{name}_obs"] = out[f"t{name}"] * cell
        for name in ("ERK", "MEK"):
            out[f"p{name}_obs"] = out[f"p{name}"] / out[f"t{name}"]
            out[f"p{name}_IF_obs"] = (
                self.params[f"p{name}_IF_scale"] * out[f"p{name}_obs"]
                + self.params[f"p{name}_IF_offset"]
            )
        out["pS1134SOS1_obs"] = out["pS1134SOS1"] / out["tSOS1"]
        return out


def clean(species: str) -> str:
    """Species pattern without compartment prefix or the $ that marks a clamped species."""
    return species.split("::")[-1].lstrip("$")


def network_signature(net: Network) -> dict:
    names = [clean(s) for s in net.species]
    if len(set(names)) != len(names):
        raise ValueError("species patterns are not unique")
    signature: dict = defaultdict(float)
    for left, right, rate in net.reactions:
        key = (tuple(sorted(names[i] for i in left)), tuple(sorted(names[i] for i in right)))
        signature[key] += rate
    return dict(signature)


def protocol(
    net: Network,
    rafi: float,
    meki: float,
    egf_ng_ml: float,
    adapt_h: float,
    equilibrium: np.ndarray | None = None,
    pulse_h: float = 2.0,
    n: int = 97,
):
    """The authors' protocol; returns (times, outputs, untreated steady state)."""
    if equilibrium is None:
        equilibrium = net.integrate(net.y0, np.array([0.0, 1000.0]))[-1]
    y = equilibrium.copy()
    y[net.index("RAFi(raf)")] = rafi
    y[net.index("MEKi(mek)")] = meki
    before = np.linspace(-adapt_h, 0.0, n)
    adapt = net.integrate(y, before)
    y = adapt[-1].copy()
    y[net.index("EGF(rtk)")] = egf_ng_ml / 6200.0  # ng/mL over g/mol is uM
    after = np.linspace(0.0, pulse_h, n)
    pulse = net.integrate(y, after)
    # As in the authors' tables, t = 0 is the last point before EGF is added.
    states = np.vstack([adapt, pulse[1:]])
    return np.concatenate([before, after[1:]]), net.outputs(states), equilibrium

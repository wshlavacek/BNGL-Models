"""Independent SciPy integration of EARM 2.0 (Lopez et al., 2013).

Level-1 check for verify_lopez2013.ipynb. The network is read from the SBML file that the
authors deposited in BioModels (MODEL1303010000, the M1a model), so neither the reactions
nor the rate laws come from the curated BNGL. The rate laws are evaluated from their MathML
and integrated with SciPy.

The deposited file covers only M1a. The other two models are derived from it:

- M2a (direct) is M1a without binding of anti-apoptotic proteins to active Bax and Bak and
  without auto-activation: six association rate constants are set to zero.
- M3a (indirect) is M1a without activation by tBid and without auto-activation (four rate
  constants set to zero), with reversible spontaneous activation of Bax and Bak added.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

SBML = "{http://www.sbml.org/sbml/level2}"
MATHML = "{http://www.w3.org/1998/Math/MathML}"
AUTO_ACTIVATION = ("bind_BaxA_BaxM_to_BaxABaxM_kf", "bind_BakA_BakM_to_BakABakM_kf")
EFFECTOR_BINDING = (
    "bind_BaxA_Bcl2_kf",
    "bind_BaxA_BclxLM_kf",
    "bind_BakA_BclxLM_kf",
    "bind_BakA_Mcl1_kf",
)
BID_ACTIVATION = ("bind_BidM_BaxM_to_BidMBaxM_kf", "bind_BidM_BakM_to_BidMBakM_kf")
SPONTANEOUS = 0.01  # /s, both directions; transloc_rates in the authors' shared.py
OBSERVABLES = {"mBid": ("Bid", "M"), "aSmac": ("Smac", "A"), "cPARP": ("PARP", "C")}


def expression(node) -> str:
    """Python source of a MathML element; the file uses minus, times and power only."""
    tag = node.tag.removeprefix(MATHML)
    if tag == "ci":
        name = node.text.strip()
        return f"y[{name[1:]}]" if re.fullmatch(r"s\d+", name) else f"p[{name!r}]"
    if tag == "cn":
        return repr(float(node.text))
    if tag != "apply":
        raise ValueError(f"unexpected MathML element {tag}")
    operator = node[0].tag.removeprefix(MATHML)
    symbol = {"minus": " - ", "times": " * ", "power": " ** "}[operator]
    return "(" + symbol.join(expression(child) for child in node[1:]) + ")"


class DepositedModel:
    """Species, parameters, stoichiometry and rate laws of the BioModels file."""

    def __init__(self, path: str | Path):
        model = ET.parse(path).getroot().find(f"{SBML}model")
        species = model.findall(f"{SBML}listOfSpecies/{SBML}species")
        assert [s.get("id") for s in species] == [f"s{i}" for i in range(len(species))]
        self.species = [s.get("name").replace(" ._br_", ".") for s in species]
        self.y0 = np.array([float(s.get("initialAmount")) for s in species])
        self.params = {
            p.get("id"): float(p.get("value"))
            for p in model.findall(f"{SBML}listOfParameters/{SBML}parameter")
        }
        reactions = model.findall(f"{SBML}listOfReactions/{SBML}reaction")
        self.reversible = [r.get("reversible") == "true" for r in reactions]
        self.stoich = np.zeros((len(species), len(reactions)))
        laws = []
        for j, reaction in enumerate(reactions):
            for side, sign in (("listOfReactants", -1), ("listOfProducts", 1)):
                for ref in reaction.findall(f"{SBML}{side}/{SBML}speciesReference"):
                    count = float(ref.get("stoichiometry", 1))
                    self.stoich[int(ref.get("species")[1:]), j] += sign * count
            laws.append(expression(reaction.find(f"{SBML}kineticLaw/{MATHML}math")[0]))
        self.rates = eval(f"lambda y, p: [{', '.join(laws)}]")  # built from MathML above

    def index(self, name: str) -> int:
        return self.species.index(name)

    def observable(self, name: str) -> np.ndarray:
        """Number of matching molecules in each species."""
        protein, state = OBSERVABLES[name]
        pattern = re.compile(rf"{protein}\([^)]*state={state}\)")
        return np.array([len(pattern.findall(s)) for s in self.species], dtype=float)

    def simulate(self, times, *, params=None, topology="embedded", ligand=None):
        """Observables at `times` for one of the three MOMP topologies."""
        p = {**self.params, **{k: v for k, v in (params or {}).items() if k in self.params}}
        off = {
            "embedded": (),
            "direct": AUTO_ACTIVATION + EFFECTOR_BINDING,
            "indirect": AUTO_ACTIVATION + BID_ACTIVATION,
        }[topology]
        p.update(dict.fromkeys(off, 0.0))
        switches = []
        if topology == "indirect":
            for protein in ("Bax", "Bak"):
                form = protein + "(bf=None, s1=None, s2=None, state={})"
                switches.append((self.index(form.format("M")), self.index(form.format("A"))))

        def rhs(_, y):
            dy = self.stoich @ np.array(self.rates(y, p))
            for inactive, active in switches:
                net = SPONTANEOUS * (y[inactive] - y[active])
                dy[inactive] -= net
                dy[active] += net
            return dy

        y0 = self.y0.copy()
        if ligand is not None:
            y0[self.index("L(bf=None)")] = ligand
        sol = solve_ivp(
            rhs, (0, times[-1]), y0, method="LSODA", t_eval=times, rtol=1e-10, atol=1e-6
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return {name: self.observable(name) @ sol.y for name in OBSERVABLES}

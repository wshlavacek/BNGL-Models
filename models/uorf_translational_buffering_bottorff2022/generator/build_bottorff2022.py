"""Write the BNGL file for models/uorf_translational_buffering_bottorff2022.

    python build_bottorff2022.py                          # regenerate the committed file
    python build_bottorff2022.py --codons 22 --out FILE   # another uORF2 length, rules only
    python build_bottorff2022.py --backward --out FILE    # with backward scanning

The rules are written once per nucleotide, so they are generated. They follow the Methods
("Kinetic modeling") of Bottorff et al. (2022). The authors' own files are not used.
"""

from __future__ import annotations

import argparse
import textwrap
from dataclasses import dataclass
from pathlib import Path

STEM = "uorf_translational_buffering_bottorff2022"
F = 30  # footprint of a 40S and of an 80S on the mRNA, nt
DEFAULT_CODONS = 21  # length of uORF2 in the simulations that the parameters were fitted with


@dataclass(frozen=True)
class Layout:
    """Positions on the mRNA, in nt from the cap (the nucleotide at the cap is 0)."""

    codons: int = DEFAULT_CODONS

    uorf1_stop = 23
    uorf2 = 25

    @property
    def uorf2_stop(self) -> int:
        return self.uorf2 + 3 * self.codons

    @property
    def stall(self) -> int:
        return self.uorf2_stop - 3

    @property
    def uorf3(self) -> int:
        return self.uorf2_stop + 6

    @property
    def uorf3_stop(self) -> int:
        return self.uorf3 + 9

    @property
    def main(self) -> int:
        return self.uorf2_stop + 141

    @property
    def main_stop(self) -> int:
        return self.main + 45

    @property
    def length(self) -> int:
        return self.main_stop + 3

    @property
    def orfs(self) -> list[tuple[int, int]]:
        return [
            (self.uorf2, self.uorf2_stop),
            (self.uorf3, self.uorf3_stop),
            (self.main, self.main_stop),
        ]

    @property
    def sites_80s(self) -> set[int]:
        """Positions an 80S can have: the codons of the three translated frames."""
        return {x for start, stop in self.orfs for x in range(start, stop + 1, 3)}


def r40s(**sites: str) -> str:
    return f"R40S({','.join(name + bond for name, bond in sites.items())})"


def mrna(sites: dict[int, str], cap: str = "") -> str:
    parts = [f"cap~{cap}"] if cap else []
    return f"MRNA({','.join(parts + [f'n{i}{bond}' for i, bond in sorted(sites.items())])})"


def rule_groups(lay: Layout, backward: bool) -> list[tuple[str, list[str]]]:
    """Rules as (comment, lines). Bond 1 holds the acting ribosome on the mRNA, 2 the one behind
    and 3 the one ahead; bond 4 joins it to the one behind and 5 to the one ahead; bond 6 is to a
    60S and 7 to a ternary complex."""
    n, sites80 = lay.length, lay.sites_80s
    stops = {lay.uorf1_stop, *(stop for _, stop in lay.orfs)}

    loading = [
        "R_bind_tc: R40S(isbi,tc) + TC(r) -> R40S(isbi,tc!7).TC(r!7) k_tc_bind",
        f"R_load: R40S(a,tc!7).TC(r!7) + {mrna({0: ''}, 'clear')} -> "
        f"R40S(a!1,tc!7).TC(r!7).{mrna({0: '!1'}, 'blocked')} k_cap_bind TotalRate",
    ]

    def move(name: str, x: int, y: int, k: str, is80: bool) -> list[str]:
        """Rules for one step from x to y, alone and out of a collision with the ribosome that
        is left behind (the one behind for a forward step, the one ahead for a backward one)."""
        forward = y > x
        if forward:
            clear = range(x + F, y + F)
            gate = ("blocked", "clear") if x < F <= y else ("", "")
        else:
            clear = range(y - F + 1, x - F + 1)
            gate = ("clear", "blocked") if y < F <= x else ("", "")
        empty = {i: "" for i in clear if 0 <= i < n}
        # An 80S keeps its 60S; a 40S must have none, and is no longer a terminating one
        left = {"isbi": "!+"} if is80 else {"isbi": "", "term": ""}
        right = {"isbi": "!+"} if is80 else {"isbi": "", "term": "~no"}
        before, after = {x: "!1", y: ""} | empty, {x: "", y: "!1"} | empty
        out = [
            f"R_{name}_n{x}: {r40s(a='!1', b='', f='', **left)}.{mrna(before, gate[0])} -> "
            f"{r40s(a='!1', b='', f='', **right)}.{mrna(after, gate[1])} {k}"
        ]
        z = x - F if forward else x + F
        if 0 <= z < n:
            bonds = ({"b": "!4", "f": ""}, "f") if forward else ({"b": "", "f": "!4"}, "b")
            other = {z: "!2"}
            out.append(
                f"R_{name}_hit_n{x}: {r40s(a='!1', **bonds[0], **left)}."
                f"{mrna(before | other, gate[0])}.R40S(a!2,{bonds[1]}!4) -> "
                f"{r40s(a='!1', b='', f='', **right)}."
                f"{mrna(after | other, gate[1])}.R40S(a!2,{bonds[1]}) {k}"
            )
        return out

    scanning = [line for x in range(n - 1) for line in move("scan", x, x + 1, "k_scan", is80=False)]
    scanning_back = [
        line for x in range(1, n) for line in move("backscan", x, x - 1, "k_backscan", is80=False)
    ]

    initiation = []
    for x, k in ((lay.uorf2, "uorf2"), (lay.uorf3, "uorf3"), (lay.main, "main")):
        for tag, b, f in (("", "", ""), ("_hit_behind", "!4", ""), ("_hit_ahead", "", "!5")):
            if b and x < F:
                continue
            others = {x - F: "!2"} if b else {x + F: "!3"} if f else {}
            link = ".R40S(a!2,f{})" if b else ".R40S(a!3,b{})" if f else ""
            m = mrna({x: "!1"} | others)
            initiation.append(
                f"R_start_{k}{tag}: {r40s(a='!1', b=b, f=f, isbi='', tc='!7')}.TC(r!7).{m}"
                f"{link.format(b or f)} + R60S(isbi) -> "
                f"{r40s(a='!1', b='', f='', isbi='!6', tc='')}.R60S(isbi!6).{m}"
                f"{link.format('')} + TC(r) k_start_{k} TotalRate"
            )

    elongation = []
    for start, stop in lay.orfs:
        for x in range(start, stop, 3):
            k = "k_elong_stall" if x == lay.stall else "k_elong"
            elongation += move("elongate", x, x + 3, k, is80=True)

    termination = [
        f"R_terminate_{name}: R40S(a!1,isbi!6,term~no).R60S(isbi!6).{mrna({x: '!1'})} -> "
        f"R40S(a!1,isbi,term~yes).{mrna({x: '!1'})} + R60S(isbi) + {product}() {k}"
        for name, x, k, product in (
            ("uorf2", lay.uorf2_stop, "k_term", "Peptide_uORF2"),
            ("uorf3", lay.uorf3_stop, "k_term", "Peptide_uORF3"),
            ("main", lay.main_stop, "k_term", "Protein"),
        )
    ]

    def leave(name: str, x: int, behind: str, ahead: str, tc: bool, k: str, extra: str) -> str:
        """A 40S leaves the mRNA. behind and ahead are "" (not hit), or the state of the isbi site
        of the ribosome it has collided with ("any", "40S" or "80S")."""
        isbi = {"any": "", "40S": ",isbi", "80S": ",isbi!+"}
        others = ({x - F: "!2"} if behind else {}) | ({x + F: "!3"} if ahead else {})
        gate = ("blocked", "clear") if x < F else ("", "")
        term = {"recycle": "~yes"}.get(name.split("_")[0], "")
        left = [
            r40s(
                a="!1",
                b="!4" if behind else "",
                f="!5" if ahead else "",
                isbi="",
                tc="!7" if tc else "",
                term=term,
            ),
            mrna({x: "!1"} | others, gate[0]),
        ]
        right = [mrna({x: ""} | others, gate[1])]
        if tc:
            left.insert(1, "TC(r!7)")
        if behind:
            left.append(f"R40S(a!2,f!4{isbi[behind]})")
            right.append(f"R40S(a!2,f{isbi[behind]})")
        if ahead:
            left.append(f"R40S(a!3,b!5{isbi[ahead]})")
            right.append(f"R40S(a!3,b{isbi[ahead]})")
        free = r40s(a="", b="", f="", isbi="", tc="", term="~no")
        return (
            f"R_{name}: {'.'.join(left)} -> {free}{' + TC(r)' if tc else ''} + "
            f"{'.'.join(right)}{extra} {k}"
        )

    recycling = []
    for name, x in (
        ("uorf2", lay.uorf2_stop),
        ("uorf3", lay.uorf3_stop),
        ("main", lay.main_stop),
    ):
        for tag, b, f in (
            ("", "", ""),
            ("_hit_behind", "any", ""),
            ("_hit_ahead", "", "any"),
            ("_hit_both", "any", "any"),
        ):
            if f and x + F >= n:
                continue
            recycling.append(leave(f"recycle_{name}{tag}", x, b, f, False, f"k_recycle_{name}", ""))

    def tc_states(x: int) -> list[tuple[str, bool]]:
        """A 40S is loaded with a TC and gives it up only by starting translation, so without
        backward scanning it can lack one only from the stop codon of uORF2 onward."""
        return [("_tc", True)] + ([("", False)] if backward or x >= lay.uorf2_stop else [])

    end = [
        leave(f"fall_off{tag}{hit}", n - 1, b, "", tc, "k_end", "")
        for tag, tc in tc_states(n - 1)
        for hit, b in (("", ""), ("_hit_behind", "any"))
    ]

    dissociation: dict[str, list[str]] = {
        "front_hit": [],
        "back_hit_80S": [],
        "both_hit_40S": [],
        "both_hit_80S": [],
    }
    for x in range(n - 1):
        for tag, tc in tc_states(x):
            for kind, lines in dissociation.items():
                behind = kind[-3:] if kind[-1] == "S" else ""
                ahead = "any" if kind.startswith(("front", "both")) else ""
                if (behind and x < F) or (ahead and x + F >= n):
                    continue
                if behind == "80S" and x - F not in sites80:
                    continue
                lines.append(
                    leave(
                        f"dissociate_{kind}{tag}_n{x}",
                        x,
                        behind,
                        ahead,
                        tc,
                        f"k_diss_{kind}",
                        " + Dissociated()",
                    )
                )

    def collide(name: str, x: int, isbi: str, k: str) -> str:
        both = mrna({x: "!1", x + F: "!3"})
        return (
            f"R_{name}_n{x}: R40S(a!1,f,isbi{isbi}).{both}.R40S(a!3,b) -> "
            f"R40S(a!1,f!5,isbi{isbi}).{both}.R40S(a!3,b!5) {k}"
        )

    collision = []
    for x in range(n - F):
        if x in stops:
            continue
        collision.append(collide("collide_40S", x, "", "k_scan"))
        if x in sites80:
            k = "k_elong_stall" if x == lay.stall else "k_elong"
            collision.append(collide("collide_80S", x, "!+", k))
    collision_back = [
        f"R_collide_backscan_n{x}: R40S(a!1,b,isbi).{mrna({x - F: '!2', x: '!1'})}.R40S(a!2,f) -> "
        f"R40S(a!1,b!4,isbi).{mrna({x - F: '!2', x: '!1'})}.R40S(a!2,f!4) k_backscan"
        for x in range(F + 1, n)
        if x not in stops
    ]

    groups = [
        (
            "Formation of the pre-initiation complex (PIC): a 40S, free or scanning, binds a TC. "
            "Then loading of a PIC at the cap, which is blocked until the ribosome has moved one "
            "footprint. TotalRate: the rate is k_cap_bind, not multiplied by the number of PICs.",
            loading,
        ),
        (
            "Scanning by 1 nt. The nucleotide one footprint ahead must be empty. The step from "
            "n29 clears the cap. In the second rule of each pair the 40S was hit by the ribosome "
            "behind it, and the bond between them breaks. A 40S that leaves a stop codon is no "
            "longer a terminating one.",
            scanning,
        ),
        (
            "Start codon selection: a 60S joins, the TC is released, and the bond to a ribosome "
            "behind or ahead breaks. It does not happen to a 40S that is hit on both sides. "
            "TotalRate: the rate does not depend on the number of free 60S.",
            initiation,
        ),
        (
            "Elongation by one codon. The three nucleotides beyond the footprint must be empty.",
            elongation,
        ),
        (
            "Termination: the 60S leaves and the 40S stays, marked as terminating.",
            termination,
        ),
        (
            "Recycling of a terminating 40S, alone or hit from either side or both. It competes "
            "with scanning away from the stop codon, and does not happen once a TC has bound.",
            recycling,
        ),
        ("A 40S that reaches the 3' end falls off.", end),
        (
            "Collision of a scanning 40S, or of an 80S, with a ribosome exactly one footprint "
            "ahead, at the rate of the step that is blocked. A ribosome on a stop codon does not "
            "start a collision.",
            collision,
        ),
        (
            "Dissociation of a scanning 40S that ran into the ribosome ahead of it.",
            dissociation["front_hit"],
        ),
        (
            "Dissociation of a scanning 40S that was hit from behind by an 80S.",
            dissociation["back_hit_80S"],
        ),
        (
            "Dissociation of a scanning 40S that is hit on both sides, with a 40S behind it.",
            dissociation["both_hit_40S"],
        ),
        (
            "Dissociation of a scanning 40S that is hit on both sides, with an 80S behind it.",
            dissociation["both_hit_80S"],
        ),
    ]
    if backward:
        groups[2:2] = [
            ("Backward scanning by 1 nt. The step to n29 blocks the cap.", scanning_back),
            ("Collision with a ribosome behind while scanning backward.", collision_back),
        ]
    return groups


HEADER = """\
begin model

#@title: Translational buffering by upstream open reading frames (Bottorff et al., 2022)

#@description: |
#  Ribosomes scan and translate one mRNA with the 5' leader of the human cytomegalovirus gene
#  UL4. A small subunit (40S) with a ternary complex (TC) loads at the cap, scans 1 nt at a
#  time, and can start translation at the second upstream open reading frame (uORF2), at uORF3
#  or at the main open reading frame. At the last codon of uORF2 the ribosome (80S) stalls for
#  about 1000 s. A ribosome covers 30 nt. One that reaches the ribosome ahead collides with it,
#  which is represented by a bond. Depending on the rate constants of dissociation, a scanning
#  40S leaves the mRNA after such a collision or waits in a queue. The question is what happens
#  to the output of the main frame when ribosome loading (k_cap_bind) falls, as it does in
#  stress. In the model selected here, collision-mediated 40S dissociation, the output rises
#  instead of falling (buffering), because fewer ribosomes stall and fewer collide with them.
#  The model is population-based (molecule counts, one mRNA) and simulated network-free.

#@note: |
#  One set of rules gives the five models of Fig. 1 in Bottorff et al. (2022); set the
#  parameters below to choose one. For the collision-mediated 40S dissociation, queuing-mediated
#  enhanced repression and 80S-hit dissociation models, these are the values fitted to
#  reporter measurements (Table 1). The other two were not fitted, and the values are examples
#  from Fig. 4. For 80S-hit dissociation, Table 1 gives k_recycle_uorf2 as 2, rounded; 1.7 is
#  from the authors' scripts. "=" means unchanged.
#                         collision  queuing  80S-hit  constitutive  regulated re-initiation
#    k_cap_bind           0.025      0.023    0.016    =             0.125
#    k_start_uorf2        0.5        0.5      0.1      5             200
#    k_start_uorf3        0          0        0        0             200
#    k_elong_stall        0.001      0.001    0.001    5             5
#    k_recycle_uorf2      5          5        1.7      45            2/99
#    k_recycle_uorf3      1000       1000     1000     1000          495
#    k_diss_front_hit     2          0        0        0             0
#    k_diss_back_hit_80S  0          0        2        0             0
#    k_diss_both_hit_40S  2          0        0        0             0
#    k_diss_both_hit_80S  2          0        2        0             0
#    TC_0                 100        100      100      100           varied, 1 to 1024

{length_note}
#@note: |
#  Simplifications of the rules that do not change the behavior. uORF1 is never translated in
#  the paper, so its start codon is left out. Its stop codon, n23, remains only as a place
#  where, as at the other stop codons, no collision starts. Dissociation has four rate
#  constants instead of ten, because the others are zero or equal to one of these in every
#  published simulation. An 80S occurs only on the codons of a translated frame, so rules for
#  an 80S elsewhere are left out.

#@keyword: |
#  translation, translation initiation, upstream open reading frame, uORF, translational
#  buffering, ribosome stalling, ribosome queuing, ribosome collision, scanning, re-initiation,
#  ternary complex, eIF2, integrated stress response, human cytomegalovirus, UL4, stochastic,
#  network-free simulation, NFsim, Homo sapiens

#@reference: |
#  Bottorff TA, Park H, Geballe AP, Subramaniam AR (2022). Translational buffering by ribosome
#  stalling in upstream open reading frames. PLoS Genet 18(10):e1010460.
#  doi:10.1371/journal.pgen.1010460
#  Authors' code: https://github.com/rasilab/bottorff_2022
"""

PARAMETERS = """\
begin parameters

  # Rate constant of loading of a PIC at a free cap. It is not multiplied by the number of PICs.
  # Fig. 4 in Bottorff et al. (2022) uses 2^-6 to 2^-2 /s.
  k_cap_bind  0.025  # /s

  # Rate constant of TC binding to a 40S. The TC and ribosome numbers below are scaled to one
  # mRNA.
  k_tc_bind  0.01  # /molecule/s

  # Rate constants of scanning, per nucleotide
{backscan}  k_scan  5  # /s

  # Rate constants of start codon selection. They compete with scanning, so 0.5 /s gives 10%
  # initiation at uORF2 and 200 /s gives 98% at the main frame.
  k_start_uorf2  0.5  # /s
  k_start_uorf3  0    # /s
  k_start_main   200  # /s

  # Rate constants of elongation, per codon, and at the last codon of uORF2
  k_elong        5      # /s
  k_elong_stall  0.001  # /s

  # Rate constant of termination
  k_term  1  # /s

  # Rate constants of recycling of a terminating 40S. They compete with scanning, so 5 /s means
  # that 50% continue to scan. They can start again if they bind a TC in time.
  k_recycle_uorf2  5     # /s
  k_recycle_uorf3  1000  # /s
  k_recycle_main   1000  # /s

  # Rate constant for a 40S to fall off at the 3' end
  k_end  1  # /s

  # Rate constants of dissociation of a scanning 40S after a collision: it ran into the ribosome
  # ahead (front), was hit by an 80S from behind (back), or both, with a 40S or 80S behind it
  k_diss_front_hit     2  # /s
  k_diss_back_hit_80S  0  # /s
  k_diss_both_hit_40S  2  # /s
  k_diss_both_hit_80S  2  # /s

  # Numbers of molecules
  MRNA_0  1    # molecules
  R40S_0  100  # molecules
  R60S_0  100  # molecules
  TC_0    100  # molecules

end parameters
"""

MOLECULES = """\
begin molecule types

{mrna}
  MRNA({sites})

  # Small subunit: A site (a), back or 5' side (b), front or 3' side (f), interface with the 60S
  # (isbi), site for a TC (tc), and whether it has just terminated (term)
  R40S(a,b,f,isbi,tc,term~no~yes)

  # Large subunit
  R60S(isbi)

  # Ternary complex eIF2-GTP-Met-tRNA
  TC(r)

  # Counters of finished proteins and peptides, and of 40S that dissociated after a collision
  Protein()
  Peptide_uORF2()
  Peptide_uORF3()
  Dissociated()

end molecule types
"""

OBSERVABLES = """\
begin observables

  # Proteins made from the main frame so far. The protein output in Bottorff et al. (2022) is
  # this number divided by the simulated time.
  Molecules Obs_Protein        Protein()
  Molecules Obs_Peptide_uORF2  Peptide_uORF2()
  Molecules Obs_Peptide_uORF3  Peptide_uORF3()
  Molecules Obs_Dissociated    Dissociated()

  # Scanning and elongating ribosomes on the mRNA, collided pairs, and free TC
  Molecules Obs_Scanning    R40S(a!+,isbi)
  Molecules Obs_Elongating  R40S(a!+,isbi!+)
  Molecules Obs_Collided    R40S(f!1).R40S(b!1)
  Molecules Obs_TC_free     TC(r)

end observables
"""

ACTIONS = """\
begin actions

  #@note: |
  #  The number of states is far too large to generate the network. -utl 6: the largest
  #  pattern has 5 molecules, and the traversal limit must be larger than that to be safe.
  #  -connect: NFsim works out once which rules can affect each other. This takes up to a minute
  #  and then speeds up the simulation about 20-fold, without changing the result.

  # Time course with the fitted parameters

  #@protocol: |
  #  One mRNA, empty at t = 0, is followed for 100,000 s with the fitted collision-mediated 40S
  #  dissociation model. Proteins are made in bursts between stalls of about 1000 s.

  simulate({method=>"nf",suffix=>"nfr",t_start=>0,t_end=>100000,n_steps=>200,seed=>1,\\
    gml=>2147483647,param=>"-utl 6 -connect"})

  # Protein output against ribosome loading

  #@protocol: |
  #  The five loading rates of Fig. 4 in Bottorff et al. (2022), 2^-6 to 2^-2 /s, each for
  #  1,000,000 s. Obs_Protein divided by 1,000,000 s is the protein output. It falls as loading
  #  increases, as in Fig. S2F (d_stall 60 nt, 10%). Each value is based on 300 to 1500 proteins
  #  made in bursts, so it varies by 10% to 20% between seeds.

  resetConcentrations()
  parameter_scan({parameter=>"k_cap_bind",\\
    par_scan_vals=>[0.015625,0.03125,0.0625,0.125,0.25],\\
    method=>"nf",suffix=>"scan",t_start=>0,t_end=>1000000,n_steps=>1,seed=>1,\\
    gml=>2147483647,param=>"-utl 6 -connect"})

end actions
"""


DEFAULT_LENGTH_NOTE = """\
#@note: |
#  The length of uORF2 is fixed in the rules: 21 codons, the length used for the fits (Table 1),
#  so the stall is 60 nt, or two footprints, from the start codon. The queuing model depends
#  strongly on this distance, and Fig. 6B gives 66 nt for the wild-type reporter. The
#  simulations of Fig. 4 also use 22 codons (4C, 4D and 4E) and 100 codons (4B), and those of
#  Fig. 6A 15 to 33 codons and backward scanning, which this file leaves out. The generator
#  writes these versions:
#    python generator/build_bottorff2022.py --codons 22 --out FILE
#    python generator/build_bottorff2022.py --backward --out FILE
"""


def length_note(lay: Layout, backward: bool) -> str:
    if lay.codons == DEFAULT_CODONS and not backward:
        return DEFAULT_LENGTH_NOTE
    text = (
        f"This version was written by the generator for a uORF2 of {lay.codons} codons, so the "
        f"stall is {lay.stall - lay.orfs[0][0]} nt from its start codon."
    )
    if backward:
        text += (
            " It has rules for backward scanning. Set k_backscan, which is 0; Bottorff et al. "
            "(2022) use up to 5 /s in Fig. 6A."
        )
    return "#@note: |\n" + "\n".join(f"#  {line}" for line in textwrap.wrap(text, 94)) + "\n"


def comment(text: str) -> str:
    return "\n".join(f"  # {line}" for line in textwrap.wrap(text, 94))


def build(codons: int = DEFAULT_CODONS, backward: bool = False, *, actions: bool = True) -> str:
    lay = Layout(codons)
    sites = ",".join(f"n{i}" for i in range(lay.length))
    frames = ", ".join(
        f"{name} from n{start} to n{stop}"
        for name, (start, stop) in zip(("uORF2", "uORF3", "main frame"), lay.orfs, strict=True)
    )
    mrna = comment(
        "mRNA: state of the cap, and nucleotides. n0 is at the cap. A ribosome is bound to the "
        "nucleotide in its A site. First nucleotides of the start and stop codons: "
        f"{frames}. The stall is at n{lay.stall}."
    )
    rules = "\n\n".join(
        comment(text) + "\n" + "\n".join(f"  {line}" for line in lines)
        for text, lines in rule_groups(lay, backward)
    )
    blocks = [
        HEADER.format(length_note=length_note(lay, backward)),
        PARAMETERS.format(backscan="  k_backscan  0  # /s\n" if backward else ""),
        MOLECULES.format(sites=f"cap~clear~blocked,{sites}", mrna=mrna),
        "begin seed species\n\n"
        f"  MRNA(cap~clear,{sites}) MRNA_0  # molecules\n"
        "  R40S(a,b,f,isbi,tc,term~no) R40S_0  # molecules\n"
        "  R60S(isbi) R60S_0  # molecules\n"
        "  TC(r) TC_0  # molecules\n\nend seed species\n",
        OBSERVABLES,
        f"begin reaction rules\n\n{rules}\n\nend reaction rules\n",
        "end model\n",
    ]
    if actions:
        blocks.append(ACTIONS)
    return "\n".join(blocks)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--codons", type=int, default=DEFAULT_CODONS)
    parser.add_argument("--backward", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        args.out.write_text(build(args.codons, args.backward, actions=False), encoding="utf-8")
    elif args.codons != DEFAULT_CODONS or args.backward:
        parser.error("--codons and --backward need --out")
    else:
        target = Path(__file__).resolve().parents[1] / f"{STEM}.bngl"
        target.write_text(build(), encoding="utf-8")


if __name__ == "__main__":
    main()

"""Write the BNGL file for models/ribosome_collision_quality_control_park2019.

    python build_park2019.py                       # regenerate the committed 60-codon file
    python build_park2019.py --full-length OUT     # the published 650-codon mRNA, for checking

The rules are written once per codon, so they are generated. They are transcribed from the
numbered equations in the Methods ("Kinetic reactions") of Park and Subramaniam (2019), and
codons are numbered from 1. The authors' own files are not used.
"""

from __future__ import annotations

import argparse
import textwrap
from pathlib import Path

STEM = "ribosome_collision_quality_control_park2019"
FOOTPRINT = 10
MAX_STALL = 10
SHORT = (60, 36)  # codons, first stall codon
FULL = (650, 401)

HEADER = """\
begin model

#@title: Ribosome collision quality control (Park and Subramaniam, 2019)

#@description: |
#  Ribosomes translate one mRNA that contains a stall: up to ten consecutive, slowly
#  translated codons. A ribosome covers 10 codons. A trailing ribosome that reaches the one
#  in front of it collides with it, which is represented by a bond between the two. Ribosomes
#  can terminate early (abort), at a rate that depends on whether they have been hit from the
#  back, from the front, on both sides or not at all. Choosing which of these four rate
#  constants are nonzero gives the four models of Fig. 3A in Park and Subramaniam (2019):
#  traffic jam (TJ), simple abortive termination (SAT), collision-stimulated abortive
#  termination (CSAT) and collide and abortive termination (CAT). The file is set to CSAT, in
#  which the leading ribosome of a collision aborts. As the initiation rate increases, the
#  rate of protein synthesis first rises and then falls, because every extra collision at the
#  stall removes a ribosome that would have finished. TJ, SAT and CAT show no such fall. With
#  a single stall codon the fall nearly disappears.
#  The model is population-based (molecule counts, one mRNA) and simulated network-free.

#@note: |
#  SHORTENED mRNA. The published mRNA has 650 codons with the stall after codon 400. This one
#  has 60 codons with the stall after codon 35, so that it runs in under a minute. The rules
#  and rate constants are the published ones, but the rates of protein synthesis differ:
#    CSAT  within about 5% up to an initiation rate of 0.125 /s, but with six stall codons 11%
#          too low at 0.25 /s and about 40% too low at 1 /s, because on a long mRNA the
#          ribosomes spread out before they reach the stall and collide less often
#    SAT   too high at all initiation rates, about 3-fold at low ones and 1.6-fold at 1 /s,
#          because ribosomes have fewer codons on which to abort
#    TJ, CAT  within about 8%
#  Do not compare this file with the published curves. generator/build_park2019.py
#  --full-length writes the 650-codon model, which does reproduce them, with one exception.

#@note: |
#  The exception is SAT in Fig. 3B at initiation rates of 0.125 and 0.25 /s, where the
#  published rates of protein synthesis are 5% and 9% higher than those of this model at 650
#  codons. In the authors' code, a ribosome that aborts at codon 11 marks the start region as
#  clear even if the next ribosome is already on it. After one such event, which is rare,
#  ribosomes initiate too often for the rest of the run. A lattice simulation with that rule
#  covers the published values (see verify_park2019.ipynb). At high initiation rates the rule
#  also raises the frequencies of collision and abortive termination in the authors' SAT and
#  CAT runs. Here abortive termination clears the start region only from codons 1 to 10, where
#  the ribosome covers it.

#@note: |
#  Transcription, mRNA decay and mRNA cleavage are left out. Their rates are zero in the
#  simulations of Fig. 3 in Park and Subramaniam (2019), so the cap, the backbone sites and
#  the poly(A) tail never change there. Fig. 4, on mRNA cleavage, needs them and cannot be
#  simulated with this file.

#@keyword: |
#  translation, ribosome stalling, ribosome collision, ribosome-associated quality control,
#  abortive termination, traffic jam, totally asymmetric simple exclusion process, TASEP,
#  stochastic, network-free simulation, NFsim, Saccharomyces cerevisiae

#@reference: |
#  Park H, Subramaniam AR (2019). Inverted translational control of eukaryotic gene
#  expression by ribosome collisions. PLoS Biol 17(9):e3000396.
#  doi:10.1371/journal.pbio.3000396
#  Authors' code: https://github.com/rasilab/ribosome_collisions_yeast
"""

PARAMETERS = """\
begin parameters

  # Rate constant of translation initiation. It applies to the free start region as a whole
  # and does not depend on the number of free ribosomes. Park and Subramaniam (2019) vary it
  # from 2^-8 to 2^0 /s.
  k_init  0.125  # /s

  # Rate constant of elongation at a normal codon
  k_elong  10  # /s

  # Rate constant of normal termination at the last codon
  k_term  1  # /s

  # Rate constant for passing the whole stall, and the number of codons it is spread over
  # (0 to 10). Each stall codon is translated at n_stall*k_stall, which keeps the mean time
  # spent at the stall fixed.
  k_stall  0.1  # /s
  n_stall  6    # dimensionless

  # Rate constants of abortive termination of a ribosome that has not been hit, was hit from
  # the back (by a trailing ribosome), from the front (it ran into a leading one), or both.
  # Fig. 3 in Park and Subramaniam (2019) uses, in this order:
  #   TJ    0,    0,    0, 0
  #   SAT   0.02, 0.02, 0, 0
  #   CSAT  0,    1,    0, 1
  #   CAT   0,    0,    1, 1
  k_abort_no_hit     0  # /s
  k_abort_back_hit   1  # /s
  k_abort_front_hit  0  # /s
  k_abort_both_hit   1  # /s

  # One mRNA is followed. The number of ribosomes has no effect as long as some are free;
  # at most {occupancy} fit on the mRNA.
  MRNA_0      1    # molecules
  Ribosome_0  100  # molecules

  # Rate constants of elongation at codons {first} to {last}: slow if the codon is in the stall
{stall}

end parameters
"""

OBSERVABLES = """\
begin observables

  # Full-length and aborted proteins made so far. The protein synthesis rate in Park and
  # Subramaniam (2019) is the first divided by the simulated time.
  Molecules Obs_Protein         Protein()
  Molecules Obs_AbortedProtein  AbortedProtein()

  # Ribosomes on the mRNA, and collided pairs of ribosomes
  Molecules Obs_Ribosome_bound  Ribosome(a!+)
  Molecules Obs_Collided_pairs  Ribosome(f!1).Ribosome(b!1)

end observables
"""

ACTIONS = """\
begin actions

  #@note: |
  #  The network is finite but large (184,445 states of the mRNA), so it is not generated.
  #  -utl 5: the largest pattern has 4 molecules, and NFsim's default traversal limit, 4, is
  #  one less than is safe. -connect: NFsim works out once which rules can affect each other,
  #  which speeds up a model with many rules and does not change the result.

  # Time course at one initiation rate

  #@protocol: |
  #  One mRNA, empty at t = 0, is followed for 10,000 s with the CSAT model and k_init =
  #  0.125 /s, near the maximum of protein synthesis.

  simulate({method=>"nf",suffix=>"nfr",t_start=>0,t_end=>10000,n_steps=>200,seed=>1,\\
    gml=>2147483647,param=>"-utl 5 -connect"})

  # Protein synthesis against initiation rate

  #@protocol: |
  #  The nine initiation rates of Fig. 3 in Park and Subramaniam (2019), each for 50,000 s.
  #  Obs_Protein divided by 50,000 s is the protein synthesis rate. It rises and then falls,
  #  as in the published CSAT curve, but the values at high k_init differ from it because the
  #  mRNA is shorter (see the header).

  resetConcentrations()
  parameter_scan({parameter=>"k_init",\\
    par_scan_vals=>[0.00390625,0.0078125,0.015625,0.03125,0.0625,0.125,0.25,0.5,1],\\
    method=>"nf",suffix=>"scan",t_start=>0,t_end=>50000,n_steps=>1,seed=>1,\\
    gml=>2147483647,param=>"-utl 5 -connect"})

end actions
"""


def ribosome(a: str = "", b: str = "", f: str = "") -> str:
    return f"Ribosome(a{a},b{b},f{f})"


def mrna(sites: dict[int, str], start: str = "") -> str:
    parts = [f"start~{start}"] if start else []
    return f"MRNA({','.join(parts + [f'c{i}{bond}' for i, bond in sorted(sites.items())])})"


def rule_groups(length: int, first_stall: int) -> list[tuple[str, list[str]]]:
    """Rules as (comment, lines). Bond 1 holds the acting ribosome, 2 the one behind, 3 the one
    ahead; bond 4 joins it to the one behind and bond 5 to the one ahead."""
    d = FOOTPRINT
    codons = range(1, length + 1)

    def k(i: int) -> str:
        return f"k_elong_c{i}" if first_stall <= i < first_stall + MAX_STALL else "k_elong"

    initiation = [
        f"R_initiate: Ribosome(a) + {mrna({1: ''}, 'clear')} -> "
        f"Ribosome(a!1).{mrna({1: '!1'}, 'blocked')} k_init TotalRate"
    ]

    elongation, elongation_hit = [], []
    for i in codons[:-1]:
        ahead = {i + d: ""} if i + d <= length else {}
        before, after = {i: "!1", i + 1: "", **ahead}, {i: "", i + 1: "!1", **ahead}
        gate = ("blocked", "clear") if i == d else ("", "")
        elongation.append(
            f"R_elongate_c{i}: {ribosome('!1')}.{mrna(before, gate[0])} -> "
            f"{ribosome('!1')}.{mrna(after, gate[1])} {k(i)}"
        )
        if i > d:
            behind = {i - d: "!2"}
            elongation_hit.append(
                f"R_elongate_hit_c{i}: "
                f"{ribosome('!1', '!4')}.{mrna(before | behind)}.Ribosome(a!2,f!4) -> "
                f"{ribosome('!1')}.{mrna(after | behind)}.Ribosome(a!2,f) {k(i)}"
            )

    pair = {length - d: "!2", length: "!1"}
    freed = {length - d: "!2", length: ""}
    termination = [
        f"R_terminate: {ribosome('!1')}.{mrna({length: '!1'})} -> "
        f"{ribosome()} + {mrna({length: ''})} + Protein() k_term",
        f"R_terminate_hit: {ribosome('!1', '!4')}.{mrna(pair)}.Ribosome(a!2,f!4) -> "
        f"{ribosome()} + {mrna(freed)}.Ribosome(a!2,f) + Protein() k_term",
    ]

    collision = []
    for i in range(1, length - d + 1):
        both = mrna({i: "!1", i + d: "!3"})
        collision.append(
            f"R_collide_c{i}: Ribosome(a!1,f).{both}.Ribosome(a!3,b) -> "
            f"Ribosome(a!1,f!5).{both}.Ribosome(a!3,b!5) {k(i)}"
        )

    abort: dict[str, list[str]] = {"no": [], "back": [], "front": [], "both": []}
    for i in codons:
        gate = ("blocked", "clear") if i <= d else ("", "")
        has_back, has_front = i > d, i + d <= length
        for kind in abort:
            back, front = kind in ("back", "both"), kind in ("front", "both")
            if (back and not has_back) or (front and not has_front):
                continue
            others = ({i - d: "!2"} if back else {}) | ({i + d: "!3"} if front else {})
            left = [
                ribosome("!1", "!4" if back else "", "!5" if front else ""),
                mrna({i: "!1"} | others, gate[0]),
            ]
            right = [mrna({i: ""} | others, gate[1])]
            if back:
                left.append("Ribosome(a!2,f!4)")
                right.append("Ribosome(a!2,f)")
            if front:
                left.append("Ribosome(a!3,b!5)")
                right.append("Ribosome(a!3,b)")
            abort[kind].append(
                f"R_abort_{kind}_hit_c{i}: {'.'.join(left)} -> "
                f"{ribosome()} + {'.'.join(right)} + AbortedProtein() k_abort_{kind}_hit"
            )

    return [
        (
            "Initiation at a free start region, which is then blocked (Eq. 2 in Park and "
            "Subramaniam (2019)). TotalRate: the rate is k_init, not k_init times the number of "
            "free ribosomes.",
            initiation,
        ),
        (
            "Elongation of a ribosome that is not in a collision. The codon one footprint ahead "
            f"must be empty. The step from codon {d} clears the start region (Eqs. 3 and 4; Eq. "
            "4 has codons 9 and 10, but the text counts from the start codon as 0, and ribosomes "
            "could otherwise be 9 codons apart).",
            elongation,
        ),
        (
            "Elongation of a ribosome that was hit from the back; the collision bond breaks "
            "(Eq. 5).",
            elongation_hit,
        ),
        (
            "Normal termination, without and with a collided ribosome behind (Eqs. 6 and 7).",
            termination,
        ),
        (
            "Collision of a ribosome with one exactly one footprint ahead. The rate constant is "
            "that of the elongation step that is blocked (Eq. 8).",
            collision,
        ),
        (
            "Abortive termination of a ribosome that has not been hit (Eq. 16). Within the first "
            f"{d} codons this also clears the start region (not in Eq. 16).",
            abort["no"],
        ),
        (
            "Abortive termination of a ribosome hit from the back, the leading one of a collision "
            "(Eq. 17).",
            abort["back"],
        ),
        (
            "Abortive termination of a ribosome hit from the front, the trailing one of a "
            "collision (Eq. 18, whose product should read R(a!3,b), not R(a!3,f)).",
            abort["front"],
        ),
        ("Abortive termination of a ribosome hit on both sides (Eq. 19).", abort["both"]),
    ]


def comment(text: str) -> str:
    return "\n".join(f"  # {line}" for line in textwrap.wrap(text, 94))


def all_sites(length: int, start: str) -> str:
    return ",".join([start] + [f"c{i}" for i in range(1, length + 1)])


def build(length: int = SHORT[0], first_stall: int = SHORT[1], *, actions: bool = True) -> str:
    stall = "\n".join(
        f"  k_elong_c{first_stall + j}  if(n_stall>={j + 1},n_stall*k_stall,k_elong)  # /s"
        for j in range(MAX_STALL)
    )
    blocks = [
        HEADER,
        PARAMETERS.format(
            occupancy=-(-length // FOOTPRINT),
            first=first_stall,
            last=first_stall + MAX_STALL - 1,
            stall=stall,
        ),
        "begin molecule types\n\n"
        "  # Ribosome: A site (a), back or mRNA exit side (b), front or mRNA entry side (f)\n"
        "  Ribosome(a,b,f)\n\n"
        "  # mRNA: start region and codons. Codon i is bound by the A site of the ribosome on it.\n"
        f"  MRNA({all_sites(length, 'start~clear~blocked')})\n\n"
        "  # Full-length and aborted proteins, which only count events\n"
        "  Protein()\n  AbortedProtein()\n\nend molecule types\n",
        "begin seed species\n\n"
        f"  MRNA({all_sites(length, 'start~clear')}) MRNA_0  # molecules\n"
        "  Ribosome(a,b,f) Ribosome_0  # molecules\n\nend seed species\n",
        OBSERVABLES,
        "begin reaction rules\n\n"
        + "\n\n".join(
            comment(text) + "\n" + "\n".join(f"  {line}" for line in lines)
            for text, lines in rule_groups(length, first_stall)
        )
        + "\n\nend reaction rules\n",
        "end model\n",
    ]
    if actions:
        blocks.append(ACTIONS)
    return "\n".join(blocks)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--full-length", type=Path, metavar="OUT")
    out = parser.parse_args().full_length
    if out:
        out.write_text(build(*FULL, actions=False), encoding="utf-8")
    else:
        target = Path(__file__).resolve().parents[1] / f"{STEM}.bngl"
        target.write_text(build(), encoding="utf-8")


if __name__ == "__main__":
    main()

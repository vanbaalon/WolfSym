"""Differential tests of the η-module against the Mathematica prototype
QSCWeakCoupling2.m (weak-coupling QSC; Gromov et al.).

    python -m tests.differential.eta_proto.cases gen      # writes cases.json
    (run proto.wl in a Wolfram kernel with the package; writes proto_out.json)
    python -m tests.differential.eta_proto.cases check    # compares

Notation map: eta(u + c, s1, ..., sk) with a negative index for a twist -1 <->
\\[Eta][{z1..zk},{|s1|..|sk|}][u + c]; zeta / MZV <-> \\[Zeta][...].
"""

import json
import random
import re
import sys
from pathlib import Path

import wolfsymb as ws
from wolfsymb.eta import EtaAlgebra

HERE = Path(__file__).parent
u = ws.symbol("u")
I = ws.I


def to_proto(e) -> str:
    t = ws.to_mathematica(e)
    def rep(m):
        arg, idx = m.group(1), [int(x) for x in m.group(2).split(",")]
        z = ",".join("-1" if s < 0 else "1" for s in idx)
        s = ",".join(str(abs(s)) for s in idx)
        return f"\\[Eta][{{{z}}},{{{s}}}][{arg}]"
    return re.sub(r"eta\[([^,\[\]]+),\s*([-\d,\s]+)\]", rep, t)


def from_proto(t: str):
    t = t.replace(" ", "").replace("\n", "")
    t = t.replace("\u03b7", "\\[Eta]").replace("\u03b6", "\\[Zeta]")  # literal η, ζ (UTF-8 output)
    # z^(-I u) is a formal character in the prototype: z1^(-I u) z2^(-I u) = (z1 z2)^(-I u), so the
    # (-1)^(+-2 I u) that Mathematica forms from two (-1)^(-I u) factors is 1^(-I u) = 1.
    t = re.sub(r"\(-1\)\^\(\((-?)2\*I\)\*u\)", "1", t)
    if "^((" in t and "I)*u)" in t:
        raise ValueError("unsupported twist character in prototype output")
    def eta_rep(m):
        z = [int(x) for x in m.group(1).split(",")] if m.group(1) else []
        s = [int(x) for x in m.group(2).split(",")] if m.group(2) else []
        if not s:
            return "1"
        idx = ",".join(str(-a if b == -1 else a) for a, b in zip(s, z))
        return f"eta[{m.group(3)},{idx}]"
    t = re.sub(r"\\\[Eta\]\[\{([-\d,]*)\},\{([-\d,]*)\}\]\[([^\[\]]+)\]", eta_rep, t)
    t = re.sub(r"\\\[Eta\]\[\{([-\d,]*)\}\]\[([^\[\]]+)\]", lambda m: f"eta[{m.group(2)},{m.group(1)}]", t)
    t = re.sub(r"\\\[Zeta\]\[([-\d,]+)\]",
               lambda m: f"Zeta[{m.group(1)}]" if "," not in m.group(1) and not m.group(1).startswith("-")
               else f"MZV[{m.group(1)}]", t)
    return ws.from_mathematica(t)


def random_word(rng, max_depth=3, twisted=True):
    k = rng.randint(1, max_depth)
    letters = [rng.randint(1, 3) * (rng.choice([1, -1]) if twisted else 1) for _ in range(k)]
    if letters[0] == 1:
        letters[0] = 2
    return letters


def gen(n_sigma=120, n_stuffle=60, seed=11):
    rng = random.Random(seed)
    coeffs = ["1", "u", "u^2", "u^3", "1/u", "1/u^2", "1/u^3", "1/(u+I)", "1/(u+I)^2", "1/(u-I)^2", "u+1/u^2"]
    cases = []
    for i in range(n_sigma):
        w = random_word(rng, twisted=i % 3 != 0)
        shift = rng.choice(["0", "I", "-I", "2*I"])
        f = ws.parse(f"({rng.choice(coeffs)})*eta(u + {shift}, {', '.join(map(str, w))})")
        cases.append({"op": "sigma", "in": str(f), "proto": to_proto(f)})
    for i in range(n_stuffle):
        a, b = random_word(rng), random_word(rng)
        f = ws.parse(f"eta(u, {', '.join(map(str, a))})*eta(u, {', '.join(map(str, b))})")
        cases.append({"op": "stuffle", "in": str(f), "proto": to_proto(f)})
    (HERE / "cases.json").write_text(json.dumps(cases, indent=1))
    print(f"wrote {len(cases)} cases")


def check():
    """Compare; returns (agree, zero_modes, outside, bad)."""
    cases = json.loads((HERE / "cases.json").read_text())
    out = json.loads((HERE / "proto_out.json").read_text())
    E = EtaAlgebra(u)  # the prototype's Sigma convention
    agree = zero_modes = outside = 0
    bad = []
    for c, o in zip(cases, out):
        # Outside the prototype's domain: Sigma left unevaluated (poles away from u = 0 after a
        # shift), or a twisted word without its character z^(-I u) (the prototype's twisted
        # Sigma assumes the character; its result does not solve the difference equation).
        if o.startswith("$Failed") or "\\[CapitalSigma]" in o or "(-1)^" in o:
            outside += 1
            continue
        theirs = from_proto(o)
        f = ws.parse(c["in"])
        ours = E.Sigma(f) if c["op"] == "sigma" else E.canonical(f)
        d = E.canonical(ours - theirs)
        if d == 0:
            agree += 1
        elif c["op"] == "sigma" and u not in ws.free_symbols(d):
            zero_modes += 1  # a constant: the zero-mode
        else:
            bad.append((c["in"], str(d)[:200]))
    print(f"{len(cases)} cases: {agree} identical, {zero_modes} differ by a constant zero-mode, "
          f"{outside} outside the prototype's domain, {len(bad)} disagreements")
    for b in bad[:10]:
        print("  ", b)
    return agree, zero_modes, outside, bad


if __name__ == "__main__":
    {"gen": gen, "check": check}[sys.argv[1]]()

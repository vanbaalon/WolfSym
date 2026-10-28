"""Fuzz of the exact-value probe (cpp/simplify/valueprobe.cpp, W10-7): whenever simppipe.values_possible(e) says a stage
cannot match, the Python stage must return e itself. Usage: probe_fuzz.py SEED N  (prints the number of violations)."""
import random
import sys

import wolfsymb as w
from wolfsymb import simppipe, specialvalues, trig

ATOMS = ["x", "y", "t", "pi", "1", "2", "1/2", "1/3", "3/5", "1/5", "5/12", "I", "E", "0", "-1", "sqrt(2)", "sqrt(3)", "zeta(2)"]
HEADS1 = ["sin", "cos", "tan", "sec", "csc", "cot", "asin", "acos", "atan", "exp", "log", "sinh", "gamma", "Gamma",
          "airyAi", "besselJ0", "sqrt", "abs"]


def gen(r, d):
    if d == 0 or r.random() < 0.25:
        return r.choice(ATOMS)
    k = r.random()
    a = gen(r, d - 1)
    if k < 0.40:
        return f"{r.choice(HEADS1)}({a})"
    b = gen(r, d - 1)
    if k < 0.55:
        return f"({a})*({b})"
    if k < 0.70:
        return f"({a})+({b})"
    if k < 0.78:
        return f"({a})^({r.choice(['2', '3', '-1', '1/2', 'x'])})"
    if k < 0.85:
        return f"polygamma({r.choice(['0', '1', '2'])}, {r.choice(['1/4', '3/4', '1/2', 'x', '2'])})"
    if k < 0.92:
        return f"({r.choice(['sin', 'cos', 'tan'])}({r.choice(['pi', 'x', 'x*pi', '2*pi*x', 'pi/5', '3*pi/8', 'x+y', '2*x+3*y', 'x^2', 'x/3'])}))*({b})"
    return f"({a})/({b})"


def main(seed, n):
    r = random.Random(seed)
    bad = skipped = tested = 0
    for _ in range(n):
        text = gen(r, r.randint(1, 4))
        try:
            e = w.parse(text)
        except Exception:
            continue
        sv, ex = simppipe.values_possible(e)
        tested += 1
        if sv and ex:
            continue
        skipped += 1
        try:
            if not sv and specialvalues.special_values(e) is not e and specialvalues.special_values(e) != e:
                bad += 1
                print("SV", text)
            if not ex and trig.exact_values(e) is not e and trig.exact_values(e) != e:
                bad += 1
                print("EX", text)
        except Exception as exc:       # the reference raising on a skipped input would also be a difference
            bad += 1
            print("ERR", text, type(exc).__name__)
    print(f"seed {seed}: {tested} expressions, {skipped} probed negative, {bad} violations")


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))

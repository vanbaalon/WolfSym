"""Homotopy classes of paths for the Appell F1 arrangement and sheet decisions (HG5 follow-up; HGE-1 §9.2).

The singular locus of Appell F1 is the line arrangement x y (x - 1)(y - 1)(x - y) = 0. Its complement in C^2 is
M = M_{0,5} = {(x, y): x, y not in {0, 1}, x != y}, the configuration space of two ordered points x, y in C minus
{0, 1}. A path in M is a motion of the four points 0, 1, x, y in the plane in which 0 and 1 stay put and no two
points meet, i.e. a pure braid on four strands; pi_1(M) = F_3 (y around 0, 1, x) semidirect F_2 (x around 0, 1)
embeds in the pure braid group P_4 (Fadell-Neuwirth). This module computes, for an exact polygonal path in M:

1. its **braid word** (Artin generators sigma_1..sigma_3): the four points are ordered by the real linear functional
   L(p) = Im p - Re p (ties broken by Re p, an infinitesimal perturbation of L, so the projection is always generic);
   on every segment both coordinates are linear in t, so the crossing times are exact rationals; a crossing of the
   strands at positions k, k + 1 is sigma_k when the left strand has the larger K(p) = Re p + Im p at that moment and
   sigma_k^-1 otherwise; two strands that meet (equal L and K) mean the path meets the locus (UnsupportedDomainError);
2. its **class**: the Artin action of the braid on the free group F_4 = <x_1, .., x_4> (Artin's representation is
   faithful, so two loops are homotopic iff the reduced images of the four generators agree: an exact decision);
3. a **normal form** in pi_1(M, b*) = F_3 x| F_2 by combing: the loop is l = l_y . l_x where l_x moves x (y parked
   far away) and l_y moves y with x at rest; l_x is a word in x1, x0 (x around 1, x around 0) and l_y a word in y1,
   y0, yx (y around 1, 0, x).

**Base point and generators.** Every loop is based at b* = (i/8, 1/16 + i/4) (inside the unit bidisk, where F1's
series converges; the order by L there is 1 < 0 < x < y). The generators are the straight lassos from b*: ``x1``
(``x0``) moves x straight from i/8 towards 1 (0), once counter-clockwise around it on a small circle and straight
back, y at rest; ``y1``, ``y0``, ``yx`` move y from 1/16 + i/4 around 1, 0 or the point x = i/8, x at rest (these are
Artin's standard generators for this projection). A loop at another base point B, or a path between two points, is
brought to b* by a canonical connector (the straight segment from b*, or a fixed detour when that segment meets the
locus); classes are therefore canonical, words are canonical up to that fixed choice.

**What is decided.**

- ``loop_class(loop) == loop_class(loop2)``: exact homotopy of loops (same base point) in M.
- ``PathClass.trivial``: the loop is null-homotopic: the continuation of the *whole solution space* of the F1
  system along it is the identity, and two paths with this loop as difference give the same continuation of every
  solution (homotopy invariance; no numerics involved).
- ``PathClass.local``: the loop lies in the local fundamental group at the origin, N = pi_1(D minus the locus) for a
  disk D of the lines through 0 (loops of x and y that stay near the origin: around x = 0, y = 0, x = y); decided
  exactly as the stabilizer of the curve x_2 x_3 x_4 around the cluster {0, x, y}. F1 itself is analytic at the
  origin, so such loops do not change the continuation of F1 (but in general they do change the other solutions).
- ``germ_class(g)``: the class of the germ's path followed by the principal path back (radial from the origin; on a
  cut the limit-from-below path of appell.below_path); ``local`` = the germ is on the principal sheet of F1
  (certified, sufficient condition).
- ``compare_germs`` / ``MultiGerm.same_sheet``: "same" when the two paths differ by a loop in N (certified equal
  germs of F1), "different" when the certified germ vectors Y = (theta^s F) are disjoint balls in some entry
  (certified different sheets), otherwise "undecided" (non-homotopic paths whose values agree to the working
  precision: the monodromy may be trivial on this germ, e.g. finite monodromy groups at rational parameters).
- ``same_continuation(H, path1, path2)``: the same for the whole solution space (the transport matrices of two
  paths with common endpoints): "same" iff homotopic, "different" when T(path1) - T(path2) excludes 0 in an entry,
  else "undecided".

Only the F1 arrangement in the variables (x, y) of the series is supported (other arrangements raise
UnsupportedDomainError and the abelian winding vector of MultiGerm remains the only label).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

from ..errors import UnsupportedDomainError
from .continuation import QQi, _need_qqi

__all__ = ["PathClass", "SheetDecision", "BASE_POINT", "braid_word", "artin_action", "loop_class", "path_class",
           "germ_class", "compare_germs", "same_continuation", "is_f1_arrangement"]

BASE_POINT = (QQi(0, Fraction(1, 8)), QQi(Fraction(1, 16), Fraction(1, 4)))
_STRANDS = ("1", "0", "x", "y")                    # order by L at the base point: positions 1..4
_FIBER_NAMES = {1: "y1", 2: "y0", 3: "yx"}
_BASE_NAMES = {1: "x1", 2: "x0"}
# tie-breaking functionals M = a Re + b Im (independent of L = Im - Re), tried in turn on a degenerate projection
_TIE_BREAKS = ((1, 0), (1, 3), (2, -5), (3, 7), (-4, 9))


class _Degenerate(Exception):
    pass


# ============================================================================================== free groups

def _reduce(w) -> tuple:
    out = []
    for g in w:
        if out and out[-1] == -g:
            out.pop()
        else:
            out.append(g)
    return tuple(out)


def _inv(w) -> tuple:
    return tuple(-g for g in reversed(w))


def _subst(images: dict, w) -> tuple:
    out = []
    for g in w:
        out.extend(images[g] if g > 0 else _inv(images[-g]))
    return _reduce(out)


def _kill(w, k: int) -> tuple:
    return _reduce(g for g in w if abs(g) != k)


def _sigma(k: int, s: int, n: int = 4) -> dict:
    img = {i: (i,) for i in range(1, n + 1)}
    if s > 0:
        img[k] = (k, k + 1, -k)
        img[k + 1] = (k,)
    else:
        img[k] = (k + 1,)
        img[k + 1] = (-(k + 1), k, k + 1)
    return img


def artin_action(word, n: int = 4) -> dict:
    """The Artin automorphism of F_n of a braid word [(k, +-1), ...] (time order; phi_w = phi_s1 o ... o phi_sm):
    {generator: reduced image}."""
    imgs = {i: (i,) for i in range(1, n + 1)}
    for k, s in word:
        sk = _sigma(k, s, n)
        imgs = {i: _subst(imgs, sk[i]) for i in range(1, n + 1)}
    return imgs


def _conj_part(img, k: int) -> tuple:
    """U with img = U x_k U^-1 (reduced; U does not end in x_k^+-1)."""
    m = len(img) // 2
    if len(img) % 2 != 1 or img[m] != k or img[m + 1:] != _inv(img[:m]):
        raise ArithmeticError("not a conjugate of a generator (the braid is not pure)")
    return img[:m]


def _fmt(word, names) -> str:
    if not word:
        return "1"
    parts = []
    i = 0
    while i < len(word):
        g = word[i]
        j = i
        while j < len(word) and word[j] == g:
            j += 1
        e = (j - i) * (1 if g > 0 else -1)
        parts.append(names[abs(g)] + ("" if e == 1 else f"^{e}"))
        i = j
    return "*".join(parts)


# ============================================================================================== braids of motions

def _pt(q: QQi) -> tuple:
    return (Fraction(q.re), Fraction(q.im))


def _strand_points(p) -> dict:
    x, y = p
    return {"1": (Fraction(1), Fraction(0)), "0": (Fraction(0), Fraction(0)), "x": _pt(x), "y": _pt(y)}


def _key(c, tb):
    re, im = c
    return (im - re, tb[0] * re + tb[1] * im)


def _order(p, tb) -> list:
    pts = _strand_points(p)
    keys = {s: _key(pts[s], tb) for s in _STRANDS}
    if len(set(keys.values())) < 4:
        raise UnsupportedDomainError(f"the point {tuple(str(c) for c in p)} lies on the F1 singular locus "
                                     "x y (x - 1)(y - 1)(x - y) = 0")
    return sorted(_STRANDS, key=lambda s: keys[s])


def _segment_events(P, Q, tb) -> list:
    a, b = _strand_points(P), _strand_points(Q)
    events = []
    for i in range(4):
        for j in range(i + 1, 4):
            si, sj = _STRANDS[i], _STRANDS[j]
            (ri, ii), (rj, ij) = a[si], a[sj]
            dri, dii = b[si][0] - ri, b[si][1] - ii
            drj, dij = b[sj][0] - rj, b[sj][1] - ij
            A = (ii - ri) - (ij - rj)
            B = (dii - dri) - (dij - drj)
            C = tb[0] * (ri - rj) + tb[1] * (ii - ij)
            D = tb[0] * (dri - drj) + tb[1] * (dii - dij)
            if B == 0:
                if A == 0 and D != 0:
                    t0 = -C / D
                    if 0 <= t0 <= 1:
                        raise UnsupportedDomainError("the path meets the F1 singular locus (two of the points 0, 1, "
                                                     "x, y coincide)")
                elif A == 0 and C == 0:
                    raise UnsupportedDomainError("the path runs along the F1 singular locus")
                continue
            t0 = -A / B
            t1 = -(C + D * t0) / B
            if (t0, t1) <= (0, 0) or (t0, t1) >= (1, 0):
                if (t0, t1) == (0, 0) or (t0, t1) == (1, 0):
                    raise UnsupportedDomainError("a vertex of the path lies on the F1 singular locus")
                continue
            events.append((t0, t1, si, sj))
    events.sort(key=lambda e: (e[0], e[1]))
    return events


def _K(P, Q, s, t) -> Fraction:
    a, b = _strand_points(P)[s], _strand_points(Q)[s]
    re = a[0] + t * (b[0] - a[0])
    im = a[1] + t * (b[1] - a[1])
    return re + im


def _braid_tb(path, tb):
    order = _order(path[0], tb)
    start = list(order)
    word = []
    for P, Q in zip(path, path[1:]):
        if P == Q:
            continue
        _order(Q, tb)
        evs = _segment_events(P, Q, tb)
        for n, (t0, t1, si, sj) in enumerate(evs):
            if n + 1 < len(evs) and (evs[n + 1][0], evs[n + 1][1]) == (t0, t1) and \
                    {si, sj} & {evs[n + 1][2], evs[n + 1][3]}:
                raise _Degenerate()
            pi, pj = order.index(si), order.index(sj)
            if abs(pi - pj) != 1:
                raise _Degenerate()
            k = min(pi, pj)
            left, right = order[k], order[k + 1]
            kl, kr = _K(P, Q, left, t0), _K(P, Q, right, t0)
            if kl == kr:
                raise UnsupportedDomainError("the path meets the F1 singular locus (two of the points 0, 1, x, y "
                                             "coincide)")
            word.append((k + 1, 1 if kl > kr else -1, left, right))
            order[k], order[k + 1] = right, left
    return start, order, word


def braid_word(path) -> tuple:
    """(start order, end order, crossings) of the motion of the points 0, 1, x, y along the exact polygon ``path``
    (points (x, y)): crossings [(k, sign, left strand, right strand)] in time order (see the module docstring)."""
    pts = [tuple(_need_qqi(c) for c in p) for p in path]
    for tb in _TIE_BREAKS:
        try:
            return _braid_tb(pts, tb)
        except _Degenerate:
            continue
    raise UnsupportedDomainError("braid_word: degenerate projection for every tie-breaking functional")


# ============================================================================================== classes

@dataclass(frozen=True)
class PathClass:
    """The homotopy class of a loop at the base point b* = (i/8, 1/16 + i/4) in the complement of the F1 arrangement.

    ``images``: the Artin automorphism (reduced images of x_1..x_4: the exact invariant, compared by ``==``);
    ``fiber`` / ``base``: the combed normal form l = l_y . l_x (words as tuples of signed generator indices;
    ``text`` renders them with y1, y0, yx (y around 1, 0, x) and x1, x0 (x around 1, 0)); ``trivial``: null-homotopic;
    ``local``: in the local group of the origin (F1 itself returns to its germ); ``braid``: the braid word."""

    images: tuple
    fiber: tuple
    base: tuple
    braid: tuple = field(compare=False)

    @property
    def trivial(self) -> bool:
        return all(img == (i,) for i, img in enumerate(self.images, 1))

    @property
    def local(self) -> bool:
        imgs = dict(enumerate(self.images, 1))
        return _subst(imgs, (2, 3, 4)) == (2, 3, 4)

    @property
    def fiber_text(self) -> str:
        return _fmt(self.fiber, _FIBER_NAMES)

    @property
    def base_text(self) -> str:
        return _fmt(self.base, _BASE_NAMES)

    @property
    def text(self) -> str:
        if self.trivial:
            return "1"
        f, b = self.fiber_text, self.base_text
        return b if f == "1" else (f if b == "1" else f + " . " + b)

    def __str__(self):
        return self.text

    def __repr__(self):
        tag = " (trivial)" if self.trivial else (" (local at the origin)" if self.local else "")
        return f"PathClass({self.text}{tag})"


def _class_of_crossings(start, end, crossings) -> PathClass:
    if tuple(start) != _STRANDS or tuple(end) != _STRANDS:
        raise UnsupportedDomainError("loop_class: the loop must start and end at the base point")
    word = [(k, s) for k, s, _, _ in crossings]
    imgs = artin_action(word)
    # forget y: the motion of x (positions of 1, 0, x are 1..3 throughout once y is removed)
    order3 = ["1", "0", "x"]
    w3 = []
    for _k, s, left, right in crossings:
        if "y" in (left, right):
            continue
        i = order3.index(left)
        if order3[i + 1] != right:
            raise ArithmeticError("forgetting y: crossing strands not adjacent")
        w3.append((i + 1, s))
        order3[i], order3[i + 1] = right, left
    u = word + [(k, -s) for k, s in reversed(w3)]       # l_y = l . s(l_x)^-1
    Wu = _kill(_conj_part(artin_action(u)[4], 4), 4)
    V = _kill(_conj_part(artin_action(w3, 3)[3], 3), 3)
    # u -> W (and l_x -> V) are anti-homomorphisms for this composition convention: read them reversed so the
    # words follow the path order
    fiber = tuple(reversed(Wu))
    base = tuple(reversed(V))
    return PathClass(tuple(imgs[i] for i in range(1, 5)), fiber, base, tuple(word))


def _dedupe(path) -> list:
    out = []
    for p in path:
        if not out or out[-1] != p:
            out.append(p)
    return out


_DETOURS = ((QQi(Fraction(1, 7), Fraction(1, 5)), QQi(Fraction(-1, 9), Fraction(1, 3))),
            (QQi(Fraction(-1, 5), Fraction(1, 11)), QQi(Fraction(1, 6), Fraction(2, 7))),
            (QQi(Fraction(1, 3), Fraction(-1, 13)), QQi(Fraction(-2, 7), Fraction(-1, 6))),
            (QQi(Fraction(-1, 3), Fraction(-1, 4)), QQi(Fraction(1, 5), Fraction(-2, 5))))


def _connector(p) -> list:
    """The canonical path from b* to p: the straight segment, else the first detour through a fixed point that avoids
    the locus."""
    p = tuple(_need_qqi(c) for c in p)
    for mid in (None,) + _DETOURS:
        cand = [BASE_POINT, p] if mid is None else [BASE_POINT, mid, p]
        try:
            braid_word(_dedupe(cand))
            return _dedupe(cand)
        except UnsupportedDomainError:
            continue
    raise UnsupportedDomainError(f"no canonical connector from the base point to {p}")


def loop_class(loop) -> PathClass:
    """The class of the closed exact polygon ``loop`` (points (x, y) in the complement of the F1 arrangement),
    conjugated to the base point b* by the canonical connector of its first point."""
    pts = [tuple(_need_qqi(c) for c in p) for p in loop]
    if pts[0] != pts[-1]:
        raise UnsupportedDomainError("loop_class: the path must be closed")
    c = _connector(pts[0])
    full = _dedupe(c + pts[1:] + list(reversed(c))[1:])
    return _class_of_crossings(*braid_word(full))


def path_class(path1, path2) -> PathClass:
    """The class of path1 followed by path2 backwards (two exact polygons with the same endpoints; their starting
    points are joined to b* by the canonical connectors). Trivial iff the paths are homotopic with fixed ends (when
    they also start at the same point)."""
    p1 = [tuple(_need_qqi(c) for c in p) for p in path1]
    p2 = [tuple(_need_qqi(c) for c in p) for p in path2]
    if p1[-1] != p2[-1]:
        raise UnsupportedDomainError("path_class: the paths must end at the same point")
    c1, c2 = _connector(p1[0]), _connector(p2[0])
    full = _dedupe(c1 + p1[1:] + list(reversed(p2))[1:] + list(reversed(c2))[1:])
    return _class_of_crossings(*braid_word(full))


# ============================================================================================== germs

def is_f1_arrangement(locus, variables) -> bool:
    """True when the components of ``locus`` (polynomials in the two ``variables``) are x, y, x - 1, y - 1, x - y up
    to constant factors."""
    from .. import api
    if len(variables) != 2:
        return False
    x, y = variables
    want = [x, y, x - 1, y - 1, x - y]
    if len(locus) != len(want):
        return False
    left = list(want)
    for f in locus:
        hit = None
        for g in left:
            q = api.together(f / g)
            if not api.free_symbols(q) and q != 0:
                hit = g
                break
        if hit is None:
            return False
        left.remove(hit)
    return not left


def _check_f1(germ):
    from .multi import numeric_system
    ns = numeric_system(germ.series, germ.values)
    if not is_f1_arrangement(ns.locus, ns.variables):
        raise UnsupportedDomainError("homotopy words are implemented for the Appell F1 arrangement "
                                     "x y (x - 1)(y - 1)(x - y) = 0 only (the abelian winding vector is the label "
                                     "for other systems)")
    if germ.restricted is not None:
        raise UnsupportedDomainError("a germ on the singular locus has no path class")
    return ns


def principal_reference(germ) -> list:
    """The principal path to the germ's point: radial from the series point, or on a cut the limit-from-below path
    (appell.below_path) used by the principal value; raises BranchRequired for non-real points on a cut."""
    from ..errors import BranchRequired
    from .multi import _principal_path, numeric_system
    ns = numeric_system(germ.series, germ.values)
    try:
        return _principal_path(germ.series, germ.values, ns, germ.point)
    except BranchRequired:
        if any(c.im != 0 for c in germ.point):
            raise
        from .appell import below_path
        return below_path(germ.series, germ.point)


def germ_class(germ) -> PathClass:
    """The class of the germ's path followed by the principal path back (both joined to b*): ``local`` means the
    germ is on the principal sheet of F1 (certified)."""
    _check_f1(germ)
    ref = principal_reference(germ)
    if len(germ.path) == 1 and len(ref) == 1:
        return _class_of_crossings(_STRANDS, _STRANDS, [])
    return path_class(germ.path, ref)


@dataclass
class SheetDecision:
    """``verdict``: "same" (certified equal), "different" (certified different) or "undecided"; ``reason``;
    ``homotopic`` (exact homotopy of the two paths, None if not decided); ``loop``: the PathClass of path1 . path2^-1
    (None outside the F1 arrangement); ``digits``: the working precision of the numerical comparison (if any)."""

    verdict: str
    reason: str
    homotopic: bool | None = None
    loop: PathClass | None = None
    digits: int | None = None

    def __bool__(self):
        return self.verdict == "same"

    def __repr__(self):
        return f"SheetDecision({self.verdict}: {self.reason})"


def _disjoint(a, b) -> bool:
    return not a.overlaps(b)


def compare_germs(g1, g2) -> SheetDecision:
    """Are two germs of F1 at the same point the same germ (the same sheet of F1)? See the module docstring."""
    if g1.point != g2.point:
        raise UnsupportedDomainError("compare_germs: the germs are at different points")
    loop = None
    try:
        _check_f1(g1)
        _check_f1(g2)
        loop = path_class(g1.path, g2.path)
    except UnsupportedDomainError:
        loop = None
    if loop is not None and loop.local:
        why = ("homotopic paths" if loop.trivial else
               f"the paths differ by the loop {loop.text}, which lies in the local group of the origin where F1 is "
               "analytic")
        return SheetDecision("same", why + " (certified, no numerics)", loop.trivial, loop)
    digits = min(g1.digits, g2.digits)
    for k, (a, b) in enumerate(zip(g1.Y, g2.Y)):
        if _disjoint(a, b):
            return SheetDecision("different", f"the certified germ vectors differ in entry {k} (theta^{g1.basis[k]} F): "
                                              f"{a} vs {b}", False if loop is not None else None, loop, digits)
    return SheetDecision("undecided", ("the paths are not homotopic (loop " + loop.text + ") but " if loop is not None
                                       else "") + f"the germs agree to the working precision ({digits} digits)",
                         False if loop is not None else None, loop, digits)


def same_continuation(H, path1, path2, digits: int = 30, values=None) -> SheetDecision:
    """Do two exact polygons with common endpoints continue the whole solution space of the Pfaffian system of H
    (an Appell F1 series) in the same way? "same" iff homotopic (exact); "different" when the certified transport
    matrices differ (disjoint balls in some entry); else "undecided"."""
    from .multi import _point, _values, numeric_system
    from .continuation import BallMatrix
    vals = _values(H, values)
    ns = numeric_system(H, vals)
    p1 = [_point(p, H.d) for p in path1]
    p2 = [_point(p, H.d) for p in path2]
    if p1[0] != p2[0] or p1[-1] != p2[-1]:
        raise UnsupportedDomainError("same_continuation: the paths must have the same start and end points")
    loop = None
    if is_f1_arrangement(ns.locus, ns.variables):
        loop = path_class(p1, p2)
        if loop.trivial:
            return SheetDecision("same", "homotopic paths (exact braid-group decision): equal transport matrices",
                                 True, loop)
    T1 = BallMatrix.from_core(ns.transport(p1, None, digits)) if len(p1) > 1 else BallMatrix.identity(ns.rank)
    T2 = BallMatrix.from_core(ns.transport(p2, None, digits)) if len(p2) > 1 else BallMatrix.identity(ns.rank)
    for i in range(T1.rows):
        for j in range(T1.cols):
            if _disjoint(T1[i, j], T2[i, j]):
                return SheetDecision("different", f"the certified transport matrices differ in entry ({i}, {j})",
                                     False if loop is not None else None, loop, digits)
    return SheetDecision("undecided", ("not homotopic (loop " + loop.text + ") but " if loop is not None else "") +
                         f"the transport matrices agree to {digits} digits (the monodromy of the loop may be trivial)",
                         False if loop is not None else None, loop, digits)

"""E8-M1 / G12.1: the Neron-Severi lattice type + rank-1 backward-compat shim.

Stdlib-only at import time (fractions, dataclasses, typing) -- preserving the
zero-runtime-dependency invariant.  Introduces the data model the H-numerical
scalar (r, c=ch1.H, e) core already implicitly uses; ChernChar is NOT migrated
here (that is E8-M2).  The rank-1 shim (rank1_shim / shim_ch1) pins the
bit-for-bit encoding <ch1,H>=c, <ch1,ch1>=c^2/d that protects the pinned gate.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import gcd
from typing import Sequence, Tuple, Union

Number = Union[int, Fraction]


def _Q(x: Number) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def _parts(x: Number) -> Tuple[int, int]:
    """``(numerator, denominator)`` of an exact scalar, allocating no ``Fraction``
    in the two cases that matter (``int`` and ``Fraction``)."""
    t = type(x)
    if t is int:
        return x, 1
    if t is Fraction:
        return x.numerator, x.denominator
    f = _Q(x)
    return f.numerator, f.denominator


@dataclass(frozen=True)
class NSLattice:
    """A Neron-Severi lattice: rank + symmetric integer Gram (intersection form).

    ``pairing(u, v)`` is the symmetric bilinear form  sum_ij u_i G_ij v_j,
    returned as an exact ``Fraction`` (vectors may be rational).  Frozen and
    hashable; the Gram is stored as a tuple-of-tuples of ``int``.
    """

    rank: int
    gram: Tuple[Tuple[int, ...], ...]

    def __post_init__(self) -> None:
        for row in self.gram:                 # fail LOUD on a non-integral Gram
            for x in row:                     # (intersection numbers are integers);
                if int(x) != x:               # never silently truncate int(1/2)->0
                    raise ValueError(
                        f"Gram entries must be integers (intersection numbers); "
                        f"got non-integral {x!r}")
        g = tuple(tuple(int(x) for x in row) for row in self.gram)
        if self.rank < 1:
            raise ValueError("NSLattice rank must be >= 1")
        if len(g) != self.rank or any(len(row) != self.rank for row in g):
            raise ValueError(f"Gram must be {self.rank}x{self.rank}")
        for i in range(self.rank):
            for j in range(i):
                if g[i][j] != g[j][i]:
                    raise ValueError("Gram matrix must be symmetric")
        object.__setattr__(self, "gram", g)

    def pairing(self, u: Sequence[Number], v: Sequence[Number]) -> Fraction:
        """``sum_ij u_i G_ij v_j``, exact.

        Accumulated as an integer ``(num, den)`` pair with one ``gcd`` per term and
        a SINGLE ``Fraction`` construction at the end, rather than a chain of
        ``Fraction`` multiply-adds (each of which normalizes internally).  The
        value is identical -- this is exact rational arithmetic either way -- but
        this is the hottest primitive in the package: the ``DLP^{<r}`` rank
        induction behind ``stability_interval`` reaches millions of calls, and
        ``Fraction`` allocation dominated its profile.

        Reducing per term keeps ``den`` at the running lcm rather than the
        product.  Measured, that is a wash at the rank 1-2 this package actually
        uses (it trades integer growth for a ``gcd``) and ~1.5x faster on a dense
        rank-24 lattice; it is not observable from outside, since the returned
        ``Fraction`` is normalized either way.

        Rank 2 -- every Hirzebruch surface, hence the whole ``DLP^{<r}`` hot path
        -- takes a closed-form branch: four terms over the common denominator
        ``ud0 ud1 vd0 vd1``, one ``Fraction`` and no ``gcd`` loop at all.  With
        entries bounded by the rank of the characters involved that denominator
        stays tiny, and the value is the same rational either way.
        """
        if len(u) != self.rank or len(v) != self.rank:
            raise ValueError("vector length must equal lattice rank")
        g = self.gram
        if self.rank == 2:                              # the package's hot case
            (g00, g01), (_g10, g11) = g
            un0, ud0 = _parts(u[0])
            un1, ud1 = _parts(u[1])
            vn0, vd0 = _parts(v[0])
            vn1, vd1 = _parts(v[1])
            return Fraction(
                g00 * un0 * vn0 * ud1 * vd1
                + g01 * (un0 * vn1 * ud1 * vd0 + un1 * vn0 * ud0 * vd1)
                + g11 * un1 * vn1 * ud0 * vd0,
                ud0 * ud1 * vd0 * vd1)
        vparts = [None] * self.rank                     # v's parts are i-invariant
        num, den = 0, 1
        for i in range(self.rank):
            ui = u[i]
            if not ui:
                continue
            un, ud = _parts(ui)
            row = g[i]
            for j in range(self.rank):
                gij = row[j]
                if not gij:
                    continue
                vj = v[j]
                if not vj:
                    continue
                vp = vparts[j]
                if vp is None:
                    vp = vparts[j] = _parts(vj)
                vn, vd = vp
                tn, td = un * gij * vn, ud * vd          # term = tn / td
                c = gcd(den, td)
                scale = td // c
                num = num * scale + tn * (den // c)
                den = den * scale
        return Fraction(num, den)

    def self_pairing(self, u: Sequence[Number]) -> Fraction:
        return self.pairing(u, u)

    def det(self) -> Fraction:
        """Exact determinant of the Gram (for Hodge-index signature checks)."""
        return _det(tuple(tuple(Fraction(x) for x in row) for row in self.gram))


def _det(m) -> Fraction:
    n = len(m)
    if n == 1:
        return m[0][0]
    if n == 2:
        return m[0][0] * m[1][1] - m[0][1] * m[1][0]
    total = Fraction(0)
    for k in range(n):
        minor = tuple(tuple(row[j] for j in range(n) if j != k) for row in m[1:])
        total += ((-1) ** k) * m[0][k] * _det(minor)
    return total


# -- rank-1 backward-compat shim (pins the pinned-test gate) ---------------
RANK1_AMPLE: Tuple[int, ...] = (1,)


@lru_cache(maxsize=None)
def rank1_shim(d: int) -> NSLattice:
    """Rank-1 NS lattice of a Picard-rank-1 surface with H^2 = d.

    Basis = the ample generator H, so <H,H> = 1*d*1 = d.  This is the encoding
    the scalar (r, c=ch1.H, e) model implicitly uses.  Memoized: NSLattice is
    frozen/immutable so the shared instance is safe, and the slope/discriminant/
    wall-minor/Mukai paths call this per-iteration in hot loops (E8-M3).
    """
    return NSLattice(1, ((d,),))


def shim_ch1(c: Number, d: int) -> Tuple[Fraction, ...]:
    """ch1 as an NS-vector for a rank-1 class of H-degree c = ch1.H: ch1=(c/d)H.

    Stores the H-COORDINATE c/d (NOT the naive scalar c): with <H,H>=d this
    yields <ch1,H> = (c/d)*d = c and <ch1,ch1> = (c/d)^2 * d = c^2/d -- exactly
    the terms the shipped discriminant / bogomolov_discriminant use.  The naive
    (c,) encoding would instead give c*d and c^2*d, breaking the gate.
    """
    return (Fraction(c, d),)

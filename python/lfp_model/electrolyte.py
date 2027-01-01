"""Concentrated-solution electrolyte from a table (electrolyte_file; docs/model.md section 14).

A table gives D, kappa, t+ and the thermodynamic factor chi = 1 + dln f/dln c against c. phi2 stays the potential
against a lithium reference minus (RT/F) ln(c/c_bulk), so the kinetics and the foil are those of the dilute model.
"""
from __future__ import annotations

import math

import numpy as np

from .logcore import N, P1, P2, U, Transport, bernoulli, bernoulli_prime
from .params import Params


def _end_slope(h0, h1, d0, d1):
    """PCHIP's one-sided slope at an end: h0, d0 of the end interval, h1, d1 of the next."""
    m = ((2.0 * h0 + h1) * d0 - h0 * d1) / (h0 + h1)
    if m * d0 <= 0.0:
        return 0.0
    if d0 * d1 <= 0.0 and abs(m) > 3.0 * abs(d0):
        return 3.0 * d0
    return m


class Table:
    """D [cm2/s], kappa/c [S cm2/mol], t+ and chi as monotone cubics in ln c, held constant outside the rows."""

    def __init__(self, rows):
        rows = np.asarray(rows, dtype=float)
        self.c = rows[:, 0]
        self.x = np.log(self.c)
        self.y = np.array([rows[:, 1], rows[:, 2] / rows[:, 0], rows[:, 3], rows[:, 4]])
        h = np.diff(self.x)
        d = np.diff(self.y) / h
        # PCHIP slopes (Fritsch-Butland): no overshoot between the rows
        self.m = np.zeros_like(self.y)
        n = len(h)
        for v in range(4):
            self.m[v, 0] = d[v, 0] if n == 1 else _end_slope(h[0], h[1], d[v, 0], d[v, 1])
            self.m[v, n] = d[v, 0] if n == 1 else _end_slope(h[-1], h[-2], d[v, -1], d[v, -2])
            for k in range(1, len(h)):
                if d[v, k - 1] * d[v, k] > 0.0:
                    w1, w2 = 2.0 * h[k] + h[k - 1], h[k] + 2.0 * h[k - 1]
                    self.m[v, k] = (w1 + w2) / (w1 / d[v, k - 1] + w2 / d[v, k])

    @classmethod
    def load(cls, path) -> "Table":
        """Read a table: c [mol/cm3], D [cm2/s], kappa [S/cm], t+, chi per row; '#' and '!' start comment lines."""
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                lines = [ln.split() for ln in fh]
        except OSError as e:
            raise ValueError(f"cannot read electrolyte_file {path}") from e
        rows = []
        for words in lines:
            if not words or words[0][0] in "#!":
                continue
            n = len(rows) + 1
            try:
                row = [float(w) for w in words]
            except ValueError:
                row = []
            if len(row) != 5:
                raise ValueError(f"{path}, row {n}: expected 5 numbers (c, D, kappa, t+, thermodynamic factor)")
            if not all(0.0 < v < math.inf for v in (row[0], row[1], row[2], row[4])):
                raise ValueError(f"{path}, row {n}: c, D, kappa and the thermodynamic factor must be positive")
            if not 0.0 < row[3] < 1.0:
                raise ValueError(f"{path}, row {n}: t+ must be between 0 and 1")
            if rows and row[0] <= rows[-1][0]:
                raise ValueError(f"{path}, row {n}: c must increase")
            rows.append(row)
        if len(rows) < 2:
            raise ValueError(f"{path}: a table needs at least 2 rows")
        return cls(rows)

    def __call__(self, lnc):
        """The four properties at ln c, and their derivatives with respect to it (4, ...)."""
        lnc = np.asarray(lnc, dtype=float)
        z = np.clip(lnc, self.x[0], self.x[-1])
        k = np.clip(np.searchsorted(self.x, z, side="right") - 1, 0, len(self.x) - 2)
        h = self.x[k + 1] - self.x[k]
        t = (z - self.x[k]) / h
        y0, y1, m0, m1 = self.y[:, k], self.y[:, k + 1], h * self.m[:, k], h * self.m[:, k + 1]
        a, b = 3.0 * (y1 - y0) - 2.0 * m0 - m1, m0 + m1 - 2.0 * (y1 - y0)
        inside = (lnc > self.x[0]) & (lnc < self.x[-1])
        return (y0 + t * (m0 + t * (a + t * b)),
                np.where(inside, (m0 + t * (2.0 * a + 3.0 * t * b)) / h, 0.0))


class TableTransport(Transport):
    """Transport with the properties of a Table.

    Each ion's flux is an ideal ion (Scharfetter-Gummel, diffusivity P+ = t+ L or P- = (1 - t+) L with
    L = kappa RT/(F^2 c)) plus the rest of its diffusion, -E grad(c), centred. For an ideal dilute salt E = 0. The
    properties are taken at the mean ln c of the two nodes.
    """

    def __init__(self, table: Table, **kw):
        super().__init__(**kw)
        self.table = table

    def fluxes(self, xa_, xb_, g, gs):
        ca, cb = self.c_bulk * np.exp(xa_[..., U]), self.c_bulk * np.exp(xb_[..., U])
        (D, L, t, chi), (dD, dL, dt, dchi) = self.table(math.log(self.c_bulk) + 0.5 * (xa_[..., U] + xb_[..., U]))
        L, dL = L / (self.F * self.f), dL / (self.F * self.f)
        s, ds = 1.0 - t, -dt
        w, dw = s * chi, ds * chi + s * dchi
        Pp, dPp = t * L, dt * L + t * dL
        Pm, dPm = s * L, ds * L + s * dL
        Ep, dEp = D - 2.0 * Pp * w, dD - 2.0 * (dPp * w + Pp * dw)
        Em, dEm = D - 2.0 * Pm * (1.0 - w), dD - 2.0 * (dPm * (1.0 - w) - Pm * dw)

        dphi2 = xb_[..., P2] - xa_[..., P2]
        d = self.f * dphi2
        Bp, Bm = bernoulli(d), bernoulli(-d)
        dBp, dBm = bernoulli_prime(d), bernoulli_prime(-d)
        g = g * np.ones_like(ca)
        gs = gs * np.ones_like(ca)
        kb = g * self.kappa_bg
        Sp, Sm, dc = Bp * ca - Bm * cb, Bm * ca - Bp * cb, ca - cb
        Np, Nm = g * (Pp * Sp + Ep * dc), g * (Pm * Sm + Em * dc)
        qp, qm = 0.5 * g * (dPp * Sp + dEp * dc), 0.5 * g * (dPm * Sm + dEm * dc)     # through the properties
        dNp_dd = g * Pp * (dBp * ca + dBm * cb)
        dNm_dd = g * Pm * (-dBm * ca - dBp * cb)
        i2 = self.F * (Np - Nm) - kb * dphi2
        i1 = -gs * (xb_[..., P1] - xa_[..., P1])
        Fv = np.stack([Np, i1, i2], axis=-1)
        dFa = np.zeros(ca.shape + (3, N)); dFb = np.zeros(ca.shape + (3, N))
        dFa[..., 0, U] = g * (Pp * Bp + Ep) * ca + qp
        dFb[..., 0, U] = -g * (Pp * Bm + Ep) * cb + qp
        dFa[..., 0, P2] = -self.f * dNp_dd
        dFb[..., 0, P2] = self.f * dNp_dd
        dFa[..., 1, P1] = gs
        dFb[..., 1, P1] = -gs
        dFa[..., 2, U] = self.F * (dFa[..., 0, U] - g * (Pm * Bm + Em) * ca - qm)
        dFb[..., 2, U] = self.F * (dFb[..., 0, U] + g * (Pm * Bp + Em) * cb - qm)
        dFa[..., 2, P2] = -self.F * self.f * (dNp_dd - dNm_dd) + kb
        dFb[..., 2, P2] = self.F * self.f * (dNp_dd - dNm_dd) - kb
        return Fv, dFa, dFb


def make_transport(p: Params) -> Transport:
    """The electrolyte of an input: dilute (D, t_plus) without electrolyte_file, else the table's."""
    kw = dict(D0=p.D, t_plus=p.t_plus, c_bulk=p.c_bulk, kappa_bg=p.kappa_bg, R=p.R, T=p.T, F=p.F)
    return TableTransport(Table.load(p.electrolyte_file), **kw) if p.electrolyte_file else Transport(**kw)

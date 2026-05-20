from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


SCRIPT_DIR = Path(__file__).resolve().parent
POINT_COUNT = 20
LINK_COUNT = 10


plt.rcParams["font.sans-serif"] = [
    "SimHei",
    "Microsoft YaHei",
    "Arial Unicode MS",
    "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False


def point_array() -> list[list[float]]:
    """Create a 1-based point array: value[i][1] is x, value[i][2] is y."""
    return [[0.0, 0.0, 0.0] for _ in range(POINT_COUNT + 1)]


def link_array() -> list[float]:
    return [0.0 for _ in range(LINK_COUNT + 1)]


@dataclass(frozen=True)
class MotionRow:
    no: int
    theta1_deg: float
    x5_m: float
    v5_m_s: float
    a5_m_s2: float


@dataclass(frozen=True)
class ForceRow:
    no: int
    theta1_deg: float
    fr1_n: float
    bt1_deg: float
    fr3_n: float
    bt3_deg: float
    tb_nm: float
    tb1_nm: float


class ExternalLoad:
    """Stateful port of force/11.c extf().

    The C function does not clear fe[n][1] when velocity is positive but the
    point is outside the cutting interval.  Keeping this state reproduces the
    original force-analysis table exactly.
    """

    def __init__(self) -> None:
        self.fe = point_array()

    def apply(
        self,
        p: list[list[float]],
        vp: list[list[float]],
        nexf: int,
    ) -> list[list[float]]:
        self.fe[nexf][2] = 0.0
        if vp[nexf][1] <= 0.0:
            self.fe[nexf][1] = 0.0
        elif p[nexf][1] <= 0.26434 and p[nexf][1] >= -0.02366:
            self.fe[nexf][1] = -5500.0
        return self.fe


class ForceModel:
    def __init__(self) -> None:
        self.sm = link_array()
        self.sj = link_array()
        self.rrpf_load = ExternalLoad()
        self.rprf_load = ExternalLoad()
        self.main_load = ExternalLoad()

    def set_mass_properties(self) -> None:
        self.sm[2] = 22.0
        self.sm[5] = 60.0
        self.sj[2] = 1.2

    def fiti(
        self,
        ns1: int,
        ns2: int,
        k1: int,
        k2: int,
        ap: list[list[float]],
        e: list[float],
        fi: list[list[float]],
        ti: list[float],
    ) -> None:
        if not (ns1 == 0 or k1 == 0):
            fi[ns1][1] = -self.sm[k1] * ap[ns1][1]
            fi[ns1][2] = -self.sm[k1] * (ap[ns1][2] + 9.81)
            ti[k1] = -self.sj[k1] * e[k1]
        if not (ns2 == 0 or k2 == 0):
            fi[ns2][1] = -self.sm[k2] * ap[ns2][1]
            fi[ns2][2] = -self.sm[k2] * (ap[ns2][2] + 9.81)
            ti[k2] = -self.sj[k2] * e[k2]

    def barf(
        self,
        n1: int,
        ns1: int,
        nn1: int,
        k1: int,
        p: list[list[float]],
        ap: list[list[float]],
        e: list[float],
        fr: list[list[float]],
    ) -> float:
        fi = point_array()
        ti = link_array()
        f = point_array()
        self.fiti(ns1, 0, k1, 0, ap, e, fi, ti)

        f[nn1][1] = -fr[nn1][1]
        f[nn1][2] = -fr[nn1][2]
        ps11x = p[ns1][1] - p[n1][1]
        ps11y = p[ns1][2] - p[n1][2]
        pn11x = p[nn1][1] - p[n1][1]
        pn11y = p[nn1][2] - p[n1][2]
        fim1 = ps11x * fi[ns1][2] - ps11y * fi[ns1][1]
        fnm1 = pn11x * f[nn1][2] - pn11y * f[nn1][1]
        tb = -(fim1 + fnm1 + ti[k1])
        fr[n1][1] = -(fi[ns1][1] + f[nn1][1])
        fr[n1][2] = -(fi[ns1][2] + f[nn1][2])
        return tb

    def rrpf(
        self,
        n1: int,
        n2: int,
        n3: int,
        ns1: int,
        ns2: int,
        nn1: int,
        nn2: int,
        nexf: int,
        k1: int,
        k2: int,
        p: list[list[float]],
        vp: list[list[float]],
        ap: list[list[float]],
        t: list[float],
        w: list[float],
        e: list[float],
        fr: list[list[float]],
    ) -> None:
        del w
        fi = point_array()
        ti = link_array()
        f = point_array()
        fk = point_array()
        pk = point_array()
        fe = self.rrpf_load.fe

        self.fiti(ns1, ns2, k1, k2, ap, e, fi, ti)
        if nexf != 0:
            fe = self.rrpf_load.apply(p, vp, nexf)

        f[nn1][1] = -fr[nn1][1]
        f[nn1][2] = -fr[nn1][2]
        f[nn2][1] = -fr[nn2][1]
        f[nn2][2] = -fr[nn2][2]
        if nexf == nn1:
            f[nn1][1] = fe[nexf][1]
            f[nn1][2] = fe[nexf][2]
        if nexf == nn2:
            f[nn2][1] = fe[nexf][1]
            f[nn2][2] = fe[nexf][2]

        p13x = p[n1][1] - p[n3][1]
        p13y = p[n1][2] - p[n3][2]
        ps13x = p[ns1][1] - p[n3][1]
        ps13y = p[ns1][2] - p[n3][2]
        pn13x = p[nn1][1] - p[n3][1]
        pn13y = p[nn1][2] - p[n3][2]
        si1 = (fi[ns1][1] + f[nn1][1] + fi[ns2][1] + f[nn2][1]) * math.cos(t[k2])
        si2 = (fi[ns1][2] + f[nn1][2] + fi[ns2][2] + f[nn2][2]) * math.sin(t[k2])
        sgm1 = -(si1 + si2)
        fim13 = ps13x * fi[ns1][2] - ps13y * fi[ns1][1]
        fnm13 = pn13x * f[nn1][2] - pn13y * f[nn1][1]
        sgm2 = -(fim13 + fnm13 + ti[k1])
        ff = p13x * math.cos(t[k2]) + p13y * math.sin(t[k2])
        cc = sgm1 * p13x - sgm2 * math.sin(t[k2])
        dd = sgm1 * p13y + sgm2 * math.cos(t[k2])
        fr[n1][1] = cc / ff
        fr[n1][2] = dd / ff
        fr[n3][1] = fi[ns1][1] + fr[n1][1] + f[nn1][1]
        fr[n3][2] = fi[ns1][2] + fr[n1][2] + f[nn1][2]
        fk[k2][1] = -(fi[ns2][1] + fr[n3][1] + f[nn2][1])
        fk[k2][2] = -(fi[ns2][2] + fr[n3][2] + f[nn2][2])

        ps23x = p[ns2][1] - p[n3][1]
        ps23y = p[ns2][2] - p[n3][2]
        pn23x = p[nn2][1] - p[n3][1]
        pn23y = p[nn2][2] - p[n3][2]
        fim23 = ps23x * fi[ns2][2] - ps23y * fi[ns2][1]
        fnm23 = pn23x * f[nn2][2] - pn23y * f[nn2][1]
        aa = -(fim23 + fnm23 + ti[k2])
        if t[k2] == 2.0 * math.atan(1.0):
            pk[k2][1] = p[n3][1]
            pk[k2][2] = -aa / fk[k2][1]
        else:
            pk3x = aa / (fk[k2][2] - fk[k2][1] * math.sin(t[k2]) / math.cos(t[k2]))
            pk3y = pk3x * math.sin(t[k2]) / math.cos(t[k2])
            pk[k2][1] = pk3x + p[n3][1]
            pk[k2][2] = pk3y + p[n3][2]
        fr[n2][1] = fk[k2][1]
        fr[n2][2] = fk[k2][2]
        p[n2][1] = pk[k2][1]
        p[n2][2] = pk[k2][2]

    def rprf(
        self,
        n1: int,
        n2: int,
        ns1: int,
        ns2: int,
        nn1: int,
        nn2: int,
        nexf: int,
        k1: int,
        k2: int,
        p: list[list[float]],
        vp: list[list[float]],
        ap: list[list[float]],
        t: list[float],
        w: list[float],
        e: list[float],
        fr: list[list[float]],
        fk: list[list[float]],
        pk: list[list[float]],
    ) -> None:
        del w, pk
        fi = point_array()
        ti = link_array()
        f = point_array()
        fe = self.rprf_load.fe

        self.fiti(ns1, ns2, k1, k2, ap, e, fi, ti)
        if nexf != 0:
            fe = self.rprf_load.apply(p, vp, nexf)

        f[nn1][1] = -fr[nn1][1]
        f[nn1][2] = -fr[nn1][2]
        f[nn2][1] = -fr[nn2][1]
        f[nn2][2] = -fr[nn2][2]
        if nexf == nn1:
            f[nn1][1] = fe[nexf][1]
            f[nn1][2] = fe[nexf][2]
        if nexf == nn2:
            f[nn2][1] = fe[nexf][1]
            f[nn2][2] = fe[nexf][2]

        p21x = p[n2][1] - p[n1][1]
        p21y = p[n2][2] - p[n1][2]
        ps21x = p[ns2][1] - p[n1][1]
        ps21y = p[ns2][2] - p[n1][2]
        pn21x = p[nn2][1] - p[n1][1]
        pn21y = p[nn2][2] - p[n1][2]
        ps11x = p[ns1][1] - p[n1][1]
        ps11y = p[ns1][2] - p[n1][2]
        pn11x = p[nn1][1] - p[n1][1]
        pn11y = p[nn1][2] - p[n1][2]
        si21 = ps21x * fi[ns2][2] - ps21y * fi[ns2][1]
        si22 = pn21x * f[nn2][2] - pn21y * f[nn2][1] + ti[k2]
        si11 = ps11x * fi[ns1][2] - ps11y * fi[ns1][1]
        si12 = pn11x * f[nn1][2] - pn11y * f[nn1][1] + ti[k1]
        si1 = si11 + si12
        si2 = si21 + si22
        aa = fi[ns2][1] + f[nn2][1]
        bb = fi[ns2][2] + f[nn2][2]
        sgm1 = -(aa * math.cos(t[k1]) + bb * math.sin(t[k1]))
        sgm2 = -(si1 + si2)
        ff = p21x * math.cos(t[k1]) + p21y * math.sin(t[k1])
        cc = p21x * sgm1 - sgm2 * math.sin(t[k1])
        dd = p21y * sgm1 + sgm2 * math.cos(t[k1])
        fr[n2][1] = cc / ff
        fr[n2][2] = dd / ff
        fr[n1][1] = -(fi[ns1][1] + f[nn1][1] + aa + fr[n2][1])
        fr[n1][2] = -(fi[ns1][2] + f[nn1][2] + bb + fr[n2][2])
        fk[k2][1] = -(fi[ns2][1] + f[nn2][1] + fr[n2][1])
        fk[k2][2] = -(fi[ns2][2] + f[nn2][2] + fr[n2][2])


def bark(
    n1: int,
    n2: int,
    k: int,
    r1: float,
    gam: float,
    t: list[float],
    w: list[float],
    e: list[float],
    p: list[list[float]],
    vp: list[list[float]],
    ap: list[list[float]],
) -> None:
    rx2 = r1 * math.cos(t[k] + gam)
    ry2 = r1 * math.sin(t[k] + gam)
    p[n2][1] = p[n1][1] + rx2
    p[n2][2] = p[n1][2] + ry2
    vp[n2][1] = vp[n1][1] - ry2 * w[k]
    vp[n2][2] = vp[n1][2] + rx2 * w[k]
    ap[n2][1] = ap[n1][1] - ry2 * e[k] - rx2 * w[k] * w[k]
    ap[n2][2] = ap[n1][2] + rx2 * e[k] - ry2 * w[k] * w[k]


def rprk(
    m: int,
    n1: int,
    n2: int,
    k1: int,
    k2: int,
    r1: float,
    t: list[float],
    w: list[float],
    e: list[float],
    p: list[list[float]],
    vp: list[list[float]],
    ap: list[list[float]],
) -> tuple[float, float, float]:
    dx21 = p[n2][1] - p[n1][1]
    dy21 = p[n2][2] - p[n1][2]
    test = dx21 * dx21 + dy21 * dy21 - r1 * r1
    if test < 0:
        raise ValueError("RPR cannot be assembled.")

    r2 = math.sqrt(test)
    phi = math.atan2(dy21, dx21)
    alpha = math.atan(r1 / r2)
    if m > 0:
        t[k1] = phi + alpha
    else:
        t[k1] = phi - alpha
    t[k2] = t[k1]

    ct = math.cos(t[k1])
    st = math.sin(t[k1])
    q = dx21 * ct + dy21 * st
    vx21 = vp[n2][1] - vp[n1][1]
    vy21 = vp[n2][2] - vp[n1][2]
    w[k1] = (vy21 * ct - vx21 * st) / q
    w[k2] = w[k1]
    vr2 = (vy21 * dy21 + vx21 * dx21) / q
    ea = ap[n2][1] - ap[n1][1] + w[k1] * w[k1] * dx21 + 2.0 * w[k1] * vr2 * st
    fa = ap[n2][2] - ap[n1][2] + w[k1] * w[k1] * dy21 - 2.0 * w[k1] * vr2 * ct
    e[k1] = -(ea * st - fa * ct) / q
    e[k2] = e[k1]
    ar2 = (ea * dx21 + fa * dy21) / q
    return r2, vr2, ar2


def rrpk(
    m: int,
    n1: int,
    n2: int,
    n3: int,
    k1: int,
    k2: int,
    k3: int,
    r1: float,
    t: list[float],
    w: list[float],
    e: list[float],
    p: list[list[float]],
    vp: list[list[float]],
    ap: list[list[float]],
) -> tuple[float, float, float]:
    t[k2] = t[k3]
    dx12 = p[n1][1] - p[n2][1]
    dy12 = p[n1][2] - p[n2][2]
    ssq = dx12 * dx12 + dy12 * dy12
    phi = math.atan2(dy12, dx12)
    ep = math.sqrt(ssq) * math.cos(phi - t[k3])
    u = math.sqrt(ssq) * math.sin(phi - t[k3])
    if (r1 - abs(u)) < 0:
        raise ValueError("RRP cannot be assembled.")

    fp = math.sqrt(r1 * r1 - u * u)
    if m > 0:
        r2 = ep + fp
    else:
        r2 = ep - fp

    cb = math.cos(t[k3])
    sb = math.sin(t[k3])
    p[n3][1] = p[n2][1] + r2 * cb
    p[n3][2] = p[n2][2] + r2 * sb
    dx31 = p[n3][1] - p[n1][1]
    dy31 = p[n3][2] - p[n1][2]
    dx32 = p[n3][1] - p[n2][1]
    dy32 = p[n3][2] - p[n2][2]
    t[k1] = math.atan2(dy31, dx31)
    ct = math.cos(t[k1])
    st = math.sin(t[k1])
    q = dy31 * sb + dx31 * cb
    ev = vp[n2][1] - vp[n1][1] - r2 * w[k3] * sb
    fv = vp[n2][2] - vp[n1][2] + r2 * w[k3] * cb
    w[k1] = (-ev * sb + fv * cb) / q
    vr2 = -(ev * dx31 + fv * dy31) / q
    vp[n3][1] = vp[n1][1] - r1 * w[k1] * st
    vp[n3][2] = vp[n1][2] + r1 * w[k1] * ct
    ea = ap[n2][1] - ap[n1][1] + w[k1] * w[k1] * dx31 - w[k3] * w[k3] * r2 * cb
    ea = ea - 2.0 * w[k3] * vr2 * sb - e[k3] * dy32
    fa = ap[n2][2] - ap[n1][2] + w[k1] * w[k1] * dy31 - w[k3] * w[k3] * r2 * sb
    fa = fa + 2.0 * w[k3] * vr2 * cb - e[k3] * dx32
    e[k1] = (-ea * sb + fa * cb) / q
    ar2 = -(ea * dx31 + fa * dy31) / q
    ap[n3][1] = ap[n1][1] - r1 * w[k1] * w[k1] * ct - r1 * e[k1] * st
    ap[n3][2] = ap[n1][2] - r1 * w[k1] * w[k1] * st + r1 * e[k1] * ct
    w[k2] = w[k3]
    e[k2] = e[k3]
    return r2, vr2, ar2


def compute_motion_rows(step_deg: float = 10.0) -> list[MotionRow]:
    p = point_array()
    vp = point_array()
    ap = point_array()
    t = link_array()
    w = link_array()
    e = link_array()

    l13 = 0.37000
    l12 = 0.11077
    l34 = 0.53445
    l45 = 0.13896
    h_guide = 0.57890
    n1 = 56.0
    pi = 4.0 * math.atan(1.0)
    dr = pi / 180.0

    p[3][1] = 0.0
    p[3][2] = 0.0
    p[1][1] = 0.0
    p[1][2] = l13
    p[6][1] = 0.0
    p[6][2] = h_guide

    t[6] = 0.0
    w[6] = 0.0
    e[6] = 0.0
    w[1] = -2.0 * pi * n1 / 60.0
    e[1] = 0.0

    rows: list[MotionRow] = []
    step_count = int(360.0 / step_deg)
    for i in range(step_count + 1):
        t[1] = -i * step_deg * dr
        bark(1, 2, 1, l12, 0.0, t, w, e, p, vp, ap)
        rprk(1, 3, 2, 2, 3, 0.0, t, w, e, p, vp, ap)
        bark(3, 4, 2, l34, 0.0, t, w, e, p, vp, ap)
        rrpk(1, 4, 6, 5, 4, 5, 6, l45, t, w, e, p, vp, ap)
        rows.append(
            MotionRow(
                no=i + 1,
                theta1_deg=-t[1] / dr,
                x5_m=p[5][1],
                v5_m_s=vp[5][1],
                a5_m_s2=ap[5][1],
            )
        )
    return rows


def compute_force_rows(step_deg: float = 10.0) -> list[ForceRow]:
    p = point_array()
    vp = point_array()
    ap = point_array()
    t = link_array()
    w = link_array()
    e = link_array()
    fr = point_array()
    fk = point_array()
    pk = point_array()
    model = ForceModel()
    model.set_mass_properties()

    r12 = 0.110
    r34 = 0.534
    r45 = 0.139
    pi = 4.0 * math.atan(1.0)
    dr = pi / 180.0

    p[1][1] = 0.0
    p[1][2] = 0.370
    p[3][1] = 0.0
    p[3][2] = 0.0
    p[6][1] = 0.0
    p[6][2] = 0.579
    t[6] = 0.0
    w[6] = 0.0
    e[6] = 0.0
    w[1] = -5.864
    e[1] = 0.0

    rows: list[ForceRow] = []
    step_count = int(360.0 / step_deg)
    for i in range(step_count + 1):
        t[1] = -i * step_deg * dr
        bark(1, 2, 1, r12, 0.0, t, w, e, p, vp, ap)
        rprk(1, 3, 2, 2, 3, 0.0, t, w, e, p, vp, ap)
        bark(3, 4, 2, r34, 0.0, t, w, e, p, vp, ap)
        rrpk(1, 4, 6, 5, 4, 5, 6, r45, t, w, e, p, vp, ap)
        bark(3, 7, 2, 0.5 * r34, 0.0, t, w, e, p, vp, ap)
        bark(4, 8, 4, 0.5 * r45, 0.0, t, w, e, p, vp, ap)

        model.rrpf(4, 10, 5, 8, 5, 0, 5, 5, 4, 5, p, vp, ap, t, w, e, fr)
        model.rprf(3, 2, 7, 2, 4, 0, 0, 2, 3, p, vp, ap, t, w, e, fr, fk, pk)
        tb = model.barf(1, 1, 2, 1, p, ap, e, fr)

        fr1 = math.hypot(fr[1][1], fr[1][2])
        bt1 = math.atan2(fr[1][2], fr[1][1])
        fr3 = math.hypot(fr[3][1], fr[3][2])
        bt3 = math.atan2(fr[3][2], fr[3][1])
        we2 = (
            -(ap[7][1] * vp[7][1] + (ap[7][2] + 9.81) * vp[7][2]) * model.sm[2]
            - e[2] * w[2] * model.sj[2]
        )
        fe = model.main_load.apply(p, vp, 5)
        we5 = (
            -(ap[5][1] * vp[5][1] + (ap[5][2] + 9.81) * vp[5][2]) * model.sm[5]
            + fe[5][1] * vp[5][1]
            + fe[5][2] * vp[5][2]
        )
        tb1 = -(we2 + we5) / w[1]

        rows.append(
            ForceRow(
                no=i,
                theta1_deg=-t[1] / dr,
                fr1_n=fr1,
                bt1_deg=bt1 / dr,
                fr3_n=fr3,
                bt3_deg=bt3 / dr,
                tb_nm=tb,
                tb1_nm=tb1,
            )
        )
    return rows


def write_motion(rows: list[MotionRow], txt_path: Path, csv_path: Path) -> None:
    txt_path.parent.mkdir(parents=True, exist_ok=True)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with txt_path.open("w", encoding="utf-8", newline="") as file:
        file.write("\n      Kinematic Parameters of Output Slider Point 5\n")
        file.write("No        THETA1          X5          V5          A5\n")
        file.write("             deg           m         m/s       m/s/s\n")
        for row in rows:
            file.write(
                f"{row.no:2d}  {row.theta1_deg:12.3f}"
                f"{row.x5_m:12.5f}{row.v5_m_s:12.5f}{row.a5_m_s2:12.5f}\n"
            )

    with csv_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["No", "THETA1_deg", "X5_m", "V5_m_s", "A5_m_s2"])
        for row in rows:
            writer.writerow([row.no, row.theta1_deg, row.x5_m, row.v5_m_s, row.a5_m_s2])


def write_force(rows: list[ForceRow], txt_path: Path, csv_path: Path) -> None:
    txt_path.parent.mkdir(parents=True, exist_ok=True)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with txt_path.open("w", encoding="utf-8", newline="") as file:
        file.write("\n            The Kineto-static Analysis of a Six-bar Linkage\n")
        file.write("   NO  THETA1     FR1        BT1        FR3        BT3         TB        TB1\n")
        file.write("       (deg.)     (N)      (deg.)       (N)      (deg.)      (N.m)      (N.m)\n")
        for row in rows:
            file.write(
                f" {row.no:3d}{row.theta1_deg:6.0f}{row.fr1_n:11.3f}"
                f"{row.bt1_deg:11.3f}{row.fr3_n:11.3f}{row.bt3_deg:11.3f}"
                f"{row.tb_nm:11.3f}{row.tb1_nm:11.3f}\n"
            )

    with csv_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["NO", "THETA1_deg", "FR1_N", "BT1_deg", "FR3_N", "BT3_deg", "TB_Nm", "TB1_Nm"])
        for row in rows:
            writer.writerow(
                [
                    row.no,
                    row.theta1_deg,
                    row.fr1_n,
                    row.bt1_deg,
                    row.fr3_n,
                    row.bt3_deg,
                    row.tb_nm,
                    row.tb1_nm,
                ]
            )


def plot_curve(theta: list[float], values: list[float], title: str, ylabel: str, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    ax.plot(theta, values, color="#1f77b4", linewidth=2.0, marker="o", markersize=3.5)
    ax.set_title(title)
    ax.set_xlabel("主动曲柄转角 theta1 / (deg)")
    ax.set_ylabel(ylabel)
    ax.set_xlim(min(theta), max(theta))
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.7)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_motion(rows: list[MotionRow], output_dir: Path) -> None:
    theta = [row.theta1_deg for row in rows]
    plot_curve(theta, [row.x5_m for row in rows], "点5位移随主动曲柄转角变化曲线", "X5 / m", output_dir / "point5_x_theta.png")
    plot_curve(theta, [row.v5_m_s for row in rows], "点5速度随主动曲柄转角变化曲线", "V5 / (m/s)", output_dir / "point5_v_theta.png")
    plot_curve(theta, [row.a5_m_s2 for row in rows], "点5加速度随主动曲柄转角变化曲线", "A5 / (m/s^2)", output_dir / "point5_a_theta.png")


def plot_force(rows: list[ForceRow], output_dir: Path) -> None:
    theta = [row.theta1_deg for row in rows]
    plot_curve(theta, [row.fr1_n for row in rows], "固定铰链反力 FR1 随主动曲柄转角变化曲线", "FR1 / N", output_dir / "FR1_vs_theta.png")
    plot_curve(theta, [row.bt1_deg for row in rows], "固定铰链反力方向角 BT1 随主动曲柄转角变化曲线", "BT1 / deg", output_dir / "BT1_vs_theta.png")
    plot_curve(theta, [row.fr3_n for row in rows], "运动副反力 FR3 随主动曲柄转角变化曲线", "FR3 / N", output_dir / "FR3_vs_theta.png")
    plot_curve(theta, [row.bt3_deg for row in rows], "运动副反力方向角 BT3 随主动曲柄转角变化曲线", "BT3 / deg", output_dir / "BT3_vs_theta.png")
    plot_curve(theta, [row.tb_nm for row in rows], "平衡力矩 TB 随主动曲柄转角变化曲线", "TB / (N.m)", output_dir / "TB_vs_theta.png")
    plot_curve(theta, [row.tb1_nm for row in rows], "功率法平衡力矩 TB1 随主动曲柄转角变化曲线", "TB1 / (N.m)", output_dir / "TB1_vs_theta.png")


def output_paths(output_dir: Path, legacy_output: bool) -> dict[str, Path]:
    if legacy_output:
        return {
            "motion_txt": SCRIPT_DIR / "file01.txt",
            "motion_csv": SCRIPT_DIR / "file01.csv",
            "motion_plots": SCRIPT_DIR / "plots",
            "force_txt": SCRIPT_DIR / "force" / "file02.txt",
            "force_csv": SCRIPT_DIR / "force" / "file02.csv",
            "force_plots": SCRIPT_DIR / "force" / "plots_force",
        }

    return {
        "motion_txt": output_dir / "motion" / "file01.txt",
        "motion_csv": output_dir / "motion" / "file01.csv",
        "motion_plots": output_dir / "motion" / "plots",
        "force_txt": output_dir / "force" / "file02.txt",
        "force_csv": output_dir / "force" / "file02.csv",
        "force_plots": output_dir / "force" / "plots_force",
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="六杆刨床机构运动分析、力分析、绘图一条龙 Python 程序。")
    parser.add_argument("mode", nargs="?", choices=["all", "motion", "force"], default="all", help="运行内容，默认 all。")
    parser.add_argument("-o", "--output-dir", type=Path, default=SCRIPT_DIR / "python_results", help="输出根目录，默认 code/python_results。")
    parser.add_argument("--step", type=float, default=10.0, help="主动曲柄转角步长，单位 deg，默认 10。")
    parser.add_argument("--legacy-output", action="store_true", help="写入原 C 程序同名输出文件：file01.txt 和 force/file02.txt。")
    parser.add_argument("--no-plots", action="store_true", help="只计算并写表格，不生成图片。")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    paths = output_paths(args.output_dir, args.legacy_output)

    if args.mode in {"all", "motion"}:
        motion_rows = compute_motion_rows(args.step)
        write_motion(motion_rows, paths["motion_txt"], paths["motion_csv"])
        if not args.no_plots:
            plot_motion(motion_rows, paths["motion_plots"])
        print(f"运动分析表格: {paths['motion_txt']}")
        print(f"运动分析 CSV : {paths['motion_csv']}")
        if not args.no_plots:
            print(f"运动分析图片: {paths['motion_plots']}")

    if args.mode in {"all", "force"}:
        force_rows = compute_force_rows(args.step)
        write_force(force_rows, paths["force_txt"], paths["force_csv"])
        if not args.no_plots:
            plot_force(force_rows, paths["force_plots"])
        print(f"力分析表格: {paths['force_txt']}")
        print(f"力分析 CSV : {paths['force_csv']}")
        if not args.no_plots:
            print(f"力分析图片: {paths['force_plots']}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

from __future__ import annotations

"""
SUBK.C 的 Python 版杆组运动分析库。

本文件只保存通用运动学子程序，不负责读配置、不负责输出文件。
主程序 `main_motion.py` 通过 `from subk import ...` 调用这些函数。

数组约定：
- 点数组 p/vp/ap 均按 1 基下标使用；
- p[i][1]、vp[i][1]、ap[i][1] 表示 x 方向；
- p[i][2]、vp[i][2]、ap[i][2] 表示 y 方向；
- t[k]、w[k]、e[k] 分别表示构件 k 的角位移、角速度、角加速度。

函数名称沿用原 SUBK.C：
- bark：BAR 单杆组运动分析；
- rprk：RPR 杆组运动分析；
- rrpk：RRP 杆组运动分析。
"""

import math


# 数组大小略大于当前机构实际点数/构件数，方便保持原 C 程序编号。
POINT_COUNT = 20
LINK_COUNT = 10


def point_array() -> list[list[float]]:
    """创建点坐标/速度/加速度数组。

    每行有 3 列，是为了支持 [1]、[2] 两个方向下标。
    第 0 列不用，只用于保留 C 程序的 1 基下标习惯。
    """
    return [[0.0, 0.0, 0.0] for _ in range(POINT_COUNT + 1)]


def link_array() -> list[float]:
    """创建构件角位移/角速度/角加速度数组。"""
    return [0.0 for _ in range(LINK_COUNT + 1)]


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
    """BAR 杆组运动分析：由基点 n1 求杆端点 n2。

    参数：
    - n1：已知基点点号；
    - n2：待求端点点号；
    - k：该杆所属构件号；
    - r1：杆长；
    - gam：杆局部坐标相对构件角度的附加角，通常取 0。
    """
    # 杆端相对基点的 x/y 分量。
    rx2 = r1 * math.cos(t[k] + gam)
    ry2 = r1 * math.sin(t[k] + gam)

    # 位置：p2 = p1 + r。
    p[n2][1] = p[n1][1] + rx2
    p[n2][2] = p[n1][2] + ry2

    # 速度：v2 = v1 + omega x r。
    vp[n2][1] = vp[n1][1] - ry2 * w[k]
    vp[n2][2] = vp[n1][2] + rx2 * w[k]

    # 加速度：a2 = a1 + alpha x r - omega^2 r。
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
    """RPR 杆组运动分析：求导杆角运动和移动副相对运动。

    本刨床机构中用于“固定铰点 3 - 导杆 2 - 曲柄端点 2”的求解。

    返回：
    - r2：移动副相对位移；
    - vr2：移动副相对速度；
    - ar2：移动副相对加速度。
    """
    dx21 = p[n2][1] - p[n1][1]
    dy21 = p[n2][2] - p[n1][2]
    test = dx21 * dx21 + dy21 * dy21 - r1 * r1
    if test < 0:
        raise ValueError("RPR rod group cannot be assembled.")

    # 根据几何关系求导杆方向角。
    r2 = math.sqrt(test)
    phi = math.atan2(dy21, dx21)
    alpha = math.atan(r1 / r2)
    t[k1] = phi + alpha if m > 0 else phi - alpha
    t[k2] = t[k1]

    # 速度分析：把两点相对速度投影到导杆法向和切向。
    ct = math.cos(t[k1])
    st = math.sin(t[k1])
    q = dx21 * ct + dy21 * st
    vx21 = vp[n2][1] - vp[n1][1]
    vy21 = vp[n2][2] - vp[n1][2]
    w[k1] = (vy21 * ct - vx21 * st) / q
    w[k2] = w[k1]
    vr2 = (vy21 * dy21 + vx21 * dx21) / q

    # 加速度分析：包含向心项和科氏加速度项。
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
    """RRP 杆组运动分析：求连杆和水平输出滑块运动。

    本刨床机构中用于“导杆端点 4 - 连杆 4 - 输出滑块点 5”的求解。
    构件 k3 是水平导轨，角度为 0。
    """
    t[k2] = t[k3]
    dx12 = p[n1][1] - p[n2][1]
    dy12 = p[n1][2] - p[n2][2]
    ssq = dx12 * dx12 + dy12 * dy12
    phi = math.atan2(dy12, dx12)
    ep = math.sqrt(ssq) * math.cos(phi - t[k3])
    u = math.sqrt(ssq) * math.sin(phi - t[k3])
    if (r1 - abs(u)) < 0:
        raise ValueError("RRP rod group cannot be assembled.")

    # 由连杆长度和导轨方向求滑块相对导轨参考点的位移。
    fp = math.sqrt(r1 * r1 - u * u)
    r2 = ep + fp if m > 0 else ep - fp
    cb = math.cos(t[k3])
    sb = math.sin(t[k3])
    p[n3][1] = p[n2][1] + r2 * cb
    p[n3][2] = p[n2][2] + r2 * sb

    # 求连杆角度和滑块速度。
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

    # 求连杆角加速度和滑块加速度。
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

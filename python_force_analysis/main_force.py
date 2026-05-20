from __future__ import annotations

"""
力分析 Python 主程序。

对应 `final1.pdf` 第五章“机构的动态静力分析”：
- 先用运动分析结果求各构件质心的速度、加速度；
- 再从外力已知的末端 RRP 杆组开始，按 RRP -> RPR -> 主动件 的顺序反推运动副反力；
- 最后输出固定铰链反力 FR1、FR3，以及主动件上的平衡力矩 TB。

本程序对应原 C 版动态静力分析主程序：
- 运动学计算由 subk.py 提供；
- 杆组力分析由 subf.py 提供；
- 主程序只负责参数读取、调用顺序、结果输出和绘图。
"""

import argparse
import csv
import json
import math
from dataclasses import dataclass, field, is_dataclass
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from subf import ForceModel
from subk import bark, link_array, point_array, rprk, rrpk


SCRIPT_DIR = Path(__file__).resolve().parent

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


@dataclass
class MechanismParams:
    """机构运动参数。长度单位 m，转速单位 r/min，角度单位 deg。"""

    # O1O2 机架长度。
    l13_m: float = 0.37000
    # 主动曲柄 O1A 长度。
    l12_m: float = 0.11077
    # 导杆 O2B 有效长度。
    l34_m: float = 0.53445
    # 连杆 B 到滑块点 5 的长度。
    l45_m: float = 0.13896
    # 水平导轨相对 O2 的高度。
    h_guide_m: float = 0.57890
    # 主动曲柄转速。
    n1_rpm: float = 56.0
    # 转向符号；本设计取 -1，使运动方向与报告中的机构图一致。
    rotation_sign: float = -1.0
    # 计算步长。
    step_deg: float = 10.0


@dataclass
class ForceParams:
    """动态静力分析参数。"""

    # final1.pdf 表 2.1.1：导杆质量 m3。程序内部沿用原 C 程序编号，存入 model.sm[2]。
    guide_link_mass_kg: float = 22.0
    # 滑块/刨刀质量 m5。
    slider_mass_kg: float = 60.0
    # 导杆绕质心的转动惯量 JS3。
    guide_link_inertia_kg_m2: float = 1.2
    # 工作阻力最大值 Qmax。
    qmax_n: float = 5500.0
    # 工作阻力施加在点 5，即刨刀/滑块输出点。
    load_point: int = 5
    # True 表示仅在点 5 沿 x 正方向运动时施加工作阻力。
    load_when_vx_positive: bool = True
    # 工作行程两端各有 0.05H 空刀距离，中间才施加 Qmax。
    idle_ratio_each_end: float = 0.05
    # 若手动给定切削区间，则使用这两个值；否则由一周运动自动扫描左右极限。
    cut_x_min_m: float | None = None
    cut_x_max_m: float | None = None
    # 超出切削区间时是否清零工作阻力。
    clear_load_when_outside: bool = True
    # 自动扫描切削区间时使用的角度步长。
    window_scan_step_deg: float = 0.1


@dataclass
class OutputParams:
    """输出目录参数。"""

    output_dir: str = "results"
    plot_dir: str = "plots_force"


@dataclass
class ForceConfig:
    """力分析配置。"""

    mechanism: MechanismParams = field(default_factory=MechanismParams)
    force: ForceParams = field(default_factory=ForceParams)
    output: OutputParams = field(default_factory=OutputParams)


@dataclass(frozen=True)
class ForceRow:
    """一行力分析结果。"""

    no: int
    theta1_deg: float
    # FR1/BT1：固定铰链点 1 的反力大小和方向角。
    fr1_n: float
    bt1_deg: float
    # FR3/BT3：固定铰链点 3 的反力大小和方向角。
    fr3_n: float
    bt3_deg: float
    # TB：杆组法求得的主动件平衡力矩；TB1：功率法校核值。
    tb_nm: float
    tb1_nm: float


def update_dataclass(instance: Any, data: dict[str, Any]) -> None:
    """把 JSON 字典写入 dataclass，自动忽略 _说明 一类说明字段。"""
    for key, value in data.items():
        if key.startswith("_") or not hasattr(instance, key):
            continue
        current = getattr(instance, key)
        if is_dataclass(current) and isinstance(value, dict):
            update_dataclass(current, value)
        else:
            setattr(instance, key, value)


def load_config(path: Path) -> ForceConfig:
    """读取力分析配置。"""
    cfg = ForceConfig()
    if path.exists():
        with path.open("r", encoding="utf-8") as file:
            update_dataclass(cfg, json.load(file))
    return cfg


def solve_state(theta_deg: float, mech: MechanismParams) -> tuple[list[list[float]], list[list[float]], list[list[float]], list[float], list[float], list[float]]:
    """调用 subk.py 求指定曲柄角下的位置、速度、加速度和角运动参数。"""
    # 这部分与运动分析主程序相同，只是力分析还需要 t/w/e 和质心点 7、8。
    p = point_array()
    vp = point_array()
    ap = point_array()
    t = link_array()
    w = link_array()
    e = link_array()
    dr = math.pi / 180.0

    # 点 1、3、6 是固定参考点：O1、O2、水平导轨参考点。
    p[1][1] = 0.0
    p[1][2] = mech.l13_m
    p[3][1] = 0.0
    p[3][2] = 0.0
    p[6][1] = 0.0
    p[6][2] = mech.h_guide_m

    t[1] = mech.rotation_sign * theta_deg * dr
    w[1] = mech.rotation_sign * 2.0 * math.pi * mech.n1_rpm / 60.0
    e[1] = 0.0
    t[6] = 0.0
    w[6] = 0.0
    e[6] = 0.0

    # 主动件、RPR 杆组、导杆、RRP 杆组的运动求解顺序与 main_motion.py 一致。
    bark(1, 2, 1, mech.l12_m, 0.0, t, w, e, p, vp, ap)
    rprk(1, 3, 2, 2, 3, 0.0, t, w, e, p, vp, ap)
    bark(3, 4, 2, mech.l34_m, 0.0, t, w, e, p, vp, ap)
    rrpk(1, 4, 6, 5, 4, 5, 6, mech.l45_m, t, w, e, p, vp, ap)

    # 动态静力分析需要质心运动参数：
    # 点 7 取导杆中点，点 8 取连杆 4-5 中点。
    bark(3, 7, 2, 0.5 * mech.l34_m, 0.0, t, w, e, p, vp, ap)
    bark(4, 8, 4, 0.5 * mech.l45_m, 0.0, t, w, e, p, vp, ap)
    return p, vp, ap, t, w, e


def compute_cut_window(cfg: ForceConfig) -> tuple[float, float]:
    """自动或手动确定工作阻力施加区间。"""
    # 如果配置文件已经指定左右边界，就直接采用；适合和报告中的 -23.66mm、264.34mm 对齐。
    if cfg.force.cut_x_min_m is not None and cfg.force.cut_x_max_m is not None:
        return cfg.force.cut_x_min_m, cfg.force.cut_x_max_m

    # 否则扫描点 5 在一周内的 x 坐标极值，得到总行程 H。
    x_min = math.inf
    x_max = -math.inf
    theta = 0.0
    while theta <= 360.0 + 1e-9:
        p, _, _, _, _, _ = solve_state(theta, cfg.mechanism)
        x = p[cfg.force.load_point][1]
        x_min = min(x_min, x)
        x_max = max(x_max, x)
        theta += cfg.force.window_scan_step_deg

    # 按报告要求，工作行程两端各留 0.05H 空刀距离。
    stroke = x_max - x_min
    return x_min + cfg.force.idle_ratio_each_end * stroke, x_max - cfg.force.idle_ratio_each_end * stroke


def compute_rows(cfg: ForceConfig) -> list[ForceRow]:
    """扫描曲柄一周，生成力分析结果。"""
    cut_x_min, cut_x_max = compute_cut_window(cfg)
    # ForceModel 内部封装工作阻力、构件质量/惯量和 rrpf/rprf/barf 三类杆组力分析函数。
    model = ForceModel(cfg.force, cut_x_min, cut_x_max)
    rows: list[ForceRow] = []
    step_count = int(round(360.0 / cfg.mechanism.step_deg))
    dr = math.pi / 180.0

    for i in range(step_count + 1):
        theta = i * cfg.mechanism.step_deg
        p, vp, ap, t, w, e = solve_state(theta, cfg.mechanism)
        fr = point_array()
        fk = point_array()

        # 1) 从末端 RRP 杆组开始，因为滑块点 5 的工作阻力已知。
        #    点 10 是滑块与机架导轨之间移动副反力的辅助编号。
        model.rrpf(4, 10, 5, 8, 5, 0, 5, cfg.force.load_point, 4, 5, p, vp, ap, t, e, fr)

        # 2) RRP 求出的点 4 反力作为 RPR 杆组的已知外力，继续求点 2、点 3 反力。
        model.rprf(3, 2, 7, 2, 4, 0, 0, 2, 3, p, vp, ap, t, e, fr, fk)

        # 3) 主动件 1 已知点 2 受力，求使其平衡所需的主动件力矩 TB。
        tb = model.barf(1, 1, 2, 1, p, ap, e, fr)

        # 把反力的 x/y 分量转换成“大小 + 方向角”，用于和报告表格一致。
        fr1 = math.hypot(fr[1][1], fr[1][2])
        bt1 = math.atan2(fr[1][2], fr[1][1]) / dr
        fr3 = math.hypot(fr[3][1], fr[3][2])
        bt3 = math.atan2(fr[3][2], fr[3][1]) / dr

        # 功率法校核：
        # 惯性力、重力和工作阻力对机构的瞬时功率之和，除以主动件角速度，得到 TB1。
        # 若 TB 与 TB1 很接近，说明杆组力分析的符号和传递关系基本正确。
        fe = model.power_load.apply(p, vp, cfg.force.load_point)
        we2 = -(ap[7][1] * vp[7][1] + (ap[7][2] + 9.81) * vp[7][2]) * model.sm[2] - e[2] * w[2] * model.sj[2]
        we5 = -(ap[5][1] * vp[5][1] + (ap[5][2] + 9.81) * vp[5][2]) * model.sm[5] + fe[5][1] * vp[5][1] + fe[5][2] * vp[5][2]
        tb1 = -(we2 + we5) / w[1]
        rows.append(ForceRow(i, theta, fr1, bt1, fr3, bt3, tb, tb1))
    return rows


def write_rows(rows: list[ForceRow], output_dir: Path) -> tuple[Path, Path]:
    """写出 TXT 和 CSV 结果文件。"""
    output_dir.mkdir(parents=True, exist_ok=True)
    txt_path = output_dir / "file02.txt"
    csv_path = output_dir / "file02.csv"

    with txt_path.open("w", encoding="utf-8", newline="") as file:
        file.write("\n            The Kineto-static Analysis of a Six-bar Linkage\n")
        file.write("   NO  THETA1     FR1        BT1        FR3        BT3         TB        TB1\n")
        file.write("       (deg.)     (N)      (deg.)       (N)      (deg.)      (N.m)      (N.m)\n")
        for row in rows:
            file.write(f" {row.no:3d}{row.theta1_deg:6.0f}{row.fr1_n:11.3f}{row.bt1_deg:11.3f}{row.fr3_n:11.3f}{row.bt3_deg:11.3f}{row.tb_nm:11.3f}{row.tb1_nm:11.3f}\n")

    with csv_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["NO", "THETA1_deg", "FR1_N", "BT1_deg", "FR3_N", "BT3_deg", "TB_Nm", "TB1_Nm"])
        for row in rows:
            writer.writerow([row.no, row.theta1_deg, row.fr1_n, row.bt1_deg, row.fr3_n, row.bt3_deg, row.tb_nm, row.tb1_nm])
    return txt_path, csv_path


def plot_curve(theta: list[float], y: list[float], title: str, ylabel: str, output_path: Path) -> None:
    """绘制单条曲线。"""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    ax.plot(theta, y, marker="o", linewidth=2.0, markersize=3.5)
    ax.set_title(title)
    ax.set_xlabel("主动曲柄转角 theta1 / deg")
    ax.set_ylabel(ylabel)
    ax.grid(True, linestyle="--", alpha=0.7)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_rows(rows: list[ForceRow], plot_dir: Path) -> None:
    """绘制反力和平衡力矩曲线。"""
    theta = [row.theta1_deg for row in rows]
    plot_curve(theta, [row.fr1_n for row in rows], "固定铰链反力 FR1 曲线", "FR1 / N", plot_dir / "FR1_vs_theta.png")
    plot_curve(theta, [row.fr3_n for row in rows], "固定铰链反力 FR3 曲线", "FR3 / N", plot_dir / "FR3_vs_theta.png")
    plot_curve(theta, [row.tb_nm for row in rows], "平衡力矩 TB 曲线", "TB / (N.m)", plot_dir / "TB_vs_theta.png")
    plot_curve(theta, [row.tb1_nm for row in rows], "功率法平衡力矩 TB1 曲线", "TB1 / (N.m)", plot_dir / "TB1_vs_theta.png")


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(description="力分析 Python 主程序。")
    parser.add_argument("-c", "--config", type=Path, default=SCRIPT_DIR / "mechanism_config.json", help="力分析配置文件。")
    parser.add_argument("--no-plots", action="store_true", help="只输出数据，不生成曲线。")
    return parser.parse_args()


def main() -> int:
    """力分析入口。"""
    args = parse_args()
    cfg = load_config(args.config)
    rows = compute_rows(cfg)
    output_dir = SCRIPT_DIR / cfg.output.output_dir
    txt_path, csv_path = write_rows(rows, output_dir)
    if not args.no_plots:
        plot_rows(rows, output_dir / cfg.output.plot_dir)
    print(f"力分析 TXT: {txt_path}")
    print(f"力分析 CSV: {csv_path}")
    if not args.no_plots:
        print(f"力分析图像: {output_dir / cfg.output.plot_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

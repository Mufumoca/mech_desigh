from __future__ import annotations

"""
运动分析 Python 主程序。

对应 `final1.pdf` 第四章“机构的运动分析”：
- 4.1 中把机构拆成“主动件 + RPR 杆组 + RRP 杆组”；
- 4.2 中列出的 bark、rprk、rrpk 调用关系，就在本文件的 `solve_state()` 中实现；
- 4.3、4.4 的结果表格和曲线，由 `write_rows()`、`plot_rows()` 输出。

用途：
1. 读取 `mechanism_config.json` 中的机构尺寸、转速、步长和输出目录；
2. 调用 `subk.py` 中的杆组运动分析函数，逐角度求解机构运动状态；
3. 输出点 5，也就是输出滑块/刨刀点的位移、速度、加速度；
4. 生成 TXT、CSV 和三张曲线图。



下标约定：
原课程设计 C 程序按 1 基下标使用数组，例如 p[5][1] 表示点 5 的 x 坐标。
本 Python 程序为了保持公式和编号一致，也保留这种写法。
"""

import argparse
import csv
import json
import math
from dataclasses import dataclass, field, is_dataclass
from pathlib import Path
from typing import Any

import matplotlib

# 使用非交互后端，保证在没有图形界面的终端里也能保存 PNG 图片。
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 从SUBK 库导入杆组运动分析函数和数组创建函数。
from subk import bark, link_array, point_array, rprk, rrpk


# 当前脚本所在目录，所有默认配置和输出路径都以此目录为基准。
SCRIPT_DIR = Path(__file__).resolve().parent

# 设置中文字体，避免曲线图标题、坐标轴标签乱码。
plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


@dataclass
class MechanismParams:
    """机构运动学参数。单位：m、r/min、deg。"""

    # O1O2 机架长度。
    l13_m: float = 0.37000
    # 主动曲柄 O1A 长度。
    l12_m: float = 0.11077
    # 导杆 O2B 有效长度。
    l34_m: float = 0.53445
    # 连杆 B 到输出滑块点 5 的长度。
    l45_m: float = 0.13896
    # 输出滑块水平导轨相对 O2 的高度。
    h_guide_m: float = 0.57890
    # 主动曲柄转速，单位 r/min。
    n1_rpm: float = 56.0
    # 主动曲柄转向。-1 表示按当前建模方向顺时针扫描。
    rotation_sign: float = -1.0
    # 曲柄转角步长，单位 deg。
    step_deg: float = 10.0


@dataclass
class OutputParams:
    """输出目录参数。路径均相对当前 Python 文件夹。"""

    # TXT、CSV 总输出目录。
    output_dir: str = "results"
    # 曲线图片输出子目录。
    plot_dir: str = "plots"


@dataclass
class MotionConfig:
    """运动分析完整配置。"""

    mechanism: MechanismParams = field(default_factory=MechanismParams)
    output: OutputParams = field(default_factory=OutputParams)


@dataclass(frozen=True)
class MotionRow:
    """运动分析结果表的一行数据。"""

    # no 是结果表序号；theta1_deg 是主动曲柄 1 的转角。
    no: int
    theta1_deg: float
    # 点 5 是输出滑块/刨刀点，只关心水平导轨方向的 x 分量。
    x5_m: float
    v5_m_s: float
    a5_m_s2: float


def update_dataclass(instance: Any, data: dict[str, Any]) -> None:
    """把 JSON 字典写入 dataclass。

    JSON 中的 `_说明` 等字段只用于阅读，程序会自动忽略。
    如果字段本身还是 dataclass，就递归写入，例如 mechanism.l12_m。
    """
    for key, value in data.items():
        if key.startswith("_") or not hasattr(instance, key):
            continue
        current = getattr(instance, key)
        if is_dataclass(current) and isinstance(value, dict):
            update_dataclass(current, value)
        else:
            setattr(instance, key, value)


def load_config(path: Path) -> MotionConfig:
    """读取运动分析配置文件。

    如果配置文件不存在，则使用 dataclass 中的默认参数。
    """
    cfg = MotionConfig()
    if path.exists():
        with path.open("r", encoding="utf-8") as file:
            update_dataclass(cfg, json.load(file))
    return cfg


def solve_state(theta_deg: float, mech: MechanismParams) -> tuple[list[list[float]], list[list[float]], list[list[float]]]:
    """求指定主动曲柄转角下的机构运动状态。

    返回：
    - p：各点位置；
    - vp：各点速度；
    - ap：各点加速度。

    主要求解顺序：
    1. 由主动曲柄杆 1 求点 2；
    2. 由 RPR 杆组求导杆 2 的角运动；
    3. 由导杆长度求点 4；
    4. 由 RRP 杆组求水平滑块点 5。
    """
    # p/vp/ap 分别保存点的位置、速度、加速度；t/w/e 分别保存构件角位移、角速度、角加速度。
    p = point_array()
    vp = point_array()
    ap = point_array()
    t = link_array()
    w = link_array()
    e = link_array()
    dr = math.pi / 180.0

    # 固定铰点和导轨参考点坐标：
    # 点 1：主动曲柄固定铰 O1；点 3：导杆固定铰 O2；点 6：水平导轨上的参考点。
    p[1][1] = 0.0
    p[1][2] = mech.l13_m
    p[3][1] = 0.0
    p[3][2] = 0.0
    p[6][1] = 0.0
    p[6][2] = mech.h_guide_m

    # 主动曲柄角位移、角速度、角加速度。
    t[1] = mech.rotation_sign * theta_deg * dr
    w[1] = mech.rotation_sign * 2.0 * math.pi * mech.n1_rpm / 60.0
    e[1] = 0.0

    # 构件 6 表示水平导轨方向，角度、角速度、角加速度均为 0。
    t[6] = 0.0
    w[6] = 0.0
    e[6] = 0.0

    # 1) 主动件 1：由 O1(点1) 和曲柄长度 l12 求曲柄端点 A(点2)。
    bark(1, 2, 1, mech.l12_m, 0.0, t, w, e, p, vp, ap)

    # 2) RPR 杆组：点2 与固定铰 O2(点3) 构成转动-移动-转动关系，求导杆构件 2 的运动。
    rprk(1, 3, 2, 2, 3, 0.0, t, w, e, p, vp, ap)

    # 3) 导杆：由 O2(点3) 沿导杆构件 2，取长度 l34，求与连杆相连的点4。
    bark(3, 4, 2, mech.l34_m, 0.0, t, w, e, p, vp, ap)

    # 4) RRP 杆组：点4 通过连杆 4-5 推动点5 沿水平导轨 6 运动。
    rrpk(1, 4, 6, 5, 4, 5, 6, mech.l45_m, t, w, e, p, vp, ap)
    return p, vp, ap


def compute_rows(cfg: MotionConfig) -> list[MotionRow]:
    """扫描主动曲柄一周，生成运动分析结果表。"""
    rows: list[MotionRow] = []
    step_count = int(round(360.0 / cfg.mechanism.step_deg))
    # 包含 0 和 360 两个端点，便于检查一个完整周期首尾是否闭合。
    for i in range(step_count + 1):
        theta = i * cfg.mechanism.step_deg
        p, vp, ap = solve_state(theta, cfg.mechanism)
        # 本课程设计输出点 5 的 x 向位移、速度和加速度。
        rows.append(MotionRow(i, theta, p[5][1], vp[5][1], ap[5][1]))
    return rows


def write_rows(rows: list[MotionRow], output_dir: Path) -> tuple[Path, Path]:
    """写出 TXT 和 CSV 结果文件。"""
    output_dir.mkdir(parents=True, exist_ok=True)
    txt_path = output_dir / "file01.txt"
    csv_path = output_dir / "file01.csv"

    # TXT 表格格式
    with txt_path.open("w", encoding="utf-8", newline="") as file:
        file.write("\n      Kinematic Parameters of Output Slider Point 5\n")
        file.write("No        THETA1          X5          V5          A5\n")
        file.write("             deg           m         m/s       m/s/s\n")
        for row in rows:
            file.write(f"{row.no:2d}  {row.theta1_deg:12.3f}{row.x5_m:12.5f}{row.v5_m_s:12.5f}{row.a5_m_s2:12.5f}\n")

    # CSV 使用 utf-8-sig，方便 Excel 直接打开不乱码。
    with csv_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["No", "THETA1_deg", "X5_m", "V5_m_s", "A5_m_s2"])
        for row in rows:
            writer.writerow([row.no, row.theta1_deg, row.x5_m, row.v5_m_s, row.a5_m_s2])
    return txt_path, csv_path


def plot_curve(theta: list[float], y: list[float], title: str, ylabel: str, output_path: Path) -> None:
    """绘制单条曲线并保存为 PNG。"""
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


def plot_rows(rows: list[MotionRow], plot_dir: Path) -> None:
    """绘制点 5 位移、速度、加速度三张曲线。"""
    theta = [row.theta1_deg for row in rows]
    plot_curve(theta, [row.x5_m for row in rows], "点5位移曲线", "X5 / m", plot_dir / "point5_x_theta.png")
    plot_curve(theta, [row.v5_m_s for row in rows], "点5速度曲线", "V5 / (m/s)", plot_dir / "point5_v_theta.png")
    plot_curve(theta, [row.a5_m_s2 for row in rows], "点5加速度曲线", "A5 / (m/s^2)", plot_dir / "point5_a_theta.png")


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(description="运动分析 Python 主程序。")
    parser.add_argument("-c", "--config", type=Path, default=SCRIPT_DIR / "mechanism_config.json", help="运动分析配置文件。")
    parser.add_argument("--no-plots", action="store_true", help="只输出数据，不生成曲线。")
    return parser.parse_args()


def main() -> int:
    """程序入口：读取配置、计算、输出。"""
    args = parse_args()
    cfg = load_config(args.config)
    rows = compute_rows(cfg)
    output_dir = SCRIPT_DIR / cfg.output.output_dir
    txt_path, csv_path = write_rows(rows, output_dir)
    if not args.no_plots:
        plot_rows(rows, output_dir / cfg.output.plot_dir)
    print(f"运动分析 TXT: {txt_path}")
    print(f"运动分析 CSV: {csv_path}")
    if not args.no_plots:
        print(f"运动分析图像: {output_dir / cfg.output.plot_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

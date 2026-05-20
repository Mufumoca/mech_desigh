from pathlib import Path
import argparse
import csv
import math

import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = [
    "SimHei",
    "Microsoft YaHei",
    "Arial Unicode MS",
    "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False


def normalize_name(name):
    return "".join(ch.lower() for ch in name if ch.isalnum())


def find_column(fieldnames, candidates):
    normalized = {normalize_name(name): name for name in fieldnames}
    for candidate in candidates:
        key = normalize_name(candidate)
        if key in normalized:
            return normalized[key]
    return None


def read_float(row, column):
    return float(row[column])


def read_value_or_magnitude(row, fieldnames, value_names, x_names, y_names):
    value_col = find_column(fieldnames, value_names)
    if value_col is not None:
        return read_float(row, value_col)

    x_col = find_column(fieldnames, x_names)
    y_col = find_column(fieldnames, y_names)
    if x_col is None or y_col is None:
        raise KeyError(
            "Missing columns. Need either "
            f"{value_names[0]} or both {x_names[0]} and {y_names[0]}."
        )

    x_value = read_float(row, x_col)
    y_value = read_float(row, y_col)
    return math.hypot(x_value, y_value)


def read_force_table(input_path):
    theta = []
    fr1 = []
    fr3 = []
    tb = []

    with input_path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError(f"No CSV header found in {input_path}")

        fieldnames = reader.fieldnames
        theta_col = find_column(
            fieldnames,
            ["theta1_deg", "theta_deg", "theta1", "theta", "THETA1"],
        )
        tb_col = find_column(fieldnames, ["tb", "TB", "balance_torque", "tb_n_m"])

        if theta_col is None:
            raise KeyError("Missing crank angle column, for example theta1_deg.")
        if tb_col is None:
            raise KeyError("Missing balance torque column TB.")

        for row in reader:
            theta.append(read_float(row, theta_col))
            fr1.append(
                read_value_or_magnitude(
                    row,
                    fieldnames,
                    ["fr1", "FR1", "fr1_n"],
                    ["fr1x", "FR1X", "fr1_x", "fr1x_n"],
                    ["fr1y", "FR1Y", "fr1_y", "fr1y_n"],
                )
            )
            fr3.append(
                read_value_or_magnitude(
                    row,
                    fieldnames,
                    ["fr3", "FR3", "fr3_n"],
                    ["fr3x", "FR3X", "fr3_x", "fr3x_n"],
                    ["fr3y", "FR3Y", "fr3_y", "fr3y_n"],
                )
            )
            tb.append(read_float(row, tb_col))

    if not theta:
        raise ValueError(f"No data rows found in {input_path}")

    return theta, fr1, fr3, tb


def smooth_curve(theta, values):
    theta_arr = np.asarray(theta, dtype=float)
    values_arr = np.asarray(values, dtype=float)
    theta_dense = np.linspace(theta_arr.min(), theta_arr.max(), 721)
    values_dense = np.interp(theta_dense, theta_arr, values_arr)

    return theta_dense, values_dense


def plot_single(theta, values, ylabel, title, output_path):
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    theta_dense, values_dense = smooth_curve(theta, values)

    ax.plot(theta_dense, values_dense, color="navy", linewidth=2.0)
    ax.plot(theta, values, "o", color="navy", markersize=3.5, markerfacecolor="white")
    ax.set_xlabel("曲柄转角 theta1 (deg)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.7)
    ax.set_xlim(min(theta), max(theta))
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description="Plot FR1, FR3 and TB curves from force analysis CSV."
    )
    parser.add_argument(
        "-i",
        "--input",
        default="force_output.csv",
        help="force analysis CSV file, default: force_output.csv",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="plots_force",
        help="output directory, default: plots_force",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)

    if not input_path.exists():
        csv_files = sorted(Path(".").glob("*.csv"))
        csv_list = "\n".join(f"  - {path}" for path in csv_files)
        if not csv_list:
            csv_list = "  当前目录没有 CSV 文件。"

        raise SystemExit(
            f"找不到力分析数据文件：{input_path}\n\n"
            "请先运行动态静力分析主程序，生成包含 FR1、FR3、TB 的 CSV 文件，"
            "或用 -i 指定已有数据文件。\n\n"
            "脚本支持的表头示例：\n"
            "  theta1_deg,FR1,FR3,TB\n"
            "或：\n"
            "  theta1_deg,FR1X,FR1Y,FR3X,FR3Y,TB\n\n"
            "当前目录已有 CSV：\n"
            f"{csv_list}\n\n"
            "示例命令：\n"
            "  python .\\plot_force_curves.py -i 你的力分析输出.csv -o plots_force"
        )

    output_dir.mkdir(parents=True, exist_ok=True)

    theta, fr1, fr3, tb = read_force_table(input_path)

    plot_single(
        theta,
        fr1,
        "固定铰链反力 FR1 (N)",
        "固定铰链反力 FR1 随曲柄转角变化曲线",
        output_dir / "fr1_vs_theta.png",
    )
    plot_single(
        theta,
        fr3,
        "固定铰链反力 FR3 (N)",
        "固定铰链反力 FR3 随曲柄转角变化曲线",
        output_dir / "fr3_vs_theta.png",
    )
    plot_single(
        theta,
        tb,
        "平衡力矩 TB (N·m)",
        "平衡力矩 TB 随曲柄转角变化曲线",
        output_dir / "tb_vs_theta.png",
    )

    print(f"Input file: {input_path}")
    print(f"Output directory: {output_dir}")
    print(f"Generated: {output_dir / 'fr1_vs_theta.png'}")
    print(f"Generated: {output_dir / 'fr3_vs_theta.png'}")
    print(f"Generated: {output_dir / 'tb_vs_theta.png'}")


if __name__ == "__main__":
    main()

from pathlib import Path
import argparse
import csv

import matplotlib.pyplot as plt
import numpy as np

try:
    from scipy.interpolate import CubicSpline
except ImportError:
    CubicSpline = None


plt.rcParams["font.sans-serif"] = [
    "SimHei",
    "Microsoft YaHei",
    "Arial Unicode MS",
    "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False


def read_csv(input_path):
    theta = []
    displacement = []
    velocity = []
    acceleration = []

    with input_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            theta.append(float(row["theta1_deg"]))
            displacement.append(float(row["s5_m"]))
            velocity.append(float(row["v5_m_s"]))
            acceleration.append(float(row["a5_m_s2"]))

    if not theta:
        raise ValueError(f"No data rows found in {input_path}")

    return theta, displacement, velocity, acceleration


def smooth(theta, values):
    theta_arr = np.asarray(theta, dtype=float)
    values_arr = np.asarray(values, dtype=float)
    theta_dense = np.linspace(theta_arr.min(), theta_arr.max(), 721)

    if CubicSpline is not None and len(theta_arr) >= 3:
        values_dense = CubicSpline(theta_arr, values_arr, bc_type="natural")(theta_dense)
    else:
        values_dense = np.interp(theta_dense, theta_arr, values_arr)

    return theta_dense, values_dense


def plot_curve(theta, values, ylabel, title, output_path):
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    theta_dense, values_dense = smooth(theta, values)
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
    parser = argparse.ArgumentParser(description="Plot link-5 slider motion curves.")
    parser.add_argument("-i", "--input", default="action_output.csv")
    parser.add_argument("-o", "--output-dir", default="plots_action")
    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    theta, displacement, velocity, acceleration = read_csv(input_path)

    plot_curve(
        theta,
        displacement,
        "位移 S5 (m)",
        "构件5位移随曲柄转角变化曲线",
        output_dir / "link5_displacement.png",
    )
    plot_curve(
        theta,
        velocity,
        "速度 V5 (m/s)",
        "构件5速度随曲柄转角变化曲线",
        output_dir / "link5_velocity.png",
    )
    plot_curve(
        theta,
        acceleration,
        "加速度 A5 (m/s^2)",
        "构件5加速度随曲柄转角变化曲线",
        output_dir / "link5_acceleration.png",
    )

    print(f"Generated curves in {output_dir}")


if __name__ == "__main__":
    main()

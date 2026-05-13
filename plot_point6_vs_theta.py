from pathlib import Path
import argparse

import matplotlib.pyplot as plt
import numpy as np

try:
    from scipy.interpolate import CubicSpline
except ImportError:
    CubicSpline = None


# Make Chinese titles and minus signs display correctly on Windows.
plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def read_point6_table(input_path: Path):
    """Read THETA1, X6, V6, A6 columns from file01.txt."""
    theta = []
    x6 = []
    v6 = []
    a6 = []

    with input_path.open("r", encoding="utf-8") as f:
        for raw_line in f:
            parts = raw_line.split()
            if len(parts) != 5:
                continue

            try:
                int(parts[0])
                theta_value = float(parts[1])
                x_value = float(parts[2])
                v_value = float(parts[3])
                a_value = float(parts[4])
            except ValueError:
                continue

            theta.append(theta_value)
            x6.append(x_value)
            v6.append(v_value)
            a6.append(a_value)

    if not theta:
        raise ValueError(f"No numeric data rows found in {input_path}")

    return theta, x6, v6, a6


def build_smooth_curve(theta, values, sample_count=721):
    """Generate a dense curve for smoother plotting."""
    theta_arr = np.asarray(theta, dtype=float)
    values_arr = np.asarray(values, dtype=float)
    theta_dense = np.linspace(theta_arr.min(), theta_arr.max(), sample_count)

    if CubicSpline is not None and len(theta_arr) >= 3:
        spline = CubicSpline(theta_arr, values_arr, bc_type="natural")
        values_dense = spline(theta_dense)
    else:
        values_dense = np.interp(theta_dense, theta_arr, values_arr)

    return theta_dense, values_dense


def plot_single(theta, values, ylabel, title, output_path: Path):
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    theta_dense, values_dense = build_smooth_curve(theta, values)

    # Smoothed curve for visual presentation.
    ax.plot(theta_dense, values_dense, color="navy", linewidth=2.0)

    # Keep original computed points visible so the sampled data is not hidden.
    ax.plot(
        theta,
        values,
        linestyle="none",
        marker="o",
        markersize=4.0,
        markerfacecolor="white",
        markeredgecolor="navy",
        markeredgewidth=1.0,
    )
    ax.set_xlabel("主动件转角 (°)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.7)
    ax.set_xlim(min(theta), max(theta))
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description="Plot point-6 motion parameters versus THETA1 from file01.txt"
    )
    parser.add_argument(
        "-i",
        "--input",
        default="file01.txt",
        help="input text table file (default: file01.txt)",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="plots",
        help="output directory for PNG files (default: plots)",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    output_dir.mkdir(parents=True, exist_ok=True)

    theta, x6, v6, a6 = read_point6_table(input_path)

    plot_single(theta, x6, "位移 (m)", "S6随主动件转角变化曲线", output_dir / "point6_x_theta.png")
    plot_single(theta, v6, "速度 (m/s)", "V6随主动件转角变化曲线", output_dir / "point6_v_theta.png")
    plot_single(theta, a6, "加速度 (m/s^2)", "A6随主动件转角变化曲线", output_dir / "point6_a_theta.png")

    print(f"Input file: {input_path}")
    print(f"Output directory: {output_dir}")
    print(f"Generated: {output_dir / 'point6_x_theta.png'}")
    print(f"Generated: {output_dir / 'point6_v_theta.png'}")
    print(f"Generated: {output_dir / 'point6_a_theta.png'}")


if __name__ == "__main__":
    main()

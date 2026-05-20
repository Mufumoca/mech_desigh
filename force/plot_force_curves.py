from pathlib import Path
import argparse

import matplotlib.pyplot as plt


SCRIPT_DIR = Path(__file__).resolve().parent


# 设置中文字体，避免图标题和坐标轴中文乱码。
plt.rcParams["font.sans-serif"] = [
    "SimHei",
    "Microsoft YaHei",
    "Arial Unicode MS",
    "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False


def read_force_result(input_path):
    """
    读取 11.c 输出的 file02.txt。

    数据行格式为：
    NO  THETA1  FR1  BT1  FR3  BT3  TB  TB1
    """
    theta = []
    fr1 = []
    fr3 = []
    tb = []

    with input_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parts = line.split()

            # 跳过标题行、单位行和空行，只保留真正的数据行。
            if len(parts) != 8:
                continue

            try:
                int(parts[0])
                theta_value = float(parts[1])
                fr1_value = float(parts[2])
                fr3_value = float(parts[4])
                tb_value = float(parts[6])
            except ValueError:
                continue

            theta.append(theta_value)
            fr1.append(fr1_value)
            fr3.append(fr3_value)
            tb.append(tb_value)

    if not theta:
        raise ValueError(f"没有从 {input_path} 读取到有效数据，请先运行 11.c 生成 file02.txt")

    return theta, fr1, fr3, tb


def plot_curve(theta, y, title, ylabel, output_path):
    """绘制单条曲线并保存为图片。"""
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)

    ax.plot(theta, y, color="#1f77b4", linewidth=2.0, marker="o", markersize=3.5)
    ax.set_title(title)
    ax.set_xlabel("曲柄转角 theta1 / (deg)")
    ax.set_ylabel(ylabel)
    ax.set_xlim(min(theta), max(theta))
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.7)

    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def resolve_input_path(input_arg):
    """默认优先读取本脚本所在目录下的 file02.txt。"""
    input_path = Path(input_arg)

    # 如果用户明确给了目录或绝对路径，就尊重用户指定路径。
    if input_path.is_absolute() or input_path.parent != Path("."):
        return input_path

    # 默认情况：脚本在 force 目录，所以优先读取 force/file02.txt。
    script_dir_path = SCRIPT_DIR / input_path
    if script_dir_path.exists():
        return script_dir_path

    # 兼容旧用法：如果当前工作目录下有 file02.txt，也允许读取。
    if input_path.exists():
        return input_path

    return input_path


def main():
    parser = argparse.ArgumentParser(description="绘制 FR1、FR3、TB 随曲柄转角变化曲线")
    parser.add_argument(
        "-i",
        "--input",
        default="file02.txt",
        help="11.c 输出的数据文件，默认读取 force/file02.txt",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default=str(SCRIPT_DIR / "plots_force"),
        help="图片输出文件夹，默认：force/plots_force",
    )
    args = parser.parse_args()

    input_path = resolve_input_path(args.input)
    output_dir = Path(args.output_dir)

    if not input_path.exists():
        raise SystemExit(
            f"找不到数据文件：{input_path}\n"
            "请先运行 11.c 生成 force/file02.txt，或者用 -i 指定结果文件路径。"
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    theta, fr1, fr3, tb = read_force_result(input_path)

    plot_curve(
        theta,
        fr1,
        "固定铰链反力 FR1 随曲柄转角变化曲线",
        "固定铰链反力 FR1 / N",
        output_dir / "FR1_vs_theta.png",
    )

    plot_curve(
        theta,
        fr3,
        "运动副反力 FR3 随曲柄转角变化曲线",
        "运动副反力 FR3 / N",
        output_dir / "FR3_vs_theta.png",
    )

    plot_curve(
        theta,
        tb,
        "平衡力矩 TB 随曲柄转角变化曲线",
        "平衡力矩 TB / (N.m)",
        output_dir / "TB_vs_theta.png",
    )

    print(f"读取数据：{input_path}")
    print(f"图片输出文件夹：{output_dir}")
    print(f"已生成：{output_dir / 'FR1_vs_theta.png'}")
    print(f"已生成：{output_dir / 'FR3_vs_theta.png'}")
    print(f"已生成：{output_dir / 'TB_vs_theta.png'}")


if __name__ == "__main__":
    main()

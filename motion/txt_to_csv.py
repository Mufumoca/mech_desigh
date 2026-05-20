import csv
import sys
from pathlib import Path


def txt_table_to_csv(input_path, output_path):
    """把空格/Tab 分隔的表格文本转换为 CSV 文件。"""
    rows = []

    with open(input_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            # file01.txt 中各列是用多个空格分开的，split() 可自动处理连续空格/Tab。
            rows.append(line.split())

    if not rows:
        raise ValueError("输入文件为空，无法转换。")

    with open(output_path, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerows(rows)


def main():
    input_path = Path(sys.argv[1]) if len(sys.argv) >= 2 else Path("file01.txt")
    output_path = Path(sys.argv[2]) if len(sys.argv) >= 3 else Path("file01.csv")

    if not input_path.exists():
        print(f"找不到输入文件：{input_path}")
        return 1

    txt_table_to_csv(input_path, output_path)
    print(f"已转换：{input_path} -> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

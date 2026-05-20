import argparse
import csv
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent


def is_number(value):
    try:
        float(value.replace("D", "E").replace("d", "e"))
        return True
    except ValueError:
        return False


def is_numeric_row(tokens):
    return bool(tokens) and all(is_number(token) for token in tokens)


def clean_unit(unit):
    return unit.strip().strip("()").replace(".", "")


def clean_header(name):
    return name.strip().replace("/", "_").replace(".", "")


def make_unique(names):
    seen = {}
    result = []

    for name in names:
        count = seen.get(name, 0)
        seen[name] = count + 1
        result.append(name if count == 0 else f"{name}_{count + 1}")

    return result


def read_rows(input_path):
    rows = []

    with input_path.open("r", encoding="utf-8") as file:
        for line in file:
            tokens = line.strip().split()
            if tokens:
                rows.append(tokens)

    return rows


def convert_rows(rows):
    first_data_index = None
    for index, tokens in enumerate(rows):
        if is_numeric_row(tokens):
            first_data_index = index
            break

    if first_data_index is None:
        raise ValueError("No numeric table rows found.")

    column_count = len(rows[first_data_index])
    data_rows = [
        row
        for row in rows[first_data_index:]
        if len(row) == column_count and is_numeric_row(row)
    ]

    header_row = rows[first_data_index - 2]
    unit_row = rows[first_data_index - 1]

    if len(header_row) != column_count:
        raise ValueError("Header column count does not match data column count.")

    headers = []
    if len(unit_row) == column_count - 1:
        headers.append(clean_header(header_row[0]))
        header_units = zip(header_row[1:], unit_row)
    else:
        header_units = zip(header_row, unit_row)

    for name, unit in header_units:
        unit = clean_unit(unit)
        if unit:
            headers.append(f"{clean_header(name)}_{unit}")
        else:
            headers.append(clean_header(name))

    return [make_unique(headers)] + data_rows


def txt_to_csv(input_path, output_path):
    rows = read_rows(input_path)
    csv_rows = convert_rows(rows)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerows(csv_rows)

    return len(csv_rows)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Convert force/file02.txt table data to CSV."
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=SCRIPT_DIR / "file02.txt",
        help="input txt file, default: file02.txt in this directory",
    )
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        help="output csv file, default: input file name with .csv suffix",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    input_path = args.input
    output_path = args.output or input_path.with_suffix(".csv")

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    row_count = txt_to_csv(input_path, output_path)
    print(f"Converted: {input_path} -> {output_path} ({row_count} rows)")


if __name__ == "__main__":
    main()

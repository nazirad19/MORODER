"""Extract the count-analysis columns from a local copy of Supplementary Table 7."""
import argparse
from pathlib import Path
import pandas as pd

TOTAL = "Total FITC+ CTCs (count/ml)"
COLUMNS = [
    "Patient", "Cohort", "Visit", "PPS", "D-Dimer", "INR", "Platelet count",
    TOTAL, "Single FITC+ CTCs (count/ml)", "Total FITC+ CTC clusters (count/ml)",
    "Homotypic FITC+ CTC clusters (count/ml)", "Heterotypic FITC+ CTC clusters (count/ml)",
] + [f"{TOTAL}: {v}" for v in ("SVC", "IVC", "Portal Vein", "Aorta")]


def read_table(path, sheet=None):
    if path.suffix.lower() == ".csv":
        sheets = {"CSV": pd.read_csv(path, header=None, dtype=object, encoding="utf-8-sig")}
    else:
        tables = pd.read_excel(path, sheet_name=sheet, header=None, dtype=object)
        sheets = {sheet: tables} if sheet else tables
    for frame in sheets.values():
        for i, row in frame.head(50).iterrows():
            names = [" ".join(str(x).split()) for x in row]
            if not set(COLUMNS[:3]).issubset(names):
                continue
            absent = [c for c in COLUMNS if names.count(c) != 1]
            if absent:
                raise ValueError(f"Missing or duplicated headings: {absent}")
            visits = frame.iloc[i+1:, [names.index(c) for c in COLUMNS]].copy()
            visits.columns = COLUMNS
            visits = visits.dropna(how="all")
            visits["Cohort"] = visits.Cohort.astype(str).str.strip()
            visits["Visit"] = visits.Visit.astype(str).str.strip()
            post = visits.Visit.str.contains("post", case=False)
            if visits.Patient.isna().any() or visits.duplicated(["Patient", "Visit"]).any():
                raise ValueError("Check patient codes and duplicated visits.")
            pd.to_numeric(visits.loc[~post, "Visit"], errors="raise")
            counts = visits.groupby(["Cohort", post]).size().to_dict()
            if counts != {("Cancer", False): 48, ("Cancer", True): 21,
                          ("Control", False): 9, ("Control", True): 10}:
                raise ValueError(f"Unexpected visit totals. Check the source sheet: {counts}")
            for c in COLUMNS[7:]:
                visits[c] = pd.to_numeric(visits[c], errors="raise")
            return visits
    raise ValueError("No Patient, Cohort and Visit header found. Check the sheet or flatten its headings.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--sheet")
    parser.add_argument("--out", type=Path, default=Path("inputs/newcomer_supp_table7_serial_ctc_counts.csv"))
    args = parser.parse_args()
    result = read_table(args.source, args.sheet)
    result.to_csv(args.out, index=False, mode="x")
    print(f"Wrote {len(result)} visits to {args.out}")


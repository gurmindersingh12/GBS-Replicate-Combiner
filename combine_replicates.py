#!/usr/bin/env python3
import argparse
import re
from collections import Counter
from typing import Dict, List, Tuple

import pandas as pd

REP_REGEX = re.compile(r"^([A-Za-z0-9]+)-(\d+)$")

def find_replicate_groups(columns: List[str]) -> Dict[str, List[str]]:
    groups = {}
    for col in columns:
        m = REP_REGEX.match(col)
        if m:
            base = m.group(1)
            groups.setdefault(base, []).append(col)
    for base in groups:
        groups[base] = sorted(groups[base], key=lambda c: int(REP_REGEX.match(c).group(2)))
    return groups

def combine_first_non_N(values: List[str]) -> str:
    for v in values:
        if pd.notna(v) and str(v) != "N":
            return str(v)
    return "N"

def combine_majority(values: List[str], tie_as_union: bool = False) -> str:
    non_N = [str(v) for v in values if pd.notna(v) and str(v) != "N"]
    if not non_N:
        return "N"
    counts = Counter(non_N)
    most_common = counts.most_common()
    if len(most_common) == 1 or (len(most_common) > 1 and most_common[0][1] > most_common[1][1]):
        return most_common[0][0]
    if tie_as_union:
        union = sorted(set(non_N))
        return "/".join(union)
    return "N"

def combine_consensus(values: List[str]) -> str:
    non_N = [str(v) for v in values if pd.notna(v) and str(v) != "N"]
    if not non_N:
        return "N"
    first = non_N[0]
    return first if all(v == first for v in non_N) else "N"

def combine_group(df: pd.DataFrame, cols: List[str], strategy: str, tie_as_union: bool):
    from collections import Counter
    conflict_rows = []
    combined = []
    for idx, row in df.iterrows():
        vals = [row[c] for c in cols]
        if strategy == "first":
            combined_val = combine_first_non_N(vals)
        elif strategy == "consensus":
            combined_val = combine_consensus(vals)
        elif strategy == "majority":
            combined_val = combine_majority(vals, tie_as_union=tie_as_union)
        else:
            raise ValueError(f"Unknown strategy: {strategy}")
        combined.append(combined_val)
        non_N_unique = sorted({str(v) for v in vals if pd.notna(v) and str(v) != "N"})
        if len(non_N_unique) > 1:
            tie = False
            if strategy == "majority":
                counts = Counter([str(v) for v in vals if pd.notna(v) and str(v) != "N"])
                mc = counts.most_common()
                tie = len(mc) > 1 and mc[0][1] == mc[1][1]
            conflict_rows.append({
                "row_index": idx,
                "marker": row.get("rs#", idx),
                "chrom": row.get("chrom", ""),
                "pos": row.get("pos", ""),
                "replicate_cols": "|".join(cols),
                "values": "|".join(str(v) for v in vals),
                "unique_non_N": "|".join(non_N_unique),
                "combined_value": combined_val,
                "majority_tie": tie
            })
    conflicts_df = pd.DataFrame(conflict_rows)
    return pd.Series(combined, index=df.index), conflicts_df

def combine_all_groups(df: pd.DataFrame, groups: Dict[str, List[str]], strategy: str, tie_as_union: bool):
    combined_df = df.copy()
    all_conflicts = []
    for base, cols in groups.items():
        combined_series, conflicts = combine_group(df, cols, strategy=strategy, tie_as_union=tie_as_union)
        combined_col_name = f"{base}_combined"
        combined_df[combined_col_name] = combined_series
        if not conflicts.empty:
            all_conflicts.append(conflicts)
    if all_conflicts:
        conflicts_df = pd.concat(all_conflicts, ignore_index=True)
    else:
        conflicts_df = pd.DataFrame(columns=[
            "row_index","marker","chrom","pos","replicate_cols",
            "values","unique_non_N","combined_value","majority_tie"
        ])
    return combined_df, conflicts_df

def main():
    ap = argparse.ArgumentParser(description="Combine replicate genotype columns in a HapMap-like matrix.")
    ap.add_argument("--infile", required=True, help="Input CSV file")
    ap.add_argument("--outfile", required=True, help="Output CSV with combined columns")
    ap.add_argument("--conflicts", required=True, help="CSV to write conflicts log")
    ap.add_argument("--strategy", choices=["majority","first","consensus"], default="majority",
                    help="Combining strategy (default: majority)")
    ap.add_argument("--tie-as-union", action="store_true",
                    help="For majority ties, output union like 'C/G' instead of 'N'")
    args = ap.parse_args()

    df = pd.read_csv(args.infile)
    groups = find_replicate_groups(list(df.columns))
    combined_df, conflicts_df = combine_all_groups(df, groups, strategy=args.strategy, tie_as_union=args.tie_as_union)
    combined_df.to_csv(args.outfile, index=False)
    conflicts_df.to_csv(args.conflicts, index=False)

if __name__ == "__main__":
    main()

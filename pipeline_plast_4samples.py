#!/usr/bin/env python3
import os
import pandas as pd


def extract_genus_simple(tax_string):
    if pd.isna(tax_string):
        return None
    s = str(tax_string).strip()
    parts = [p.strip() for p in s.split(";") if p.strip()]
    if not parts:
        return None
    return parts[-1]


def make_B1_sum(base_dir):
    in_path = os.path.join(base_dir, "B1.tsv")
    out_path = os.path.join(base_dir, "B1_sum.tsv")
    df = pd.read_csv(in_path, sep="\t", header=0)
    otu_col = df.columns[0]
    otu_series = df[otu_col]
    data = df.iloc[:, 1:].copy()
    n_samples = data.shape[1]
    block = 4
    if n_samples % block != 0:
        print(f"Uwaga: liczba próbek ({n_samples}) nie jest wielokrotnością {block}. Ostatni blok będzie mniejszy.")
    summed_blocks = {}
    for i in range(0, n_samples, block):
        start_idx = i
        end_idx = min(i + block, n_samples)
        start_sample = start_idx + 1
        end_sample = end_idx
        col_name = f"sum{start_sample}-{end_sample}"
        summed_blocks[col_name] = data.iloc[:, start_idx:end_idx].sum(axis=1)
    out_df = pd.DataFrame(summed_blocks)
    out_df.insert(0, otu_col, otu_series)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"Zapisano: {out_path}")


def make_cum_perc(base_dir):
    in_path = os.path.join(base_dir, "B1_sum.tsv")
    out_path = os.path.join(base_dir, "cum_perc.tsv")
    df = pd.read_csv(in_path, sep="\t", header=0)
    otu_col = df.columns[0]
    otu_series = df[otu_col]
    counts = df.iloc[:, 1:].copy()
    col_sums = counts.sum(axis=0)
    perc = counts.div(col_sums, axis=1) * 100.0
    perc = perc.round(4)
    perc_df = pd.concat([otu_series, perc], axis=1)
    perc_df.columns = df.columns
    perc_df.to_csv(out_path, sep="\t", index=False)
    print(f"Zapisano: {out_path}")


def make_plast(base_dir):
    in_path = os.path.join(base_dir, "cum_perc.tsv")
    out_path = os.path.join(base_dir, "plast.tsv")
    df = pd.read_csv(in_path, sep="\t", header=0)
    tax_col = df.columns[0]
    perc_cols = df.columns[1:]
    plastic_genera = {
        "Bacillus",
        "Pseudomonas",
        "Rhodococcus",
        "Stenotrophomonas",
        "Klebsiella",
        "Flavobacterium",
        "Alcaligenes",
        "Azotobacter",
        "Arthrobacter",
        "Mycobacterium",
        "Gordonia",
    }
    plastic_genera_lower = {g.lower() for g in plastic_genera}
    df["plast_key"] = df[tax_col].apply(extract_genus_simple)
    df["plast_key_norm"] = df["plast_key"].astype(str).str.strip().str.lower()
    df["is_plast"] = df["plast_key_norm"].isin(plastic_genera_lower)
    plast_df = df[df["is_plast"]].copy()
    sums = plast_df[perc_cols].sum(axis=0)
    result = sums.to_frame().T
    result.index = ["plastic_degraders_total_perc"]
    result.to_csv(out_path, sep="\t", index=True)
    print(f"Zapisano: {out_path}")


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    make_B1_sum(base_dir)
    make_cum_perc(base_dir)
    make_plast(base_dir)


if __name__ == "__main__":
    main()

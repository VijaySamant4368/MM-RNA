# geo_series_matrix_to_meta_and_data.py
import re, gzip, os
import pandas as pd

SERIES = "GSE6477_series_matrix.txt"

def open_maybe_gz(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="ignore") if str(path).endswith(".gz") \
           else open(path, "r", encoding="utf-8", errors="ignore")

def stripq(x):
    if isinstance(x, str) and len(x) >= 2 and x[0] == '"' and x[-1] == '"':
        return x[1:-1]
    return x

# ---------- 1) Parse all !Sample_* metadata lines into a tidy table ----------
# We collect every distinct !Sample_* key into columns; values are per-sample.
sample_fields = {}   # key -> list of values in GSM order
order_keys = []      # keep insertion order
gsm_list = []

with open_maybe_gz(SERIES) as f:
    for line in f:
        if not line.startswith("!Sample_"): 
            continue
        parts = [stripq(p) for p in line.rstrip("\n").split("\t")]
        key = parts[0]                  # e.g., !Sample_title
        vals = parts[1:]                # one per sample, same order across keys

        # Capture the canonical GSM order from !Sample_geo_accession
        if key == "!Sample_geo_accession":
            gsm_list = vals

        # Store every !Sample_* vector
        if key not in sample_fields:
            sample_fields[key] = vals
            order_keys.append(key)
        else:
            # Some series repeat keys (e.g., multiple characteristics lines).
            # If lengths match, concatenate with "; " elementwise.
            prev = sample_fields[key]
            if len(prev) == len(vals):
                sample_fields[key] = [f"{a}; {b}" if a and b else (a or b) for a, b in zip(prev, vals)]
            else:
                # If unexpected shape, keep the first occurrence.
                pass

if not gsm_list:
    raise RuntimeError("Couldn't find !Sample_geo_accession in the series matrix.")

# Build tidy metadata (one row per GSM)
meta_cols = {
    "geo_accession": sample_fields.get("!Sample_geo_accession", gsm_list),
    "title":         sample_fields.get("!Sample_title", [""]*len(gsm_list)),
    "source_name":   sample_fields.get("!Sample_source_name_ch1", [""]*len(gsm_list)),
    "organism":      sample_fields.get("!Sample_organism_ch1", [""]*len(gsm_list)),
    "characteristics": sample_fields.get("!Sample_characteristics_ch1", [""]*len(gsm_list)),
}
# Some series have multiple characteristics rows (…ch1, …ch1.1, …ch1.2). Append them if present.
for k in list(sample_fields.keys()):
    if k.startswith("!Sample_characteristics_ch1.") and len(sample_fields[k]) == len(gsm_list):
        meta_cols["characteristics"] = [
            f"{a}; {b}" if a and b else (a or b)
            for a, b in zip(meta_cols["characteristics"], sample_fields[k])
        ]

metadata = pd.DataFrame(meta_cols)
metadata.to_csv("metadata.csv", index=False)
print(f"[meta] {metadata.shape} -> metadata.csv")

# ---------- 2) Read the expression table ----------
# Everything after !series_matrix_table_begin and before !series_matrix_table_end
# is a clean tab-delimited table. Using comment='!' skips all metadata lines.
table = pd.read_csv(SERIES, sep="\t", comment="!", dtype=str)
table.columns = [stripq(c) for c in table.columns]
table = table.applymap(stripq)

# Identify identifier column and GSM columns
colmap = {c.lower(): c for c in table.columns}
id_col = colmap.get("id_ref") or colmap.get("id") or table.columns[0]
gsm_cols = [c for c in table.columns if re.fullmatch(r"GSM\d+", c or "")]

if not gsm_cols:
    # some dumps quote GSM headers oddly; fallback: columns that start with GSM
    gsm_cols = [c for c in table.columns if isinstance(c, str) and c.startswith("GSM")]
if not gsm_cols:
    raise RuntimeError("No GSM columns found in expression table.")

# Optional gene symbol column, if present
gene_symbol_col = None
for name in ("gene symbol","gene.symbol","gene_symbol","genesymbol","symbol","gene"):
    if name in colmap:
        gene_symbol_col = colmap[name]; break

# Keep only id + optional gene symbol + GSMs, coerce numeric
expr = table[[id_col] + ([gene_symbol_col] if gene_symbol_col else []) + gsm_cols].copy()
for c in gsm_cols:
    expr[c] = pd.to_numeric(expr[c], errors="coerce")

# Option A: write as-is (probe-level)
probe_out = expr[[id_col] + gsm_cols].copy()
probe_out = probe_out.rename(columns={id_col: "feature_id"})
probe_out.to_csv("expression_matrix_probe.csv", index=False)
print(f"[data-probe] {probe_out.shape} -> expression_matrix_probe.csv")

# Option B: collapse to Gene Symbol if available (mean across probes per gene)
if gene_symbol_col:
    # Clean multi-mapped symbols like "A /// B"
    def clean_symbol(s):
        if pd.isna(s): return None
        s = str(s).strip().replace(" /// ", "///")
        if "///" in s: s = s.split("///", 1)[0]
        return s.split()[0] if s else None

    expr["Gene"] = expr[gene_symbol_col].map(clean_symbol)
    expr = expr.dropna(subset=["Gene"])
    gene_mat = expr.groupby("Gene", as_index=True)[gsm_cols].mean()
    gene_mat.to_csv("expression_matrix_gene.csv")
    print(f"[data-gene]  {gene_mat.shape} -> expression_matrix_gene.csv")
else:
    print("[data-gene] Gene Symbol column not found; skipped gene-level collapse.")

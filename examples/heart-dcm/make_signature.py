"""Rebuild the signature files from the two public sources (provenance only)."""

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
TABLE = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs44161-022-00028-6/"
    "MediaObjects/44161_2022_28_MOESM4_ESM.xlsx"
)
TABLE_SHA256 = "4dc5a8197a855bd2394423c72b86076518233c510a480c2f98c2681bc9b554b1"
GTF = (
    "https://ftp.ensembl.org/pub/release-84/gtf/homo_sapiens/"
    "Homo_sapiens.GRCh38.84.gtf.gz"
)
CELL = "Fibroblasts"
MAX_PADJ = 0.05
MIN_ABS_LOG2FC = 1.0
UNAVAILABLE = 75  # exit code when a source site is down


def _get(url: str) -> bytes:
    try:
        with urllib.request.urlopen(url, timeout=300) as r:  # noqa: S310 - fixed https
            return r.read()
    except urllib.error.HTTPError as exc:
        if exc.code < 500:
            raise
        print(f"source unavailable (HTTP {exc.code}): {url}", file=sys.stderr)
        raise SystemExit(UNAVAILABLE) from None


def gene_ids(gtf: bytes) -> dict[str, set[str]]:
    """Map each Ensembl 84 gene symbol to its gene IDs."""
    ids: dict[str, set[str]] = defaultdict(set)
    with gzip.open(io.BytesIO(gtf), "rt") as f:
        for line in f:
            if line.startswith("#") or line.split("\t", 3)[2] != "gene":
                continue
            name = re.search(r'gene_name "([^"]+)"', line)
            gene = re.search(r'gene_id "([^"]+)"', line)
            if name and gene:
                ids[name[1]].add(gene[1])
    return ids


def tables(xlsx: bytes) -> dict[str, dict[str, tuple[float, float]]]:
    """Return {cell type: {symbol: (log2 fold change, adjusted p)}}."""
    book = openpyxl.load_workbook(io.BytesIO(xlsx), read_only=True)
    return {
        ws.title: {
            str(g): (float(fc), float(q))
            for g, fc, q in ws.iter_rows(min_row=2, max_col=3, values_only=True)
            if isinstance(fc, (int, float)) and isinstance(q, (int, float))
        }
        for ws in book
    }


def main() -> None:
    """Write signature.tsv, signature-specific.tsv and signature-genes.csv."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    out = parser.parse_args().out
    xlsx = _get(TABLE)
    if hashlib.sha256(xlsx).hexdigest() != TABLE_SHA256:
        raise SystemExit("the supplementary table has changed since this example")
    ids = gene_ids(_get(GTF))
    de = tables(xlsx)
    rows = []
    for symbol, (fc, q) in de[CELL].items():
        if not (q < MAX_PADJ and abs(fc) > MIN_ABS_LOG2FC):
            continue
        found = sorted(ids.get(symbol, ()))
        shared = sorted(
            cell
            for cell, table in de.items()
            if cell != CELL
            and symbol in table
            and table[symbol][1] < MAX_PADJ
            and (table[symbol][0] > 0) == (fc > 0)
        )
        rows.append(
            {
                "gene": found[0] if len(found) == 1 else "",
                "symbol": symbol,
                "direction": "up" if fc > 0 else "down",
                "log2fc": fc,
                "padj": q,
                "also_changed_in": ";".join(shared),
            }
        )
    rows.sort(key=lambda r: (r["gene"] == "", r["gene"], r["symbol"]))
    with (out / "signature-genes.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    used = [r for r in rows if r["gene"]]
    for name, part in (
        ("signature.tsv", used),
        ("signature-specific.tsv", [r for r in used if not r["also_changed_in"]]),
    ):
        lines = ["gene\tdirection", *(f"{r['gene']}\t{r['direction']}" for r in part)]
        (out / name).write_text("\n".join(lines) + "\n")
        up = sum(r["direction"] == "up" for r in part)
        print(f"{name}: {up} up, {len(part) - up} down")
    print("not mapped:", [r["symbol"] for r in rows if not r["gene"]])


if __name__ == "__main__":
    main()

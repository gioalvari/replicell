"""Write the frozen Mathys gene lists with Ensembl IDs (see PROTOCOL.md)."""

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
MATHYS = (
    "https://raw.githubusercontent.com/neurogenomics/reanalysis_Mathys_2019/"
    "3036fa46618ff059957bccda7b4fdbadc1ad653b/data/Mathys_reported_DEGs.csv"
)
HGNC = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
    "hgnc_complete_set.txt"
)


def main() -> None:
    """Map symbols: exact in the target, then unique previous or alias symbols."""
    data = Path(sys.argv[1])
    genes = pd.read_csv(data / "radc" / "Exc.tsv", sep="\t", usecols=["gene"])["gene"]
    hgnc = pd.read_csv(HGNC, sep="\t", dtype=str).dropna(subset=["ensembl_gene_id"])
    hgnc = hgnc[hgnc["ensembl_gene_id"].isin(genes)]
    maps = [hgnc.set_index("symbol")["ensembl_gene_id"]]
    for column in ("prev_symbol", "alias_symbol"):
        old = hgnc[["ensembl_gene_id", column]].dropna()
        old = old.assign(name=old[column].str.split("|")).explode("name")
        maps.append(
            old.drop_duplicates("name", keep=False).set_index("name")["ensembl_gene_id"]
        )
    table = pd.read_csv(MATHYS, encoding="utf-8-sig")
    ids = pd.Series(pd.NA, index=table.index, dtype=object)
    for m in maps:
        ids = ids.fillna(table["gene"].map(m[~m.index.duplicated(keep=False)]))
    table["id"] = ids
    lost = table[table["id"].isna()]
    found = table.dropna(subset=["id"])
    found = found.drop_duplicates(["celltype", "id"], keep=False)
    rows = pd.DataFrame(
        {
            "cell_type": found["celltype"],
            "gene": found["id"],
            "symbol": found["gene"],
            "direction": found["IndModel.FC"].gt(0).map({True: "up", False: "down"}),
            "log2_change": found["IndModel.FC"].round(4),
        }
    ).sort_values(["cell_type", "direction", "gene"])
    rows.to_csv(HERE / "mathys.tsv", sep="\t", index=False)
    print(len(table), "published,", len(rows), "mapped")
    print("not found:", ", ".join(sorted(set(lost["gene"]))))
    print(rows.groupby(["cell_type", "direction"]).size().unstack())


if __name__ == "__main__":
    main()

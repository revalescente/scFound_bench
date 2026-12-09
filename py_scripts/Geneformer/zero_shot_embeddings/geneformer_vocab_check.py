#!/usr/bin/env python3
"""
geneformer_vocab_check.py
=========================

Diagnostica pre-tokenizzazione per Geneformer.

Risponde a tre domande, SENZA modificare i tuoi dati:

  1. Quanti geni (e quanta frazione delle conte totali) cadono fuori dal
     vocabolario del modello?
  2. Quali geni vengono collassati dal gene_mapping_dict, e in che gruppi?
  3. Ci sono duplicati che restano tali (il caso pericoloso: passano silenziosi
     e producono token ripetuti nella stessa cellula)?

Uso
---
    python geneformer_vocab_check.py dati.h5ad
    python geneformer_vocab_check.py dati.h5ad --model-version V1
    python geneformer_vocab_check.py dati.loom --file-format loom
    python geneformer_vocab_check.py dati.h5ad --no-mapping     # simula gene_mapping_file=None
    python geneformer_vocab_check.py dati.h5ad --use-index      # ensembl id nell'indice di var
    python geneformer_vocab_check.py dati.h5ad --outdir report/

Dipendenze: geneformer (per i dizionari), anndata/scanpy, pandas, numpy, scipy.
loompy solo se usi --file-format loom.
"""

from __future__ import annotations

import argparse
import pickle
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


# --------------------------------------------------------------------------
# Dizionari Geneformer
# --------------------------------------------------------------------------

def load_dicts(model_version: str, token_file: str | None, mapping_file: str | None,
               median_file: str | None, no_mapping: bool):
    """Replica esattamente la logica di TranscriptomeTokenizer.__init__."""
    if token_file is None or (mapping_file is None and not no_mapping) or median_file is None:
        try:
            import geneformer as gf
        except ImportError:
            sys.exit("geneformer non installato: passa --token-dict / --mapping-dict / "
                     "--median-dict esplicitamente.")
        if model_version == "V1":
            token_file = token_file or gf.TOKEN_DICTIONARY_FILE_30M
            mapping_file = mapping_file or gf.ENSEMBL_MAPPING_FILE_30M
            median_file = median_file or gf.GENE_MEDIAN_FILE_30M
        else:
            token_file = token_file or gf.TOKEN_DICTIONARY_FILE
            mapping_file = mapping_file or gf.ENSEMBL_MAPPING_FILE
            median_file = median_file or gf.GENE_MEDIAN_FILE

    with open(token_file, "rb") as f:
        token_dict = pickle.load(f)
    with open(median_file, "rb") as f:
        median_dict = pickle.load(f)

    if no_mapping:
        # identico a gene_mapping_file=None nel costruttore
        mapping_dict = {k: k for k in token_dict}
    else:
        with open(mapping_file, "rb") as f:
            mapping_dict = pickle.load(f)

    # il filtro che applica Geneformer: tiene solo le mappature che atterrano
    # su un token valido
    token_keys = set(token_dict.keys())
    mapping_dict = {k: v for k, v in mapping_dict.items() if v in token_keys}

    return token_dict, mapping_dict, median_dict


# --------------------------------------------------------------------------
# Lettura dati
# --------------------------------------------------------------------------

def read_input(path: Path, file_format: str, use_index: bool):
    """Ritorna (ensembl_ids: np.ndarray[str], counts_per_gene: np.ndarray[float],
    n_cells: int, n_counts_presente: bool)."""
    if file_format == "loom":
        import loompy as lp
        with lp.connect(str(path)) as ds:
            if "ensembl_id" not in ds.ra.keys():
                sys.exit("ERRORE: row attribute 'ensembl_id' assente dal file loom.")
            ids = np.asarray(ds.ra["ensembl_id"], dtype=object)
            n_cells = ds.shape[1]
            has_n_counts = "n_counts" in ds.ca.keys()
            counts = np.zeros(ds.shape[0], dtype=np.float64)
            for _, _, view in ds.scan(axis=1, batch_size=512):
                counts += np.asarray(view[:, :]).sum(axis=1)
        return ids, counts, n_cells, has_n_counts

    import anndata as ad
    if file_format == "zarr":
        adata = ad.read_zarr(str(path))
    else:
        adata = ad.read_h5ad(str(path))

    if use_index:
        ids = np.asarray(list(adata.var.index), dtype=object)
    else:
        if "ensembl_id" not in adata.var.columns:
            sys.exit("ERRORE: colonna 'ensembl_id' assente da .var "
                     "(prova --use-index se gli ID stanno nell'indice).")
        ids = np.asarray(adata.var["ensembl_id"].astype(str).values, dtype=object)

    X = adata.X
    counts = np.asarray(X.sum(axis=0)).ravel() if sp.issparse(X) else np.asarray(X).sum(axis=0)
    return ids, counts.astype(np.float64), adata.n_obs, "n_counts" in adata.obs.columns


# --------------------------------------------------------------------------
# Analisi
# --------------------------------------------------------------------------

def analyse(ids, counts, token_dict, mapping_dict, median_dict):
    ids_up = np.array([str(g).upper() for g in ids], dtype=object)
    mapped = np.array([mapping_dict.get(g) for g in ids_up], dtype=object)

    kept = np.array([m is not None for m in mapped])

    df = pd.DataFrame({
        "ensembl_id": ids,
        "ensembl_id_collapsed": mapped,
        "counts": counts,
        "kept": kept,
    })

    # geni che il tokenizer userà davvero: genelist_dict.get(i, False)
    df["in_vocab"] = [m in token_dict if m is not None else False for m in mapped]

    # sanity: ogni ID mappato deve avere una mediana, altrimenti KeyError nel tokenizer
    missing_median = sorted({m for m, k in zip(mapped, df["in_vocab"]) if k and m not in median_dict})

    # gruppi di collasso: piu' righe sorgente -> stesso target
    kept_df = df[df["in_vocab"]]
    group_sizes = Counter(kept_df["ensembl_id_collapsed"])
    collapsed_targets = {t for t, n in group_sizes.items() if n > 1}

    groups = (kept_df[kept_df["ensembl_id_collapsed"].isin(collapsed_targets)]
              .groupby("ensembl_id_collapsed")
              .agg(n_righe_sorgente=("ensembl_id", "size"),
                   ensembl_ids_sorgente=("ensembl_id", lambda s: ";".join(map(str, s))),
                   counts_totali=("counts", "sum"))
              .sort_values("n_righe_sorgente", ascending=False)
              .reset_index())

    # quanti di questi gruppi derivano da un vero rename (ID sorgente diversi)
    # e quanti da righe gia' identiche nel file di partenza
    def _tipo(s):
        parts = s.split(";")
        return "duplicato_identico" if len(set(parts)) == 1 else "rename_ensembl"
    if len(groups):
        groups["tipo"] = groups["ensembl_ids_sorgente"].map(_tipo)
    else:
        groups["tipo"] = pd.Series(dtype=str)

    dropped = (df[~df["in_vocab"]]
               .loc[:, ["ensembl_id", "counts"]]
               .sort_values("counts", ascending=False)
               .reset_index(drop=True))

    return df, groups, dropped, missing_median


def report(df, groups, dropped, missing_median, n_cells, has_n_counts,
           no_mapping, collapse_gene_ids):
    tot_counts = df["counts"].sum()
    kept_counts = df.loc[df["in_vocab"], "counts"].sum()
    n_genes = len(df)
    n_kept = int(df["in_vocab"].sum())

    def pct(x, tot):
        return f"{100.0 * x / tot:5.2f}%" if tot else "  n/a"

    print()
    print("=" * 72)
    print("  GENEFORMER — diagnostica vocabolario e collasso ID")
    print("=" * 72)
    print(f"  Celle                              : {n_cells:,}")
    print(f"  Righe gene nel file                : {n_genes:,}")
    print(f"  ID univoci nel file                : {df['ensembl_id'].nunique():,}")
    print(f"  Colonna/attributo 'n_counts'       : {'presente' if has_n_counts else 'ASSENTE (obbligatoria!)'}")
    print(f"  Modalita' mapping                  : {'IDENTITA (gene_mapping_file=None)' if no_mapping else 'ENSEMBL_MAPPING_FILE'}")
    print()
    print("-" * 72)
    print("  1. COPERTURA DEL VOCABOLARIO")
    print("-" * 72)
    print(f"  Righe che finiscono nel modello    : {n_kept:,} / {n_genes:,}  ({pct(n_kept, n_genes)})")
    print(f"  Righe scartate                     : {n_genes - n_kept:,}")
    print(f"  Conte totali conservate            : {kept_counts:,.0f} / {tot_counts:,.0f}  ({pct(kept_counts, tot_counts)})")
    print()
    print("  >> E' la frazione di conte, non di geni, il numero da guardare.")
    print("     Sotto il ~85-90% di conte conservate, controlla l'annotazione")
    print("     (specie sbagliata? gene symbol invece di Ensembl? versione con suffisso .N?).")

    # diagnosi rapida della causa piu' comune
    sample = df.loc[~df["in_vocab"], "ensembl_id"].astype(str).head(2000)
    if len(sample):
        n_versioned = sample.str.contains(r"^ENS\w*\d+\.\d+$", regex=True).sum()
        n_symbol = (~sample.str.upper().str.startswith("ENS")).sum()
        if n_versioned > 0.5 * len(sample):
            print()
            print("  !! Gli ID scartati hanno il suffisso di versione (ENSG000...12.7).")
            print("     Rimuovilo:  adata.var['ensembl_id'] = adata.var['ensembl_id'].str.split('.').str[0]")
        elif n_symbol > 0.5 * len(sample):
            print()
            print("  !! Gli ID scartati non sembrano Ensembl (gene symbol?).")
            print("     Converti via Ensembl BioMart prima di tokenizzare.")

    print()
    print("-" * 72)
    print("  2. COLLASSO")
    print("-" * 72)
    if len(groups) == 0:
        print("  Nessun gruppo di collasso: la mappatura e' iniettiva.")
        print("  Geneformer prendera' il ramo veloce (solo rinomina, nessuna somma).")
    else:
        n_src = int(groups["n_righe_sorgente"].sum())
        print(f"  Gruppi collassati                  : {len(groups):,}")
        print(f"  Righe coinvolte                    : {n_src:,}  ->  {len(groups):,} geni finali")
        if "tipo" in groups:
            for t, n in groups["tipo"].value_counts().items():
                print(f"    - {t:<22}: {n:,}")
        print(f"  Conte nei gruppi collassati        : {groups['counts_totali'].sum():,.0f}  ({pct(groups['counts_totali'].sum(), tot_counts)})")
        print()
        print("  Primi 10 gruppi per numero di righe sorgente:")
        for _, r in groups.head(10).iterrows():
            src = r["ensembl_ids_sorgente"]
            src = src if len(src) <= 48 else src[:45] + "..."
            print(f"    {r['ensembl_id_collapsed']:<20} <- {r['n_righe_sorgente']:>2} righe  [{src}]")

    print()
    print("-" * 72)
    print("  3. DUPLICATI RESIDUI  (il caso che passa silenzioso)")
    print("-" * 72)
    if collapse_gene_ids and not no_mapping and len(groups):
        print("  collapse_gene_ids=True + mapping reale: i duplicati qui sopra")
        print("  verranno SOMMATI da sum_ensembl_ids(). Nessun duplicato residuo.")
    elif len(groups) == 0:
        print("  Nessun duplicato. Ok.")
    else:
        n_extra = int(groups["n_righe_sorgente"].sum() - len(groups))
        print(f"  !! {len(groups):,} geni compaiono su piu' righe e NON verranno sommati.")
        print(f"     {n_extra:,} righe in eccesso -> token ripetuti nella stessa cellula.")
        print("     Con gene_mapping_file=None il test di iniettivita' e' sempre vero,")
        print("     quindi Geneformer salta il ramo di somma senza avvisare.")
        print("     Aggrega a monte (vedi --emit-fix) prima di tokenizzare.")

    if missing_median:
        print()
        print("-" * 72)
        print("  4. ERRORE BLOCCANTE")
        print("-" * 72)
        print(f"  {len(missing_median)} ID sono nel token dict ma NON nel gene median dict.")
        print("  Il tokenizer sollevera' KeyError. Stai mischiando dizionari V1 e V2?")
        for g in missing_median[:10]:
            print(f"    {g}")

    print()
    print("-" * 72)
    print("  TOP 15 GENI SCARTATI per conte")
    print("-" * 72)
    for _, r in dropped.head(15).iterrows():
        print(f"    {str(r['ensembl_id']):<30} {r['counts']:>14,.0f}  ({pct(r['counts'], tot_counts)})")
    print()


FIX_SNIPPET = '''
# ---------------------------------------------------------------------------
# Aggregazione a monte dei duplicati (da eseguire PRIMA di tokenizzare).
# Usala se il report segnala duplicati residui.
# Poi tokenizza con: TranscriptomeTokenizer(gene_mapping_file=None)
# ---------------------------------------------------------------------------
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp

adata = ad.read_h5ad("INPUT.h5ad")

key = adata.var["ensembl_id"].astype(str).str.upper()
codes, uniques = pd.factorize(key)

# matrice di aggregazione sparsa: righe = geni originali, colonne = geni finali
M = sp.csr_matrix(
    (np.ones(len(codes), dtype=np.float32), (np.arange(len(codes)), codes)),
    shape=(len(codes), len(uniques)),
)
X = (adata.X if sp.issparse(adata.X) else sp.csr_matrix(adata.X)) @ M

var = pd.DataFrame({"ensembl_id": uniques}, index=uniques)
out = ad.AnnData(X=sp.csr_matrix(X), obs=adata.obs.copy(), var=var)
out.obs["n_counts"] = np.asarray(out.X.sum(axis=1)).ravel()
out.write("INPUT.collapsed.h5ad")
'''


def main():
    p = argparse.ArgumentParser(description="Diagnostica vocabolario Geneformer.")
    p.add_argument("input", type=Path)
    p.add_argument("--file-format", choices=["h5ad", "loom", "zarr"], default="h5ad")
    p.add_argument("--model-version", choices=["V1", "V2"], default="V2")
    p.add_argument("--use-index", action="store_true",
                   help="usa l'indice di .var come ensembl_id (equivale a use_h5ad_index=True)")
    p.add_argument("--no-mapping", action="store_true",
                   help="simula gene_mapping_file=None (mappatura identita')")
    p.add_argument("--collapse-gene-ids", dest="collapse", default=True,
                   action=argparse.BooleanOptionalAction)
    p.add_argument("--token-dict"); p.add_argument("--mapping-dict"); p.add_argument("--median-dict")
    p.add_argument("--outdir", type=Path, default=None, help="scrive i CSV di dettaglio qui")
    p.add_argument("--emit-fix", action="store_true",
                   help="stampa lo snippet di aggregazione a monte")
    args = p.parse_args()

    if not args.input.exists():
        sys.exit(f"File non trovato: {args.input}")

    token_dict, mapping_dict, median_dict = load_dicts(
        args.model_version, args.token_dict, args.mapping_dict,
        args.median_dict, args.no_mapping)

    ids, counts, n_cells, has_n_counts = read_input(args.input, args.file_format, args.use_index)
    df, groups, dropped, missing_median = analyse(ids, counts, token_dict, mapping_dict, median_dict)
    report(df, groups, dropped, missing_median, n_cells, has_n_counts,
           args.no_mapping, args.collapse)

    if args.outdir:
        args.outdir.mkdir(parents=True, exist_ok=True)
        df.to_csv(args.outdir / "mapping_per_gene.csv", index=False)
        groups.to_csv(args.outdir / "gruppi_collassati.csv", index=False)
        dropped.to_csv(args.outdir / "geni_scartati.csv", index=False)
        print(f"  CSV scritti in {args.outdir}/\n")

    if args.emit_fix:
        print(FIX_SNIPPET)


if __name__ == "__main__":
    main()

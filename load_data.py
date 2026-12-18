#!/usr/bin/env python3
"""
load_data.py — чтение OneK1K_TensorQTL_top_eQTL_summary.zip (или папки)
и загрузка в MongoDB: genes, variants, eqtl_pairs.

Запуск:
    python load_data.py --zip OneK1K_TensorQTL_top_eQTL_summary.zip
    python load_data.py --dir extracted_data/
"""
import argparse
import io
import os
import re
import zipfile
from collections import defaultdict
from pathlib import Path

import pandas as pd
from pymongo import MongoClient, UpdateOne


# MONGO_URI = "mongodb://localhost:27017/"
MONGO_URI = "mongodb://mongo_user:mongo_password@localhost:27017/?authSource=admin"
DB_NAME = "onek1k"
DATA_EXTENSIONS = ('.tsv', '.tsv.gz', '.txt', '.txt.gz', '.csv', '.csv.gz')


# ---------- парсинг имени файла и variant_id ----------

def extract_cell_type(filename: str) -> str:
    """'B_MEM.sig_cis_qtl_pairs.chr12.tsv' -> 'B_MEM'."""
    base = os.path.basename(filename)
    for ext in DATA_EXTENSIONS:
        if base.endswith(ext):
            base = base[:-len(ext)]
            break
    m = re.match(r'^([^.]+)', base)
    return m.group(1) if m else "UNKNOWN"


def parse_variant_id(vid: str):
    """'12:1008196' -> ('12', 1008196). Поддержка 'chr12:1008196' и '12_1008196'."""
    m = re.match(r'^(?:chr)?([0-9XYM]+)[:_](\d+)', str(vid))
    if not m:
        return None, None
    return m.group(1), int(m.group(2))


def _as_float(x):
    if x is None:
        return None
    try:
        if pd.isna(x):
            return None
        return float(x)
    except (TypeError, ValueError):
        return None


def _as_int(x):
    if x is None:
        return None
    try:
        if pd.isna(x):
            return None
        return int(x)
    except (TypeError, ValueError):
        return None


# ---------- чтение источников ----------

def iter_tsv_from_zip(zip_path):
    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            if (name.endswith(DATA_EXTENSIONS)
                    and not name.startswith('__MACOSX')
                    and not name.endswith('/')):
                data = z.read(name)
                compression = 'gzip' if name.endswith('.gz') else None
                yield name, pd.read_csv(io.BytesIO(data), sep='\t',
                                        compression=compression, low_memory=False)


def iter_tsv_from_dir(d):
    for p in Path(d).rglob('*'):
        if p.is_file() and str(p).endswith(DATA_EXTENSIONS):
            compression = 'gzip' if str(p).endswith('.gz') else None
            yield str(p), pd.read_csv(p, sep='\t',
                                      compression=compression, low_memory=False)


# ---------- валидация пары ----------

def validate_pair(doc):
    if not doc.get("variant_id") or not doc.get("gene_id"):
        return False, "missing variant_id/gene_id"
    if not isinstance(doc.get("associations"), list) or not doc["associations"]:
        return False, "empty associations"
    if len(doc["associations"]) > 14:
        return False, "too many associations (>14)"
    seen = set()
    for a in doc["associations"]:
        if not a.get("cell_type"):
            return False, "missing cell_type"
        if a["cell_type"] in seen:
            return False, f"duplicate cell_type {a['cell_type']}"
        seen.add(a["cell_type"])
        if a.get("beta") is None or a.get("pvalue") is None:
            return False, "null beta/pvalue"
    return True, "ok"


# ---------- main ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--zip', default=None, help='zip-архив с top_eQTL')
    ap.add_argument('--dir', default=None, help='распакованная директория')
    ap.add_argument('--batch-size', type=int, default=1000)
    args = ap.parse_args()

    if not args.zip and not args.dir:
        # автопоиск
        for cand in Path('.').glob('*top_eQTL*summary*.zip'):
            args.zip = str(cand)
            print(f"[i] Автоматически найден архив: {args.zip}")
            break
    if not args.zip and not args.dir:
        raise SystemExit("Укажите --zip или --dir")

    if args.dir:
        reader = iter_tsv_from_dir(args.dir)
        source_desc = args.dir
    else:
        reader = iter_tsv_from_zip(args.zip)
        source_desc = args.zip

    client = MongoClient(MONGO_URI)
    db = client[DB_NAME]

    # аккумуляторы
    pairs = defaultdict(lambda: {"associations": []})
    genes = {}      # gene_id -> chrom
    variants = {}   # variant_id -> (chrom, pos)

    n_files = 0
    n_rows = 0

    print(f"Чтение из: {source_desc}")
    for name, df in reader:
        n_files += 1
        if df.empty:
            print(f"  [{n_files}] {os.path.basename(name)}: пустой файл")
            continue

        cell_type = extract_cell_type(name)
        print(f"  [{n_files}] {os.path.basename(name)}: "
              f"{len(df)} строк, cell_type={cell_type}")

        # required columns
        for col in ("variant_id", "phenotype_id", "slope", "pval_nominal"):
            if col not in df.columns:
                raise ValueError(f"Ожидаемая колонка отсутствует: {col} в {name}")

        for rec in df.to_dict('records'):
            n_rows += 1
            vid = str(rec["variant_id"])
            gene = str(rec["phenotype_id"])
            chrom, pos = parse_variant_id(vid)
            if chrom is None:
                # если формат variant_id неожиданный — пропускаем
                continue

            key = (vid, gene)
            p = pairs[key]
            p["variant_id"] = vid
            p["gene_id"] = gene
            p["chrom"] = chrom
            p["associations"].append({
                "cell_type":    cell_type,
                "beta":         _as_float(rec.get("slope")),
                "slope_se":     _as_float(rec.get("slope_se")),
                "pvalue":       _as_float(rec.get("pval_nominal")),
                "qvalue":       _as_float(rec.get("qval")),
                "tss_distance": _as_int(rec.get("tss_distance")),
            })

            if gene not in genes:
                genes[gene] = chrom
            if vid not in variants:
                variants[vid] = (chrom, pos)

    print(f"\nПрочитано файлов: {n_files}, строк: {n_rows}")
    print(f"Уникальных пар (variant, gene): {len(pairs)}")
    print(f"Уникальных генов: {len(genes)}")
    print(f"Уникальных вариантов: {len(variants)}")

    # ---------- загрузка ----------
    print("\nЗагрузка в MongoDB...")

    # --- genes ---
    gene_ops = [
        UpdateOne(
            {"_id": g},
            {"$set": {"gene_name": g, "chrom": c}},
            upsert=True,
        )
        for g, c in genes.items()
    ]
    if gene_ops:
        res = db.genes.bulk_write(gene_ops, ordered=False)
        print(f"  genes:    upserted={res.upserted_count}  "
              f"modified={res.modified_count}")

    # --- variants ---
    variant_ops = [
        UpdateOne(
            {"_id": vid},
            {"$set": {"chrom": c, "pos": p}},
            upsert=True,
        )
        for vid, (c, p) in variants.items()
    ]
    if variant_ops:
        res = db.variants.bulk_write(variant_ops, ordered=False)
        print(f"  variants: upserted={res.upserted_count}  "
              f"modified={res.modified_count}")

    # --- pairs ---
    pair_ops = []
    invalid = 0
    for (vid, gene), data in pairs.items():
        doc = {
            "_id":          f"{vid}__{gene}",
            "variant_id":   vid,
            "gene_id":      gene,
            "chrom":        data["chrom"],
            "associations": data["associations"],
        }
        ok, reason = validate_pair(doc)
        if not ok:
            invalid += 1
            if invalid <= 5:
                print(f"  [!] невалидный документ {doc['_id']}: {reason}")
            continue
        pair_ops.append(UpdateOne({"_id": doc["_id"]}, {"$set": doc}, upsert=True))

    print(f"  eqtl_pairs: к загрузке {len(pair_ops)}, отброшено {invalid}")

    total_u, total_m = 0, 0
    bs = args.batch_size
    for i in range(0, len(pair_ops), bs):
        res = db.eqtl_pairs.bulk_write(pair_ops[i:i + bs], ordered=False)
        total_u += res.upserted_count
        total_m += res.modified_count
        done = min(i + bs, len(pair_ops))
        print(f"    [{done}/{len(pair_ops)}] "
              f"upserted={res.upserted_count}, modified={res.modified_count}")

    print(f"\nИТОГО eqtl_pairs: upserted={total_u}, modified={total_m}")
    print("\nПроверка (count_documents):")
    print(f"  genes:      {db.genes.count_documents({})}")
    print(f"  variants:   {db.variants.count_documents({})}")
    print(f"  eqtl_pairs: {db.eqtl_pairs.count_documents({})}")


if __name__ == "__main__":
    main()

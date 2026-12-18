#!/usr/bin/env python3
"""
explore_data.py — исследование исходных файлов OneK1K top eQTL.

Использование:
    python explore_data.py --zip OneK1K_TensorQTL_top_eQTL_summary.zip
    python explore_data.py --dir extracted_data/
    python explore_data.py --zip OneK1K_TensorQTL_top_eQTL_summary.zip --output summary.json

Скрипт:
  * читает TSV/TSV.GZ напрямую из zip (без распаковки) или из папки;
  * определяет тип клетки из имени файла или колонки cell_type;
  * считает общее число записей, уникальных генов, вариантов, типов клеток;
  * показывает типы полей, пропуски и примеры записей;
  * пытается вытащить хромосомы из variant_id.
"""
import argparse
import io
import json
import os
import re
import sys
import zipfile
from collections import OrderedDict
from pathlib import Path

import pandas as pd


DATA_EXTENSIONS = ('.tsv', '.tsv.gz', '.txt', '.txt.gz', '.csv', '.csv.gz')


# ---------- поиск файлов ----------
def list_data_files(zip_path=None, extract_dir=None):
    files = []
    if zip_path:
        zp = Path(zip_path)
        if not zp.exists():
            raise FileNotFoundError(f"Zip не найден: {zip_path}")
        with zipfile.ZipFile(zp) as z:
            for name in z.namelist():
                if name.endswith(DATA_EXTENSIONS) and not name.startswith('__MACOSX'):
                    files.append(('zip', str(zp), name))
    if extract_dir:
        for p in Path(extract_dir).rglob('*'):
            if p.is_file() and str(p).endswith(DATA_EXTENSIONS):
                files.append(('dir', None, str(p)))
    return files


# ---------- чтение ----------
def read_table(source, zip_path, name):
    if source == 'zip':
        with zipfile.ZipFile(zip_path) as z:
            data = z.read(name)
        compression = 'gzip' if name.endswith('.gz') else None
        return pd.read_csv(io.BytesIO(data), sep='\t',
                           compression=compression, low_memory=False)
    compression = 'gzip' if name.endswith('.gz') else None
    return pd.read_csv(name, sep='\t', compression=compression, low_memory=False)


# ---------- определение типа клетки ----------
def extract_cell_type(filename, df):
    if 'cell_type' in df.columns:
        vals = df['cell_type'].dropna().unique()
        if len(vals) == 1:
            return str(vals[0])
    base = os.path.basename(filename)
    for ext in DATA_EXTENSIONS:
        if base.endswith(ext):
            base = base[:-len(ext)]
            break
    base = re.sub(r'^(OneK1K[_\-]?)', '', base, flags=re.IGNORECASE)
    base = re.sub(r'[_\-]?top[_\-]?eQTL.*$', '', base, flags=re.IGNORECASE)
    base = re.sub(r'[_\-]?eQTL.*$', '', base, flags=re.IGNORECASE)
    return base or 'UNKNOWN'


# ---------- парсинг variant_id ----------
def parse_variant_id(vid):
    """Поддерживает форматы: chr1_12345_A_G, 1:12345:A:G, 1_12345_A_G, chr1:12345:A:G."""
    if not isinstance(vid, str):
        return None
    parts = re.split(r'[:_]', vid)
    if len(parts) == 4:
        chrom = parts[0].replace('chr', '')
        try:
            pos = int(parts[1])
        except ValueError:
            return None
        return chrom, pos, parts[2], parts[3]
    return None


# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(description="Исследование OneK1K top eQTL")
    ap.add_argument('--zip', dest='zip_path', default=None)
    ap.add_argument('--dir', dest='extract_dir', default=None)
    ap.add_argument('--output', dest='output', default=None,
                    help='Сохранить сводку в JSON')
    args = ap.parse_args()

    # Автопоиск zip, если аргументы не заданы
    if not args.zip_path and not args.extract_dir:
        for cand in Path('.').glob('*top_eQTL*summary*.zip'):
            args.zip_path = str(cand)
            print(f"[i] Автоматически найден архив: {args.zip_path}")
            break
    if not args.zip_path and not args.extract_dir:
        print("Укажите --zip или --dir", file=sys.stderr)
        sys.exit(1)

    files = list_data_files(args.zip_path, args.extract_dir)
    if not files:
        print("Файлы данных не найдены", file=sys.stderr)
        sys.exit(1)

    print(f"Найдено файлов: {len(files)}\n")

    # аккумуляторы
    total_rows = 0
    all_genes = set()
    all_variants = set()
    cell_types = []
    n_files_per_cell = {}
    dtypes_per_column = {}
    missing_per_column = {}
    examples = OrderedDict()
    chroms = set()
    parse_fail_first1000 = 0

    for source, zip_path, name in files:
        try:
            df = read_table(source, zip_path, name)
        except Exception as e:
            print(f"  [!] Не удалось прочитать {name}: {e}")
            continue
        if df.empty:
            print(f"  [i] Пустой файл: {name}")
            continue

        cell_type = extract_cell_type(name, df)
        cell_types.append(cell_type)
        n_files_per_cell[cell_type] = n_files_per_cell.get(cell_type, 0) + 1

        print(f"  - {os.path.basename(name)}: {len(df)} строк, "
              f"{df.shape[1]} колонок, cell_type={cell_type}")

        total_rows += len(df)

        gene_col = next((c for c in ('phenotype_id', 'gene_id', 'gene')
                         if c in df.columns), None)
        var_col = next((c for c in ('variant_id', 'variant', 'snp')
                        if c in df.columns), None)
        if gene_col:
            all_genes.update(df[gene_col].dropna().astype(str).unique())
        if var_col:
            uniq_variants = df[var_col].dropna().astype(str).unique()
            all_variants.update(uniq_variants)
            for v in uniq_variants[:1000]:
                parsed = parse_variant_id(v)
                if parsed:
                    chroms.add(parsed[0])
                else:
                    parse_fail_first1000 += 1

        for col in df.columns:
            dtypes_per_column.setdefault(col, set()).add(str(df[col].dtype))
            missing_per_column[col] = (
                missing_per_column.get(col, 0) + int(df[col].isna().sum())
            )

        if cell_type not in examples:
            examples[cell_type] = df.head(3).to_dict(orient='records')

    # ---------- вывод ----------
    print("\n" + "=" * 72)
    print("СВОДКА")
    print("=" * 72)
    print(f"Всего записей:           {total_rows}")
    print(f"Уникальных генов:        {len(all_genes)}")
    print(f"Уникальных вариантов:    {len(all_variants)}")
    print(f"Типов клеток:            {len(set(cell_types))}")
    print(f"Типы клеток:             {sorted(set(cell_types))}")
    if chroms:
        print(f"Хромосомы (из variant):  "
              f"{sorted(chroms, key=lambda x: (len(x), x))}")
    if parse_fail_first1000:
        print(f"[!] Не удалось разобрать variant_id "
              f"(в первых 1000 каждого файла): {parse_fail_first1000}")

    print("\nКолонки, типы, пропуски:")
    for col in sorted(dtypes_per_column):
        dts = sorted(dtypes_per_column[col])
        miss = missing_per_column.get(col, 0)
        pct = 100.0 * miss / total_rows if total_rows else 0.0
        print(f"  {col:20s} types={dts}  missing={miss} ({pct:.2f}%)")

    print("\nПримеры записей (по 3 на тип клетки):")
    for ct, recs in examples.items():
        print(f"\n  [{ct}]")
        for r in recs:
            print(f"    {r}")

    # ---------- сохранение ----------
    if args.output:
        summary = {
            'total_rows': total_rows,
            'n_unique_genes': len(all_genes),
            'n_unique_variants': len(all_variants),
            'n_cell_types': len(set(cell_types)),
            'cell_types': sorted(set(cell_types)),
            'n_files_per_cell_type': n_files_per_cell,
            'chroms': sorted(chroms, key=lambda x: (len(x), x)),
            'columns': {
                col: {
                    'types': sorted(dts),
                    'missing': missing_per_column.get(col, 0),
                    'missing_pct': (100.0 * missing_per_column.get(col, 0)
                                    / total_rows if total_rows else 0.0),
                } for col, dts in dtypes_per_column.items()
            },
            'examples': {ct: recs for ct, recs in examples.items()},
        }
        with open(args.output, 'w', encoding='utf-8') as f:
            json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
        print(f"\nСводка сохранена: {args.output}")


if __name__ == '__main__':
    main()

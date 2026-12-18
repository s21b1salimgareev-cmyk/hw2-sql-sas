#!/usr/bin/env python3
"""
queries.py — 6 аналитических запросов к БД OneK1K (MongoDB).

Запуск:
    python queries.py

Все запросы используют Aggregation Pipeline и возвращают результат в stdout.
Пороговые значения вынесены в константы — их можно подстроить.
"""
from pymongo import MongoClient


MONGO_URI = "mongodb://mongo_user:mongo_password@localhost:27017/?authSource=admin"
DB_NAME = "onek1k"

# ---------- Критерии значимости ----------
QVAL_EGENE = 0.05     # FDR-порог для eGene (permutation-based)
PVAL_SIG   = 5e-8     # GWAS-порог для eQTL-pair (используется в Q6 как опция)
STRONG_BETA = 0.3     # «сильный эффект» по |beta|


def get_db():
    return MongoClient(MONGO_URI)[DB_NAME]


# ================================================================
# Q1. Найти все eQTL для заданного гена
# ================================================================
def q1_eqtl_for_gene(db, gene_name="PRDM9"):
    """Все ассоциации (вариант × клетка) для гена.

    Формулировка: для гена X вернуть все варианты и по каждой клетке —
    beta, pvalue, qvalue, отсортированные по pvalue.
    """
    print(f"\n{'='*70}")
    print(f"Q1. Все eQTL для гена {gene_name}")
    print('='*70)

    pipeline = [
        {"$match": {"gene_id": gene_name}},
        {"$unwind": "$associations"},
        {"$project": {
            "_id": 0,
            "variant_id": 1,
            "cell_type": "$associations.cell_type",
            "beta": "$associations.beta",
            "pvalue": "$associations.pvalue",
            "qvalue": "$associations.qvalue",
        }},
        {"$sort": {"pvalue": 1}},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    if not results:
        print(f"[!] Ген {gene_name} не найден в БД.")
        top = list(db.eqtl_pairs.aggregate([
            {"$group": {"_id": "$gene_id", "n": {"$sum": 1}}},
            {"$sort": {"n": -1}},
            {"$limit": 5},
        ]))
        print("Топ-5 генов по числу ассоциаций:")
        for r in top:
            print(f"  {r['_id']:15s}  n={r['n']}")
        return []

    print(f"Найдено ассоциаций: {len(results)}\n")
    print(f"{'variant':22s} {'cell_type':12s} {'beta':>8s} "
          f"{'pvalue':>11s} {'qvalue':>11s}")
    for r in results[:15]:
        print(f"{r['variant_id']:22s} {r['cell_type']:12s} "
              f"{r['beta']:+8.3f} {r['pvalue']:11.2e} {r['qvalue']:11.2e}")
    if len(results) > 15:
        print(f"... и ещё {len(results)-15} строк")

    print("\nИнтерпретация: каждый вариант — независимый cis-сигнал,")
    print("регулирующий экспрессию гена в указанном типе клеток.")
    return results


# ================================================================
# Q2. Гены со значимым eQTL в нескольких типах клеток
# ================================================================
def q2_multi_cell_genes(db, min_cells=3, field="qvalue", thresh=QVAL_EGENE, limit=20):
    """Гены, для которых eQTL значим (q < 0.05) минимум в min_cells типах клеток.

    Учитываем, что в разных клетках могут быть разные top-варианты.
    """
    print(f"\n{'='*70}")
    print(f"Q2. Гены с {field} < {thresh} в >= {min_cells} типах клеток")
    print('='*70)

    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {f"associations.{field}": {"$lt": thresh}}},
        {"$group": {
            "_id": "$gene_id",
            "cell_types": {"$addToSet": "$associations.cell_type"},
        }},
        {"$project": {
            "_id": 0,
            "gene_id": "$_id",
            "n_cell_types": {"$size": "$cell_types"},
            "cell_types": 1,
        }},
        {"$match": {"n_cell_types": {"$gte": min_cells}}},
        {"$sort": {"n_cell_types": -1}},
        {"$limit": limit},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    if not results:
        print(f"[!] Ни одного гена с {min_cells}+ типами клеток.")
        print("Попробуйте уменьшить min_cells или увеличить thresh.")
        return []

    print(f"Найдено генов: {len(results)}\n")
    for r in results[:15]:
        cells = ", ".join(sorted(r["cell_types"]))
        print(f"{r['gene_id']:15s} n={r['n_cell_types']:2d}  {cells}")
    print("\nИнтерпретация: гены с широкой eQTL-архитектурой —")
    print("регулируются в нескольких клеточных контекстах (плейотропия/широкий эффект).")
    return results


# ================================================================
# Q3. Типы клеток с наибольшим числом значимых eQTL
# ================================================================
def q3_top_cell_types(db, field="qvalue", thresh=QVAL_EGENE):
    """Количество значимых eQTL-pairs в каждом типе клеток."""
    print(f"\n{'='*70}")
    print(f"Q3. Типы клеток по числу значимых eQTL ({field} < {thresh})")
    print('='*70)

    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {f"associations.{field}": {"$lt": thresh}}},
        {"$group": {
            "_id": "$associations.cell_type",
            "n_eqtls": {"$sum": 1},
        }},
        {"$sort": {"n_eqtls": -1}},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    for r in results:
        print(f"{r['_id']:12s}  {r['n_eqtls']:6d}")
    print("\nИнтерпретация: типы клеток, где eQTL-архитектура наиболее активна —")
    print("кандидаты для более глубокого изучения клеточно-специфичной регуляции.")
    return results


# ================================================================
# Q4. Число eGenes в каждом типе клеток
# ================================================================
def q4_egenes_per_cell_type(db, field="qvalue", thresh=QVAL_EGENE):
    """Число уникальных генов (eGenes) со значимым eQTL по типам клеток."""
    print(f"\n{'='*70}")
    print(f"Q4. Число eGenes в каждом типе клеток ({field} < {thresh})")
    print('='*70)

    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {f"associations.{field}": {"$lt": thresh}}},
        {"$group": {
            "_id": "$associations.cell_type",
            "egenes": {"$addToSet": "$gene_id"},
        }},
        {"$project": {
            "_id": 0,
            "cell_type": "$_id",
            "n_egenes": {"$size": "$egenes"},
        }},
        {"$sort": {"n_egenes": -1}},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    for r in results:
        print(f"{r['cell_type']:12s}  {r['n_egenes']:6d}")
    print("\nИнтерпретация: количество генов, генетически регулируемых")
    print("в данном типе клеток. Сравнение выявляет «eGene-богатые» клетки.")
    return results


# ================================================================
# Q5. Распределение effect size (beta) по типам клеток
# ================================================================
def q5_beta_distribution(db):
    """Сводные статистики beta (среднее, std, min, max, среднее |beta|)."""
    print(f"\n{'='*70}")
    print("Q5. Распределение effect size (beta) по типам клеток")
    print('='*70)

    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.beta": {"$ne": None}}},
        {"$group": {
            "_id": "$associations.cell_type",
            "n": {"$sum": 1},
            "mean_beta": {"$avg": "$associations.beta"},
            "std_beta": {"$stdDevPop": "$associations.beta"},
            "min_beta": {"$min": "$associations.beta"},
            "max_beta": {"$max": "$associations.beta"},
            "mean_abs_beta": {"$avg": {"$abs": "$associations.beta"}},
        }},
        {"$sort": {"mean_abs_beta": -1}},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    print(f"{'cell_type':12s} {'n':>7s} {'mean':>8s} {'std':>7s} "
          f"{'|mean|':>8s} {'min':>8s} {'max':>8s}")
    for r in results:
        print(f"{r['_id']:12s} {r['n']:7d} {r['mean_beta']:+8.3f} "
              f"{r['std_beta']:7.3f} {r['mean_abs_beta']:8.3f} "
              f"{r['min_beta']:+8.3f} {r['max_beta']:+8.3f}")
    print("\nИнтерпретация: среднее |beta| отражает силу эффекта в клетке;")
    print("std — гетерогенность эффектов. Большие |mean| и std указывают")
    print("на более выраженное регуляторное влияние в данном типе клеток.")
    return results


# ================================================================
# Q6. Варианты с разным направлением эффекта между клетками
# ================================================================
def q6_opposite_direction(db, limit=20):
    """Пары (variant, gene) с противоположным знаком beta между типами клеток.

    Примечание: для top-eQTL результатов может быть мало/0 — это ожидаемо.
    """
    print(f"\n{'='*70}")
    print("Q6. Варианты с разным знаком beta между типами клеток")
    print('='*70)

    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.beta": {"$ne": None}}},
        {"$group": {
            "_id": {"v": "$variant_id", "g": "$gene_id"},
            "n_cells": {"$sum": 1},
            "min_beta": {"$min": "$associations.beta"},
            "max_beta": {"$max": "$associations.beta"},
            "cell_types": {"$push": "$associations.cell_type"},
        }},
        {"$match": {"n_cells": {"$gte": 2}}},
        {"$match": {
            "$expr": {"$and": [
                {"$lt": ["$min_beta", 0]},
                {"$gt": ["$max_beta", 0]},
            ]}
        }},
        {"$addFields": {
            "delta_beta": {"$subtract": ["$max_beta", "$min_beta"]},
        }},
        {"$sort": {"delta_beta": -1}},
        {"$limit": limit},
    ]
    results = list(db.eqtl_pairs.aggregate(pipeline))

    if not results:
        print("[!] Пар с противоположным знаком beta не найдено.")
        print("    Это ожидаемо для top-eQTL: у одной пары вариант-ген")
        print("    обычно 1 ассоциация (top-вариант в каждой клетке свой).")
        print("    Для полноценного Q6 нужны raw-eQTL summary statistics.")
        return []

    print(f"Найдено пар: {len(results)}\n")
    for r in results:
        print(f"{r['_id']['v']:22s} {r['_id']['g']:15s} "
              f"n={r['n_cells']}  min={r['min_beta']:+.3f}  max={r['max_beta']:+.3f}  "
              f"cells={r['cell_types']}")
    print("\nИнтерпретация: кандидаты на контекст-зависимую регуляцию —")
    print("один SNP меняет направление эффекта в зависимости от типа клеток.")
    return results


# ================================================================
# main
# ================================================================
def main():
    db = get_db()
    print(f"База: {DB_NAME}")
    print(f"  eqtl_pairs: {db.eqtl_pairs.count_documents({})}")
    print(f"  genes:      {db.genes.count_documents({})}")
    print(f"  variants:   {db.variants.count_documents({})}")

    q1_eqtl_for_gene(db, "PRDM9")
    q2_multi_cell_genes(db, min_cells=3)
    q3_top_cell_types(db)
    q4_egenes_per_cell_type(db)
    q5_beta_distribution(db)
    q6_opposite_direction(db)


if __name__ == "__main__":
    main()

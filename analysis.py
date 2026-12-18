#!/usr/bin/env python3
"""
analysis.py — аналитика по OneK1K, извлечённая напрямую из MongoDB.

Запуск:
    python analysis.py

Сохраняет графики в report/figures/.
"""
import matplotlib
matplotlib.use('Agg')     # non-interactive бэкенд — работает без GUI
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from pathlib import Path
from pymongo import MongoClient


MONGO_URI = "mongodb://mongo_user:mongo_password@localhost:27017/?authSource=admin"
DB_NAME = "onek1k"
QVAL_EGENE = 0.05
FIG_DIR = Path("report/figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)


def get_db():
    return MongoClient(MONGO_URI)[DB_NAME]


# ---------- Рис. 1: число eGenes по типам клеток ----------
def fig1_egenes_per_cell_type(db):
    print("Рис. 1: число eGenes по типам клеток...")
    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.qvalue": {"$lt": QVAL_EGENE}}},
        {"$group": {
            "_id": "$associations.cell_type",
            "egenes": {"$addToSet": "$gene_id"},
        }},
        {"$project": {
            "_id": 0, "cell_type": "$_id",
            "n_egenes": {"$size": "$egenes"},
        }},
        {"$sort": {"n_egenes": -1}},
    ]
    df = pd.DataFrame(list(db.eqtl_pairs.aggregate(pipeline)))

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(df["cell_type"], df["n_egenes"], color="steelblue")
    ax.set_ylabel(f"Число eGenes (q < {QVAL_EGENE})")
    ax.set_xlabel("Тип клеток")
    ax.set_title("Количество eGenes по типам клеток")
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    out = FIG_DIR / "fig1_egenes_per_cell_type.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  сохранено: {out}")
    return df


# ---------- Рис. 2: распределение beta по типам клеток ----------
def fig2_beta_boxplot(db):
    print("Рис. 2: распределение beta по типам клеток...")
    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.beta": {"$ne": None}}},
        {"$project": {
            "_id": 0,
            "cell_type": "$associations.cell_type",
            "beta": "$associations.beta",
        }},
    ]
    df = pd.DataFrame(list(db.eqtl_pairs.aggregate(pipeline)))

    fig, ax = plt.subplots(figsize=(12, 5))
    order = (df.groupby("cell_type")["beta"].mean().abs()
             .sort_values(ascending=False).index.tolist())
    sns.boxplot(data=df, x="cell_type", y="beta", order=order, ax=ax,
                showfliers=False)
    ax.axhline(0, color="red", lw=0.8, ls="--")
    ax.set_title("Распределение effect size (beta) по типам клеток")
    ax.set_xlabel("Тип клеток")
    ax.set_ylabel("beta (slope)")
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    out = FIG_DIR / "fig2_beta_boxplot.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  сохранено: {out}")
    return df


# ---------- Рис. 3: heatmap топ-генов × типы клеток ----------
def fig3_heatmap_top_genes(db, n_genes=15):
    print(f"Рис. 3: heatmap топ-{n_genes} генов × типы клеток...")
    top = list(db.eqtl_pairs.aggregate([
        {"$unwind": "$associations"},
        {"$match": {"associations.qvalue": {"$lt": QVAL_EGENE}}},
        {"$group": {"_id": "$gene_id", "n": {"$sum": 1}}},
        {"$sort": {"n": -1}},
        {"$limit": n_genes},
    ]))
    top_genes = [r["_id"] for r in top]
    if not top_genes:
        print("  [!] Нет значимых генов для heatmap")
        return None

    pipeline = [
        {"$match": {"gene_id": {"$in": top_genes}}},
        {"$unwind": "$associations"},
        {"$match": {"associations.qvalue": {"$lt": QVAL_EGENE}}},
        {"$project": {
            "_id": 0,
            "gene": "$gene_id",
            "cell_type": "$associations.cell_type",
            "beta": "$associations.beta",
        }},
    ]
    df = pd.DataFrame(list(db.eqtl_pairs.aggregate(pipeline)))
    pivot = df.pivot_table(index="gene", columns="cell_type",
                           values="beta", aggfunc="mean")

    fig, ax = plt.subplots(figsize=(12, 8))
    sns.heatmap(pivot, cmap="RdBu_r", center=0, ax=ax,
                cbar_kws={"label": "beta"})
    ax.set_title(f"Heatmap: beta топ-{n_genes} генов по типам клеток")
    ax.set_xlabel("Тип клеток")
    ax.set_ylabel("Ген")
    plt.tight_layout()
    out = FIG_DIR / "fig3_heatmap_top_genes.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  сохранено: {out}")
    return pivot


# ---------- Рис. 4: распределение pvalue ----------
def fig4_pvalue_hist(db):
    print("Рис. 4: распределение pvalue...")
    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.pvalue": {"$ne": None}}},
        {"$project": {
            "_id": 0,
            "logp": {"$multiply": [
                {"$log10": {"$max": ["$associations.pvalue", 1e-300]}},
                -1,
            ]},
        }},
    ]
    df = pd.DataFrame(list(db.eqtl_pairs.aggregate(pipeline)))

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(df["logp"], bins=60, color="steelblue", edgecolor="black")
    ax.axvline(-__import__('math').log10(5e-8), color="red", ls="--",
               label="p = 5e-8")
    ax.set_xlabel("-log10(pvalue)")
    ax.set_ylabel("Число ассоциаций")
    ax.set_title("Распределение -log10(pvalue) всех пар вариант-ген")
    ax.legend()
    plt.tight_layout()
    out = FIG_DIR / "fig4_pvalue_hist.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  сохранено: {out}")
    return df


# ---------- Рис. 5: топ-20 генов по числу ассоциированных вариантов ----------
def fig5_top_genes_by_variants(db, top_n=20):
    print(f"Рис. 5: топ-{top_n} генов по числу вариантов...")
    pipeline = [
        {"$unwind": "$associations"},
        {"$match": {"associations.qvalue": {"$lt": QVAL_EGENE}}},
        {"$group": {
            "_id": "$gene_id",
            "n_pairs": {"$sum": 1},
            "n_variants": {"$addToSet": "$variant_id"},
        }},
        {"$project": {
            "_id": 0, "gene": "$_id",
            "n_pairs": 1,
            "n_variants": {"$size": "$n_variants"},
        }},
        {"$sort": {"n_variants": -1, "n_pairs": -1}},
        {"$limit": top_n},
    ]
    df = pd.DataFrame(list(db.eqtl_pairs.aggregate(pipeline)))

    if df.empty:
        print("  [!] Нет данных")
        return df

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.barh(df["gene"][::-1], df["n_variants"][::-1], color="seagreen")
    ax.set_xlabel("Число уникальных значимых вариантов")
    ax.set_title(f"Топ-{top_n} генов по числу eQTL-вариантов")
    plt.tight_layout()
    out = FIG_DIR / "fig5_top_genes_by_variants.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  сохранено: {out}")
    return df


def main():
    db = get_db()
    print(f"База: {DB_NAME}, eqtl_pairs: {db.eqtl_pairs.count_documents({})}")

    fig1_egenes_per_cell_type(db)
    fig2_beta_boxplot(db)
    fig3_heatmap_top_genes(db, n_genes=15)
    fig4_pvalue_hist(db)
    fig5_top_genes_by_variants(db, top_n=20)

    print(f"\nВсе графики сохранены в {FIG_DIR.resolve()}")


if __name__ == "__main__":
    main()

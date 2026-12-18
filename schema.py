#!/usr/bin/env python3
"""
schema.py — создание коллекций, валидаторов и индексов MongoDB для OneK1K.

Запуск:
    python schema.py
"""
from pymongo import MongoClient, ASCENDING


# MONGO_URI = "mongodb://localhost:27017/"
MONGO_URI = "mongodb://mongo_user:mongo_password@localhost:27017/?authSource=admin"
DB_NAME = "onek1k"


# ---------------- Валидаторы ----------------

GENES_VALIDATOR = {
    "$jsonSchema": {
        "bsonType": "object",
        "required": ["_id", "gene_name", "chrom"],
        "properties": {
            "_id":       {"bsonType": "string"},
            "gene_name": {"bsonType": "string"},
            "chrom":     {"bsonType": "string"},
        },
    }
}

VARIANTS_VALIDATOR = {
    "$jsonSchema": {
        "bsonType": "object",
        "required": ["_id", "chrom", "pos"],
        "properties": {
            "_id":   {"bsonType": "string"},
            "chrom": {"bsonType": "string"},
            "pos":   {"bsonType": ["int", "long"], "minimum": 0},
        },
    }
}

PAIRS_VALIDATOR = {
    "$jsonSchema": {
        "bsonType": "object",
        "required": ["_id", "variant_id", "gene_id", "chrom", "associations"],
        "properties": {
            "_id":        {"bsonType": "string"},
            "variant_id": {"bsonType": "string"},
            "gene_id":    {"bsonType": "string"},
            "chrom":      {"bsonType": "string"},
            "associations": {
                "bsonType": "array",
                "minItems": 1,
                "maxItems": 14,   # 14 типов клеток в OneK1K
                "items": {
                    "bsonType": "object",
                    "required": ["cell_type", "beta", "pvalue"],
                    "properties": {
                        "cell_type":    {"bsonType": "string"},
                        "beta":         {"bsonType": ["double", "null"]},
                        "slope_se":     {"bsonType": ["double", "null"]},
                        "pvalue":       {"bsonType": ["double", "null"]},
                        "qvalue":       {"bsonType": ["double", "null"]},
                        "tss_distance": {"bsonType": ["int", "long", "null"]},
                    },
                },
            },
        },
    }
}


COLLECTIONS = {
    "genes":    GENES_VALIDATOR,
    "variants": VARIANTS_VALIDATOR,
    "eqtl_pairs": PAIRS_VALIDATOR,
}


def ensure_collection(db, name, validator):
    """Создать коллекцию или обновить валидатор, если она уже есть."""
    if name in db.list_collection_names():
        db.command("collMod", name, validator=validator)
        print(f"  [~] {name}: валидатор обновлён")
    else:
        db.create_collection(name, validator=validator)
        print(f"  [+] {name}: коллекция создана")


def create_collections(db):
    print("Коллекции:")
    for name, validator in COLLECTIONS.items():
        ensure_collection(db, name, validator)


def create_indexes(db):
    print("\nИндексы:")
    # 1) Поиск eQTL по гену (Q1, Q2, Q4)
    db.eqtl_pairs.create_index(
        [("gene_id", ASCENDING)],
        name="idx_gene",
    )
    print("  [+] eqtl_pairs.idx_gene (gene_id)")

    # 2) Поиск по варианту (Q6)
    db.eqtl_pairs.create_index(
        [("variant_id", ASCENDING)],
        name="idx_variant",
    )
    print("  [+] eqtl_pairs.idx_variant (variant_id)")

    # 3) Агрегации по типу клетки и порогу pvalue (Q3, Q5)
    db.eqtl_pairs.create_index(
        [("associations.cell_type", ASCENDING),
         ("associations.pvalue", ASCENDING)],
        name="idx_celltype_pvalue",
    )
    print("  [+] eqtl_pairs.idx_celltype_pvalue "
          "(associations.cell_type, associations.pvalue)")

    # 4) Региональные запросы по парам (chrom + gene)
    db.eqtl_pairs.create_index(
        [("chrom", ASCENDING), ("gene_id", ASCENDING)],
        name="idx_chrom_gene",
    )
    print("  [+] eqtl_pairs.idx_chrom_gene (chrom, gene_id)")

    # 5) Региональный поиск вариантов
    db.variants.create_index(
        [("chrom", ASCENDING), ("pos", ASCENDING)],
        name="idx_chrom_pos",
    )
    print("  [+] variants.idx_chrom_pos (chrom, pos)")


def main():
    client = MongoClient(MONGO_URI)
    db = client[DB_NAME]
    print(f"MongoDB: {MONGO_URI}, база: {DB_NAME}\n")
    create_collections(db)
    create_indexes(db)
    print("\nГотово.")


if __name__ == "__main__":
    main()

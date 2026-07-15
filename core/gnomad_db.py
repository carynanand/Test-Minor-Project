"""
gnomad_db.py — Query the local SQLite gnomAD database.

Three relevant tables per gene:
  1. {GENE}_gnomAD        — per-variant population frequency + pathogenicity scores
  2. comprehensive_gene_data — gene-level metadata (ENSG, OMIM, UniProt, synonyms)
  3. cancer_drug_mapping  — drug → cancer type → target gene/pathway

Lookup logic:
  - Gene symbol is uppercased and matched against table name {SYMBOL}_gnomAD.
  - HER2 is stored as ERBB2 in comprehensive_gene_data but HER2_gnomAD for
    the variant table, so we handle that alias explicitly.
  - comprehensive_gene_data is queried by Symbol column (exact, then alias lookup).
  - cancer_drug_mapping is queried by fuzzy match on Target Gene/Pathway.
"""

import sqlite3
import os
import logging
from pathlib import Path

logger = logging.getLogger(__name__)

# Path to the SQLite file — sits at the project root alongside manage.py
DB_PATH = Path(__file__).resolve().parent.parent / "db.sqlite3"

# Alias map: searched gene symbol → table name prefix for _gnomAD table
_TABLE_ALIASES = {
    "ERBB2": "HER2",   # comprehensive_gene_data stores ERBB2; gnomAD table is HER2_gnomAD
    "HER2":  "HER2",
}

# Columns to show in the variant table on the results page (subset of 72 cols)
CORE_COLUMNS = [
    "gnomAD ID",
    "Chromosome",
    "Position",
    "rsIDs",
    "Reference",
    "Alternate",
    "VEP Annotation",
    "HGVS Consequence",
    "Protein Consequence",
    "ClinVar Germline Classification",
    "Allele Frequency",
    "Allele Count",
    "Allele Number",
    "Homozygote Count",
    "cadd",
    "revel_max",
    "spliceai_ds_max",
    "phylop",
    "sift_max",
    "polyphen_max",
    "Source",
    "Filters - exomes",
    "Filters - genomes",
]


def _get_conn():
    if not DB_PATH.exists():
        raise FileNotFoundError(f"db.sqlite3 not found at {DB_PATH}")
    conn = sqlite3.connect(str(DB_PATH))
    conn.row_factory = sqlite3.Row
    return conn


def _gnomad_table_name(gene: str) -> str:
    """Return the gnomAD table name for a given gene symbol."""
    prefix = _TABLE_ALIASES.get(gene.upper(), gene.upper())
    return f"{prefix}_gnomAD"


def fetch_gnomad_variants(gene: str, limit: int = 50) -> dict:
    """
    Query the {GENE}_gnomAD table for variant rows.
    Returns core columns only to keep the results page manageable.
    Ordered by: ClinVar classification first (non-null), then by Allele Frequency desc.
    """
    table = _gnomad_table_name(gene)
    try:
        conn = _get_conn()
        cur = conn.cursor()

        # Check table exists
        cur.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name=?",
            (table,)
        )
        if not cur.fetchone():
            conn.close()
            return {
                "success": True,
                "found": False,
                "gene": gene,
                "table": table,
                "variants": [],
                "total": 0,
                "columns": CORE_COLUMNS,
                "message": f"No gnomAD table found for '{gene}' in local database. Available genes: ATM, BRCA1, BRCA2, CCNB1, CDK1, CHEK1, CHEK2, ERBB2/HER2, FGFR1, FGFR2, PALB2, PTEN, TP53, VEGFA."
            }

        # Total row count
        cur.execute(f'SELECT COUNT(*) FROM "{table}"')
        total = cur.fetchone()[0]

        # Build column select — only CORE_COLUMNS that exist in this table
        cur.execute(f'PRAGMA table_info("{table}")')
        all_cols = [row["name"] for row in cur.fetchall()]
        select_cols = [c for c in CORE_COLUMNS if c in all_cols]
        col_sql = ", ".join(f'"{c}"' for c in select_cols)

        # Fetch rows — ClinVar-classified variants first, then by frequency
        sql = f'''
            SELECT {col_sql}
            FROM "{table}"
            ORDER BY
                CASE WHEN "ClinVar Germline Classification" IS NOT NULL THEN 0 ELSE 1 END ASC,
                "Allele Frequency" DESC
            LIMIT ?
        '''
        cur.execute(sql, (limit,))
        rows = cur.fetchall()
        conn.close()

        variants = []
        for row in rows:
            d = {}
            for col in select_cols:
                val = row[col]
                # Format allele frequency in scientific notation for readability
                if col == "Allele Frequency" and val is not None:
                    try:
                        d[col] = f"{float(val):.2e}"
                    except (ValueError, TypeError):
                        d[col] = val
                else:
                    d[col] = val
            variants.append(d)

        return {
            "success": True,
            "found": True,
            "gene": gene,
            "table": table,
            "variants": variants,
            "total": total,
            "showing": len(variants),
            "columns": select_cols,
        }

    except FileNotFoundError as e:
        logger.error("DB not found: %s", e)
        return {"success": False, "found": False, "error": str(e), "variants": [], "total": 0}
    except Exception as e:
        logger.error("gnomAD DB error for %s: %s", gene, e)
        return {"success": False, "found": False, "error": str(e), "variants": [], "total": 0}


def fetch_gene_metadata(gene: str) -> dict:
    """
    Query comprehensive_gene_data for gene-level metadata.
    Matches on Symbol column (case-insensitive).
    Also handles ERBB2/HER2 alias.
    """
    lookup_symbols = [gene.upper()]
    # Add reverse alias: if user searched HER2, also try ERBB2
    if gene.upper() == "HER2":
        lookup_symbols.append("ERBB2")
    elif gene.upper() == "ERBB2":
        lookup_symbols.append("HER2")

    try:
        conn = _get_conn()
        cur = conn.cursor()
        placeholders = ",".join("?" for _ in lookup_symbols)
        cur.execute(
            f'SELECT * FROM comprehensive_gene_data WHERE UPPER(Symbol) IN ({placeholders})',
            lookup_symbols
        )
        row = cur.fetchone()
        conn.close()

        if not row:
            return {"found": False}

        return {
            "found": True,
            "symbol": row["Symbol"],
            "gene_name": row["Gene Name"],
            "gene_id": row["Gene ID"],
            "organism": row["Organism"],
            "gene_type": row["Gene Type"],
            "synonyms": row["Synonyms"],
            "ensembl": row["Ensembl"],
            "hgnc": row["HGNC"],
            "omim": row["OMIM"],
            "uniprot": row["UniProt"],
        }

    except Exception as e:
        logger.error("Gene metadata error for %s: %s", gene, e)
        return {"found": False, "error": str(e)}


def fetch_drug_mappings(gene: str) -> dict:
    """
    Query cancer_drug_mapping for drugs targeting this gene or its pathway.
    Matches on Target Gene/Pathway column with several fuzzy strategies:
      1. Exact symbol match
      2. Symbol appears as substring of target
      3. Known aliases (ERBB2/HER2, VEGFA/VEGF)
    """
    # Build a set of search terms
    symbol = gene.upper()
    search_terms = {symbol}

    # Gene-specific aliases for the cancer_drug_mapping target column
    alias_map = {
        "ERBB2": {"ERBB2", "HER2"},
        "HER2":  {"ERBB2", "HER2"},
        "VEGFA": {"VEGFA", "VEGF", "VEGFR"},
        "BRCA1": {"BRCA1", "BRCA1/BRCA2", "BRCA/PARP"},
        "BRCA2": {"BRCA2", "BRCA1/BRCA2", "BRCA/PARP"},
        "FGFR1": {"FGFR1", "FGFR"},
        "FGFR2": {"FGFR2", "FGFR"},
    }
    search_terms.update(alias_map.get(symbol, set()))

    try:
        conn = _get_conn()
        cur = conn.cursor()
        cur.execute('SELECT Drug, "Cancer Type", "Target Gene/Pathway" FROM cancer_drug_mapping')
        all_rows = cur.fetchall()
        conn.close()

        drugs = []
        seen = set()
        for row in all_rows:
            target = (row["Target Gene/Pathway"] or "").upper()
            matched = any(term in target for term in search_terms)
            if matched:
                key = row["Drug"]
                if key not in seen:
                    seen.add(key)
                    drugs.append({
                        "drug": row["Drug"],
                        "cancer_type": row["Cancer Type"],
                        "target": row["Target Gene/Pathway"],
                    })

        return {"found": bool(drugs), "drugs": drugs, "count": len(drugs)}

    except Exception as e:
        logger.error("Drug mapping error for %s: %s", gene, e)
        return {"found": False, "drugs": [], "count": 0, "error": str(e)}

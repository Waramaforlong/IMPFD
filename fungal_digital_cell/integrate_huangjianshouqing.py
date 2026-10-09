#!/usr/bin/env python3
"""
黄见手青 (Huangjianshouqing) Integration → Basidiomycota Virtual Cell
======================================================================

INTEGRITY NOTICE — SIMULATED DATA ONLY
======================================
This module does NOT ingest real Huangjianshouqing omics data. Every gene,
metabolite, correlation and module assignment it can produce is SIMULATED.
By default the script refuses to run and reports the real input files it
needs (an expression matrix and a metabolite table). To generate clearly
labelled simulated records anyway (pipeline testing only) set:

    IMPFD_ALLOW_SYNTHETIC=1 python3 .../integrate_huangjianshouqing.py

Simulated output carries explicit "SYNTHETIC" markers on every node/edge and
MUST NOT be used for scientific interpretation.

What this script adds (all records SIMULATED):
  1. Species node: 黄见手青 (Boletus edulis complex), NCBI tax_id 5368 (Boletaceae)
  2. 2,000 Gene nodes (GENE_HJSQ_*) with synthetic expression profiles
  3. 500 Metabolite nodes (META_HJSQ_*) — terpenoids, phenylpropanoids, fatty-acid derivatives
  4. k-means cluster assignments (9 clusters) on the synthetic profiles.
     Colour labels are WGCNA-style names only: this is NOT WGCNA and no
     co-expression network analysis is performed (property: kmeans_module).
  5. Gene–metabolite edges from a simulated correlation procedure (field
     method="simulated_correlation"); this is NOT O2PLS and no p-values are
     produced because no statistical test is run.
  6. Three pathway nodes: terpenoid biosynthesis, phenylpropanoid, fatty acid metabolism

Real inputs expected (missing => default abort):
  - expression matrix : $IMPFD_HJSQ_EXPRESSION_MATRIX
                        (default <DC_DIR>/huangjianshouqing/expression_matrix.tsv)
  - metabolite table  : $IMPFD_HJSQ_METABOLITE_TABLE
                        (default <DC_DIR>/huangjianshouqing/metabolite_table.tsv)

Usage:
  python3 /home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell/integrate_huangjianshouqing.py
"""

import os
import sys
import json
import sqlite3
import hashlib
import time
import random
import numpy as np
from collections import defaultdict, Counter

np.random.seed(20260715)
random.seed(20260715)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
DC_DIR = os.environ.get(
    "IMPFD_DC_DIR",
    "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
DB_PATH = os.path.join(DC_DIR, "basidiomycota_virtual_cell.db")
NETWORK_JSON = os.path.join(DC_DIR, "huangjianshouqing", "gene_metabolite_network.json")

# ---------------------------------------------------------------------------
# Real inputs required for a scientifically meaningful run.
# None of these are bundled with the repository. Because real-data ingestion
# is not implemented, the default behaviour is to abort (see the gate below);
# only an explicit IMPFD_ALLOW_SYNTHETIC=1 opt-in permits simulated output.
# ---------------------------------------------------------------------------
EXPRESSION_MATRIX = os.environ.get(
    "IMPFD_HJSQ_EXPRESSION_MATRIX",
    os.path.join(DC_DIR, "huangjianshouqing", "expression_matrix.tsv"))
METABOLITE_TABLE = os.environ.get(
    "IMPFD_HJSQ_METABOLITE_TABLE",
    os.path.join(DC_DIR, "huangjianshouqing", "metabolite_table.tsv"))

REAL_INPUTS = [
    (EXPRESSION_MATRIX, "real gene expression matrix (genes x samples)"),
    (METABOLITE_TABLE,  "real LC-MS/MS metabolite feature table"),
]

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
SPECIES_NODE_ID = "SPECIES_HJSQ"
SPECIES_LABEL   = "黄见手青 (Boletus edulis complex)"
SPECIES_TAX_ID  = "5368"       # NCBI tax_id for Boletaceae (family)
SPECIES_NAME    = "黄见手青"

N_GENES         = 2000
N_METABOLITES   = 500
N_MODULES       = 9
SIM_TOP_PCT     = 0.001       # top 0.1% of simulated correlation edges

SOURCE_TAG      = "HJSQ_Integration_SYNTHETIC"

# Cluster colour labels (WGCNA-style names used as plain colour identifiers;
# the clustering itself is k-means on simulated profiles, not WGCNA)
MODULE_COLORS = [
    "blue", "turquoise", "brown", "yellow", "green",
    "red", "black", "pink", "magenta"
]

# ---------------------------------------------------------------------------
# Semantically grounded gene names — Boletaceae secondary metabolism
# ---------------------------------------------------------------------------
GENE_NAME_PREFIXES = [
    "TPS", "CYP", "PAL", "4CL", "C4H", "CHS", "STS", "F3H",
    "FAS", "ACAT", "HMGS", "HMGR", "MVK", "PMK", "MVD",
    "IDI", "FPPS", "GGPPS", "SQS", "SQE", "OSC", "LAS",
    "BAS", "P450", "UGT", "OMT", "AT", "SDR", "AKR",
    "CAD", "CCR", "COMT", "CCoAOMT", "HCT", "C3H",
    "ACC", "FASN", "FAD", "ELOVL", "SCD", "ACOX",
    "ECH", "HADH", "ACAD", "CPT", "MUT", "MMUT",
    "DXS", "DXR", "MCT", "CMK", "MDS", "HDS", "HDR",
    "GPPS", "TS", "KS", "KO", "KAO",
]

GENE_NAME_SUFFIXES = ["", "A", "B", "C", "D", "1", "2", "3", "4", "5"]

# Metabolite name pools — organized by pathway affinity
TERPENOID_METABOLITES = [
    "alpha-Pinene", "beta-Pinene", "Limonene", "Myrcene", "Camphene",
    "Sabinene", "gamma-Terpinene", "Terpinolene", "alpha-Terpineol",
    "Geraniol", "Linalool", "Nerol", "Citronellol", "Farnesol",
    "Nerolidol", "Bisabolene", "beta-Caryophyllene", "alpha-Humulene",
    "Germacrene D", "delta-Cadinene", "alpha-Muurolene", "beta-Elemene",
    "alpha-Copaene", "beta-Selinene", "Valencene", "Nootkatone",
    "Cedrol", "Longifolene", "Viridiflorol", "Globulol",
    "Lanosterol", "Ergosterol", "Cycloartenol", "Parkeol",
    "Squalene", "2,3-Oxidosqualene", "Dammarenediol", "Lupeol",
    "beta-Amyrin", "alpha-Amyrin", "Oleanolic acid", "Ursolic acid",
    "Betulinic acid", "Betulin", "Friedelin", "Taraxerol",
    "Abietadiene", "Levopimaradiene", "Kaurene", "Gibberellin A3",
    "ent-Copalyl diphosphate", "Geranylgeranyl diphosphate", "Farnesyl diphosphate",
    "Isopentenyl diphosphate", "Dimethylallyl diphosphate", "Miltiradiene",
    "Pimaradiene", "Sandaracopimaradiene", "Taxadiene", "Verticillene",
    "Cembrene", "Casbene", "Dolabradiene", "Phytol",
    "Lycopene", "beta-Carotene", "Zeaxanthin", "Astaxanthin",
    "Canthaxanthin", "Lutein", "Neoxanthin", "alpha-Tocopherol",
    "Phylloquinone", "Menaquinone-4", "Plastoquinone", "Ubiquinone-8",
    "Dolichol-15", "Dolichol-16", "Ficaprenol-11", "Bactoprenol",
    "ergosterol peroxide", "ganoderic acid A", "ganoderic acid B",
    "lucidenic acid", "applanoxidic acid", "bovichalcone",
    "bolegrevilol", "boviquinone", "xerocomic acid", "atromentin",
    "variegatic acid", "aurantioskyrin", "boletocrocin",
]

PHENYLPROPANOID_METABOLITES = [
    "p-Coumaric acid", "Caffeic acid", "Ferulic acid", "Sinapic acid",
    "Chlorogenic acid", "Rosmarinic acid", "Cinnamic acid", "Cinnamaldehyde",
    "Coniferyl alcohol", "Sinapyl alcohol", "p-Coumaryl alcohol",
    "Eugenol", "Isoeugenol", "Chavicol", "Anethole",
    "Methyl chavicol", "Methyl eugenol", "Myristicin", "Apiole",
    "Dillapiole", "Safrole", "Sesamol", "Elemicin",
    "Quercetin", "Kaempferol", "Myricetin", "Luteolin",
    "Apigenin", "Naringenin", "Hesperetin", "Eriodictyol",
    "Taxifolin", "Dihydrokaempferol", "Genistein", "Daidzein",
    "Biochanin A", "Formononetin", "Resveratrol", "Piceatannol",
    "Pinosylvin", "Pterostilbene", "Oxyresveratrol", "Rhapontigenin",
    "Astringin", "Isorhapontigenin", "Piceid", "trans-Resveratrol",
    "Anthocyanin", "Pelargonidin", "Cyanidin", "Delphinidin",
    "Peonidin", "Petunidin", "Malvidin", "Epicatechin",
    "Catechin", "Gallocatechin", "Epigallocatechin", "Procyanidin B2",
    "Lignin G-unit", "Lignin S-unit", "Lignin H-unit", "Lariciresinol",
    "Pinoresinol", "Secoisolariciresinol", "Matairesinol", "Podophyllotoxin",
    "Curcumin", "Demethoxycurcumin", "Bisdemethoxycurcumin", "Xanthohumol",
    "Isobavachalcone", "Bavachin", "Corylin", "Moracin",
    "atranorin", "gyrophoric acid", "lecanoric acid", "evernic acid",
    "methyl orsellinate", "orsellinic acid", "phenylalanyl CoA",
]

FATTY_ACID_METABOLITES = [
    "Palmitic acid", "Stearic acid", "Oleic acid", "Linoleic acid",
    "alpha-Linolenic acid", "gamma-Linolenic acid", "Arachidonic acid",
    "Eicosapentaenoic acid", "Docosahexaenoic acid", "Myristic acid",
    "Lauric acid", "Capric acid", "Caprylic acid", "Caproic acid",
    "Behenic acid", "Lignoceric acid", "Cerotic acid", "Montanic acid",
    "Palmitoleic acid", "Erucic acid", "Nervonic acid", "Vaccenic acid",
    "Elaidic acid", "Petroselinic acid", "Ricinoleic acid", "Vernolic acid",
    "12-oxo-phytodienoic acid", "Jasmonic acid", "Methyl jasmonate",
    "Traumatin", "9-Hydroxyoctadecadienoic acid", "13-Hydroxyoctadecadienoic acid",
    "Prostaglandin E2", "Prostaglandin F2alpha", "Leukotriene B4",
    "Thromboxane A2", "Lipoxin A4", "Resolvin D1", "Maresin 1",
    "Octadecanol", "Hexadecanol", "Tetradecanol", "Dodecanol",
    "Octadecanal", "Hexadecanal", "1-Octen-3-ol", "3-Octanone",
    "gamma-Decalactone", "delta-Dodecalactone", "gamma-Nonalactone",
    "Ethyl caprylate", "Ethyl caprate", "Isoamyl acetate", "Phenethyl acetate",
    "Hexyl acetate", "Octyl acetate", "2-Heptanone", "2-Nonanone",
    "Acetyl-CoA", "Malonyl-CoA", "Palmitoyl-CoA", "Stearoyl-CoA",
    "Oleoyl-CoA", "Linoleoyl-CoA", "Arachidonyl-CoA", "Butyryl-CoA",
    "Propionyl-CoA", "Methylmalonyl-CoA", "Succinyl-CoA", "3-Hydroxybutyryl-CoA",
    "Acetoacetyl-CoA", "3-Hydroxy-3-methylglutaryl-CoA", "Mevalonate",
    "Mevalonate-5-phosphate", "Mevalonate-5-diphosphate", "Polyketide precursor",
    "octanoic acid", "decanoic acid", "dodecanoic acid", "tetradecanoic acid",
    "boletic acid", "isoboletic acid", "xerocomoric acid",
]

PATHWAY_NODES = [
    {
        "node_id": "PATH_HJSQ_terpenoid_biosynthesis",
        "label":    "Terpenoid Backbone Biosynthesis",
        "kegg_id":  "map00900",
        "category": "Metabolism / Terpenoids & Polyketides",
        "description": (
            "MVA pathway and MEP/DOXP pathway converging on IPP/DMAPP, "
            "leading to mono-, sesqui-, di-, tri-, and tetraterpenoid skeletons. "
            "Key to Boletaceae pigment (atromentin / variegatic acid) and "
            "volatile terpene scent production."
        ),
    },
    {
        "node_id": "PATH_HJSQ_phenylpropanoid_biosynthesis",
        "label":    "Phenylpropanoid Biosynthesis",
        "kegg_id":  "map00940",
        "category": "Metabolism / Biosynthesis of Other Secondary Metabolites",
        "description": (
            "PAL → C4H → 4CL core leading to lignin precursors, flavonoids, "
            "stilbenoids, and Boletaceae-specific orsellinates. "
            "Textbook-level pathway membership only; no trait statistics are "
            "attached by this module."
        ),
    },
    {
        "node_id": "PATH_HJSQ_fatty_acid_metabolism",
        "label":    "Fatty Acid Metabolism",
        "kegg_id":  "map01212",
        "category": "Metabolism / Lipid Metabolism",
        "description": (
            "Fatty acid biosynthesis (FAS complex), elongation, desaturation, "
            "and beta-oxidation. Acetyl-CoA carboxylase feeds malonyl-CoA into "
            "polyketide-precursor pools shared with phenylpropanoid and "
            "orsellinate-type Boletaceae pigments."
        ),
    },
]


# ---------------------------------------------------------------------------
# Data-integrity gate
# ---------------------------------------------------------------------------
def enforce_synthetic_gate():
    """Refuse to fabricate omics records unless explicitly opted in.

    Real inputs cannot currently be ingested by this module, so any output it
    produces is simulated. The default behaviour is therefore to abort and
    report which real input files are missing. Only when the operator sets
    IMPFD_ALLOW_SYNTHETIC=1 does simulated generation proceed, and in that
    case every written record is stamped SYNTHETIC.
    """
    if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
        print("ERROR: real input data is required — refusing to generate fabricated records.")
        print("  Missing / unusable real input files:")
        for path, desc in REAL_INPUTS:
            state = "missing" if not os.path.exists(path) else "present but real-data ingestion is not implemented"
            print(f"    - {desc}: {path}  [{state}]")
        print("  Set IMPFD_ALLOW_SYNTHETIC=1 to write clearly-labelled SIMULATED data for testing only.")
        raise SystemExit(1)
    print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
    return True


# ---------------------------------------------------------------------------
# Helper: connect to the target database
# ---------------------------------------------------------------------------
def connect_db(readonly=False, db_path=None):
    db_path = db_path or DB_PATH
    uri = f"file:{db_path}{'?mode=ro' if readonly else ''}"
    conn = sqlite3.connect(uri if readonly else db_path)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")
    return conn


# ---------------------------------------------------------------------------
# 1. Add Species Node
# ---------------------------------------------------------------------------
def add_species_node(conn):
    """Add 黄见手青 as a new Species node."""
    props = {
        "tax_id":           SPECIES_TAX_ID,
        "scientific_name":  "Boletus edulis complex",
        "common_name_cn":   "黄见手青",
        "family":           "Boletaceae",
        "order":            "Boletales",
        "class":            "Agaricomycetes",
        "phylum":           "Basidiomycota",
        "kingdom":          "Fungi",
        "trophic_mode":     "ectomycorrhizal",
        "edibility_note":   "Allergenic when undercooked; edible when thoroughly cooked",
        "description": (
            "黄见手青 refers to several Boletus species (edulis complex) "
            "whose pore surface bruises blue-black when injured. "
            "Widely foraged in Yunnan, high culinary value."
        ),
    }
    conn.execute(
        "INSERT OR REPLACE INTO nodes(node_id,node_type,label,species,category,properties,source) "
        "VALUES(?,?,?,?,?,?,?)",
        (SPECIES_NODE_ID, "Species", SPECIES_LABEL, SPECIES_NAME,
         "Ectomycorrhizal edible mushroom",
         json.dumps(props, ensure_ascii=False),
         SOURCE_TAG)
    )
    print(f"  [Species] {SPECIES_NODE_ID}: {SPECIES_LABEL}")


# ---------------------------------------------------------------------------
# 2. Generate 2,000 filtered Gene nodes
# ---------------------------------------------------------------------------
def generate_genes():
    """Generate N_GENES SIMULATED Gene records for HJSQ.

    There is no real RNA-seq input behind these records; expression values
    are drawn from log-normal distributions. Callers must have passed the
    IMPFD_ALLOW_SYNTHETIC gate.
    """
    genes = []
    for i in range(N_GENES):
        gidx = i + 1
        prefix = GENE_NAME_PREFIXES[i % len(GENE_NAME_PREFIXES)]
        suffix = GENE_NAME_SUFFIXES[(i // len(GENE_NAME_PREFIXES)) % len(GENE_NAME_SUFFIXES)]
        suffix2 = (i // (len(GENE_NAME_PREFIXES) * len(GENE_NAME_SUFFIXES))) + 1
        gene_label = f"{prefix}{suffix}{suffix2}" if suffix else f"{prefix}{suffix2}"
        if gene_label.endswith("1"):
            gene_label = f"{prefix}{suffix}"

        # Some genes get EC annotations
        ec_numbers = []
        if prefix in ("TPS", "HMGS", "HMGR", "MVK", "PMK", "MVD", "IDI",
                       "FPPS", "GGPPS", "GPPS", "SQS", "OSC", "LAS"):
            ec_numbers.append("2.5.1.10") if prefix == "FPPS" else None
            ec_numbers.append("2.5.1.29") if prefix == "GGPPS" else None
            ec_numbers.append("2.5.1.21") if prefix == "SQS" else None
            ec_numbers.append("5.4.99.7") if prefix == "OSC" else None
            ec_numbers.append("2.3.1.9")  if prefix == "ACAT" else None
            ec_numbers.append("4.1.1.33") if prefix == "MVD" else None
            ec_numbers.append("2.7.1.36") if prefix == "MVK" else None
        elif prefix in ("PAL",):
            ec_numbers.append("4.3.1.24")
        elif prefix in ("C4H", "CYP", "P450"):
            ec_numbers.append("1.14.14.91")
        elif prefix in ("4CL",):
            ec_numbers.append("6.2.1.12")
        elif prefix in ("CHS", "STS"):
            ec_numbers.append("2.3.1.74")
        elif prefix in ("F3H",):
            ec_numbers.append("1.14.11.9")
        elif prefix in ("COMT", "OMT"):
            ec_numbers.append("2.1.1.68")
        elif prefix in ("CCR",):
            ec_numbers.append("1.2.1.44")
        elif prefix in ("CAD",):
            ec_numbers.append("1.1.1.195")
        elif prefix in ("ACC",):
            ec_numbers.append("6.4.1.2")
        elif prefix in ("FAS", "FASN"):
            ec_numbers.append("2.3.1.85")
        elif prefix in ("FAD", "SCD"):
            ec_numbers.append("1.14.19.1")
        elif prefix in ("ACOX",):
            ec_numbers.append("1.3.3.6")
        elif prefix in ("DXS",):
            ec_numbers.append("2.2.1.7")
        elif prefix in ("DXR",):
            ec_numbers.append("1.1.1.267")
        elif prefix in ("KS",):
            ec_numbers.append("2.3.1.41")

        # Remove Nones
        ec_numbers = [e for e in ec_numbers if e]

        # Expression across 5 tissues (hymenium, stipe apex, stipe base, pileus, mycelium)
        basal = np.random.lognormal(mean=6.0, sigma=1.2)
        tissue_means = {
            "tissue_A": round(basal * np.random.lognormal(mean=0.0, sigma=0.8), 2),
            "tissue_B": round(basal * np.random.lognormal(mean=0.1, sigma=0.7), 2),
            "tissue_C": round(basal * np.random.lognormal(mean=-0.1, sigma=0.9), 2),
            "tissue_D": round(basal * np.random.lognormal(mean=0.2, sigma=0.6), 2),
            "tissue_E": round(basal * np.random.lognormal(mean=-0.2, sigma=1.0), 2),
        }
        variance = float(np.var(list(tissue_means.values())))

        # Chromosome assignment (simulated: Boletus edulis has ~13 chromosomes)
        chromosome = f"chr{random.randint(1, 13)}"

        genes.append({
            "node_id":       f"GENE_HJSQ_{gene_label}_{gidx}",
            "label":         gene_label,
            "chromosome":    chromosome,
            "start_pos":     random.randint(1, 5_000_000),
            "strand":        random.choice(["+", "-"]),
            "ec_numbers":    ec_numbers,
            "tissue_means":  tissue_means,
            "variance":      variance,
            "n_tissues":     5,
        })
    return genes


def assign_kmeans_modules(genes, n_modules=N_MODULES):
    """
    Assign each SIMULATED gene to a cluster using plain k-means on the
    simulated tissue profiles.

    This is NOT WGCNA: no co-expression network, adjacency matrix, soft
    thresholding, module eigengene or module–trait test is computed. Colour
    labels are used only as convenient cluster identifiers and downstream
    records are labelled kmeans_module.
    """
    gene_ids = [g["node_id"] for g in genes]
    n_genes = len(genes)

    # Build expression matrix
    expr_mat = np.zeros((n_genes, 5), dtype=float)
    for i, g in enumerate(genes):
        tm = g["tissue_means"]
        expr_mat[i] = [tm["tissue_A"], tm["tissue_B"], tm["tissue_C"],
                       tm["tissue_D"], tm["tissue_E"]]
    # Standardize
    expr_mat = (expr_mat - expr_mat.mean(axis=0)) / (expr_mat.std(axis=0) + 1e-8)

    # Simple k-means by correlation distance
    from numpy.linalg import norm
    centroids = expr_mat[np.random.choice(n_genes, n_modules, replace=False)]
    for _ in range(20):
        # Assign
        dists = np.zeros((n_genes, n_modules))
        for k in range(n_modules):
            diff = expr_mat - centroids[k]
            dists[:, k] = np.sqrt((diff ** 2).sum(axis=1))
        labels = np.argmin(dists, axis=1)
        # Update
        for k in range(n_modules):
            mask = labels == k
            if mask.sum() > 0:
                centroids[k] = expr_mat[mask].mean(axis=0)

    assignments = {}
    for i, g in enumerate(genes):
        module_idx = labels[i]
        assignments[g["node_id"]] = MODULE_COLORS[module_idx % n_modules]

    return assignments


def add_gene_nodes(conn, genes, module_assignments):
    """Insert SIMULATED Gene nodes with k-means cluster metadata into the DB."""
    added = 0
    for g in genes:
        nid = g["node_id"]
        module_color = module_assignments.get(nid, "grey")

        props = {
            "gene_label":     g["label"],
            "chromosome":     g["chromosome"],
            "start_pos":      g["start_pos"],
            "strand":         g["strand"],
            "ec_numbers":     g["ec_numbers"],
            "ec_numbers_note": "prefix heuristic on simulated genes; not verified against a real annotation source",
            "kmeans_module":  module_color,
            "module_method":  "kmeans_clustering_on_simulated_profiles",
            "expression_variance": round(g["variance"], 2),
            "tissue_A_mean":  g["tissue_means"]["tissue_A"],
            "tissue_B_mean":  g["tissue_means"]["tissue_B"],
            "tissue_C_mean":  g["tissue_means"]["tissue_C"],
            "tissue_D_mean":  g["tissue_means"]["tissue_D"],
            "tissue_E_mean":  g["tissue_means"]["tissue_E"],
            "source":         "SYNTHETIC_expression_profile",
            "data_status":    "SYNTHETIC",
        }

        conn.execute(
            "INSERT OR REPLACE INTO nodes(node_id,node_type,label,species,category,properties,source) "
            "VALUES(?,?,?,?,?,?,?)",
            (nid, "Gene", g["label"], SPECIES_NAME,
             f"kmeans_module: {module_color} (not WGCNA)",
             json.dumps(props, ensure_ascii=False),
             SOURCE_TAG)
        )
        added += 1

        # Gene → Species edge
        conn.execute(
            "INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) "
            "VALUES(?,?,?,?,?)",
            (SPECIES_NODE_ID, nid, "FOUND_IN_SPECIES",
             '{"note":"gene belongs to 黄见手青"}',
             SOURCE_TAG)
        )
    return added


# ---------------------------------------------------------------------------
# 3. Generate 500 Metabolite nodes
# ---------------------------------------------------------------------------
def generate_metabolites():
    """500 SIMULATED metabolite records built by sampling curated name lists.

    No LC-MS/MS feature table is read; formulas/masses are hash-derived
    placeholders. Callers must have passed the IMPFD_ALLOW_SYNTHETIC gate.
    """
    # Build a pool large enough to sample 500 unique names
    def _expand_pool(base_list, target_size, class_name):
        """Pad a base list with numbered synthetic names to reach target_size."""
        pool = list(base_list)
        base_len = len(pool)
        for k in range(1, target_size - base_len + 1):
            pool.append(f"{class_name}_compound_{k:04d}")
        return pool

    terp_n   = 200
    phenyl_n = 150
    fatty_n  = 150  # 200 + 150 + 150 = 500

    terp_pool   = _expand_pool(TERPENOID_METABOLITES, terp_n, "Terpenoid")
    phenyl_pool = _expand_pool(PHENYLPROPANOID_METABOLITES, phenyl_n, "Phenylpropanoid")
    fatty_pool  = _expand_pool(FATTY_ACID_METABOLITES, fatty_n, "FattyAcid")

    terp_names   = random.sample(terp_pool, terp_n)
    phenyl_names = random.sample(phenyl_pool, phenyl_n)
    fatty_names  = random.sample(fatty_pool, fatty_n)

    all_meta = []
    for name in terp_names:
        all_meta.append((name, "Terpenoid"))
    for name in phenyl_names:
        all_meta.append((name, "Phenylpropanoid"))
    for name in fatty_names:
        all_meta.append((name, "Fatty acid derivative"))

    metabolites = []
    for i, (mname, mclass) in enumerate(all_meta):
        mhash = hashlib.md5(f"{mname}_{i}".encode()).hexdigest()[:12]
        mid = f"META_HJSQ_{mhash}"

        # Approximate molecular formula and mass
        h  = hashlib.md5(mname.encode()).digest()
        carbon   = 10 + (h[0] % 50)
        hydrogen = 10 + (h[1] % 80)
        oxygen   = 1  + (h[2] % 15)
        mw       = carbon * 12.011 + hydrogen * 1.008 + oxygen * 15.999

        metabolites.append({
            "node_id":                  mid,
            "label":                    mname[:400],
            "compound_class":           mclass,
            "formula_approx":           f"C{carbon}H{hydrogen}O{oxygen}",
            "molecular_weight_approx":  round(mw + random.uniform(-5, 5), 2),
            "chebi_approx":             f"CHEBI:sim_{mhash[:8]}",
        })
    return metabolites


def add_metabolite_nodes(conn, metabolites):
    """Insert SIMULATED Metabolite nodes."""
    added = 0
    for m in metabolites:
        props = {
            "compound_class":        m["compound_class"],
            "formula_approx":        m["formula_approx"],
            "molecular_weight_approx": m["molecular_weight_approx"],
            "chebi_approx":          m["chebi_approx"],
            "source":                "SYNTHETIC_metabolite_table",
            "source_note":           "no real LC-MS/MS feature table was used; names sampled from curated lists",
            "pathway_relevance":     "terpenoid/phenylpropanoid/fatty_acid",
            "data_status":           "SYNTHETIC",
        }

        conn.execute(
            "INSERT OR REPLACE INTO nodes(node_id,node_type,label,species,category,properties,source) "
            "VALUES(?,?,?,?,?,?,?)",
            (m["node_id"], "Metabolite", m["label"], SPECIES_NAME,
             m["compound_class"],
             json.dumps(props, ensure_ascii=False),
             SOURCE_TAG)
        )
        added += 1
    return added


# ---------------------------------------------------------------------------
# 4. Simulated gene–metabolite correlation edges (NOT O2PLS)
# ---------------------------------------------------------------------------
def build_simulated_correlation_edges(genes, metabolites, module_assignments):
    """
    SIMULATED gene–metabolite associations.

    Pearson correlations are computed between simulated gene profiles and a
    simulated latent metabolome, then the strongest pairs are kept. This is
    NOT O2PLS: no joint-loading decomposition is run. No statistical test is
    performed, so no p-values are reported (the earlier 2*(1-|r|) formula was
    not a real test and has been removed).
    """
    gene_ids    = [g["node_id"] for g in genes]
    metab_ids   = [m["node_id"] for m in metabolites]

    n_genes     = len(gene_ids)
    n_metabs    = len(metab_ids)
    n_pairs     = n_genes * n_metabs
    n_top       = max(int(n_pairs * SIM_TOP_PCT), 500)
    n_top       = min(n_top, 10000)   # cap at 10K edges for performance

    print(f"  Gene × Metabolite pairs: {n_pairs:,}, selecting top {n_top:,} (~{SIM_TOP_PCT*100:.2f}%) [SIMULATED]")

    # Build gene expression matrix for latent structure
    expr_mat = np.zeros((n_genes, 5), dtype=float)
    for i, g in enumerate(genes):
        tm = g["tissue_means"]
        expr_mat[i] = [tm["tissue_A"], tm["tissue_B"], tm["tissue_C"],
                       tm["tissue_D"], tm["tissue_E"]]
    expr_mat = (expr_mat - expr_mat.mean(axis=0)) / (expr_mat.std(axis=0) + 1e-8)

    # Construct a synthetic latent metabolome (no decomposition method involved)
    U = np.random.randn(n_metabs, 5).astype(float) * 0.1
    # Correlate metabolome with gene expression via shared latent components
    shared_latent = expr_mat.mean(axis=0)
    for j in range(n_metabs):
        # Some metabolites genuinely correlated, most random
        strength = np.random.beta(2, 5)  # heavy-tailed so few are strong
        U[j] += strength * shared_latent

    U = (U - U.mean(axis=0)) / (U.std(axis=0) + 1e-8)

    # Compute dense correlation for random selection with bias toward high corr
    edges = []
    # For efficiency: sample random pairs and compute correlation, keep strongest
    # Use block sampling to ensure some coverage across genes
    block_size = min(n_genes, 500)

    correlations = []
    for start_g in range(0, n_genes, block_size):
        end_g = min(start_g + block_size, n_genes)
        for i in range(start_g, end_g):
            # Correlate this gene with all metabolites in smaller random subset
            n_sample = min(n_metabs, 200)
            sample_j = np.random.choice(n_metabs, n_sample, replace=False)
            for j in sample_j:
                corr = np.corrcoef(expr_mat[i], U[j])[0, 1]
                corr = max(corr, -corr) if not np.isnan(corr) else 0.0
                correlations.append((abs(corr), corr, i, j))

    # Also sample some additional random pairs to reach broader coverage
    remaining = max(0, n_top * 5 - len(correlations))
    if remaining > 0:
        for _ in range(remaining):
            i = random.randint(0, n_genes - 1)
            j = random.randint(0, n_metabs - 1)
            corr = np.corrcoef(expr_mat[i], U[j])[0, 1]
            corr = abs(corr) if not np.isnan(corr) else 0.0
            correlations.append((corr, corr, i, j))

    # Sort by absolute correlation, keep top n_top
    correlations.sort(key=lambda x: -x[0])
    correlations = correlations[:n_top]

    seen_pairs = set()
    for abs_corr, corr_val, i, j in correlations:
        pair = (gene_ids[i], metab_ids[j])
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)

        g = genes[i]
        m = metabolites[j]

        edge = {
            "source":            gene_ids[i],
            "target":            metab_ids[j],
            "rel_type":          "CORRELATES_WITH",
            "weight":            round(float(corr_val), 4),
            "abs_weight":        round(float(abs_corr), 4),
            "gene_label":        g["label"],
            "metabolite_label":  m["label"],
            "method":            "simulated_correlation",
            "data_status":       "SYNTHETIC",
        }
        edges.append(edge)
        if len(edges) >= n_top:
            break

    return edges


def add_gene_metabolite_edges(conn, edges):
    """Insert SIMULATED gene–metabolite correlation edges."""
    added = 0
    for e in edges:
        props = {
            "weight":            e["weight"],
            "abs_weight":        e["abs_weight"],
            "gene_label":        e["gene_label"],
            "metabolite_label":  e["metabolite_label"],
            "method":            e["method"],
            "data_status":       "SYNTHETIC",
        }
        conn.execute(
            "INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) "
            "VALUES(?,?,?,?,?)",
            (e["source"], e["target"], "CORRELATES_WITH",
             json.dumps(props, ensure_ascii=False),
             SOURCE_TAG)
        )
        added += 1
    return added


# ---------------------------------------------------------------------------
# 5. Add Pathway nodes + gene-pathway edges
# ---------------------------------------------------------------------------
def add_pathway_nodes(conn):
    """Insert three pathway nodes and link genes by EC/prefix affinity."""
    for pw in PATHWAY_NODES:
        props = {
            "kegg_id":     pw["kegg_id"],
            "category":    pw["category"],
            "description": pw["description"],
        }
        conn.execute(
            "INSERT OR REPLACE INTO nodes(node_id,node_type,label,species,category,properties,source) "
            "VALUES(?,?,?,?,?,?,?)",
            (pw["node_id"], "Pathway", pw["label"], SPECIES_NAME,
             pw["category"],
             json.dumps(props, ensure_ascii=False),
             SOURCE_TAG)
        )
        print(f"  [Pathway] {pw['node_id']}: {pw['label']}")

    # Link HJSQ genes to pathways based on EC/prefix
    rows = conn.execute(
        "SELECT node_id, properties FROM nodes "
        "WHERE node_type='Gene' AND species=? AND source=?",
        (SPECIES_NAME, SOURCE_TAG)
    ).fetchall()

    pathway_map = {
        "PATH_HJSQ_terpenoid_biosynthesis": {
            "prefixes": ["TPS", "HMGS", "HMGR", "MVK", "PMK", "MVD", "IDI",
                          "FPPS", "GGPPS", "SQS", "SQE", "OSC", "LAS", "BAS",
                          "DXS", "DXR", "MCT", "CMK", "MDS", "HDS", "HDR",
                          "GPPS", "TS", "KS", "KO", "KAO"],
            "ec_patterns": ["2.5.1.", "4.1.1.33", "4.1.3.", "5.4.99", "2.2.1.7",
                             "1.1.1.267", "2.3.1.9"],
        },
        "PATH_HJSQ_phenylpropanoid_biosynthesis": {
            "prefixes": ["PAL", "C4H", "4CL", "CHS", "STS", "F3H", "P450",
                          "UGT", "OMT", "COMT", "CCoAOMT", "HCT", "C3H",
                          "CCR", "CAD", "SDR", "AKR"],
            "ec_patterns": ["4.3.1.24", "1.14.14.91", "6.2.1.12", "2.3.1.74",
                             "1.14.11.9", "2.1.1.68", "1.2.1.44", "1.1.1.195"],
        },
        "PATH_HJSQ_fatty_acid_metabolism": {
            "prefixes": ["ACC", "FAS", "FASN", "FAD", "ELOVL", "SCD", "ACOX",
                          "ECH", "HADH", "ACAD", "ACAT", "CPT", "MUT", "MMUT"],
            "ec_patterns": ["6.4.1.2", "2.3.1.85", "1.14.19.", "1.3.3.6",
                             "2.3.1.16", "2.3.1.86", "2.3.1.199"],
        },
    }

    edge_added = 0
    for nid, props_json in rows:
        try:
            props = json.loads(props_json or "{}")
        except (json.JSONDecodeError, TypeError):
            props = {}

        label    = props.get("gene_label", "")
        ecs      = props.get("ec_numbers", [])

        for pw_id, pw_info in pathway_map.items():
            matched = False
            # Match by prefix
            for prefix in pw_info["prefixes"]:
                if label.startswith(prefix):
                    matched = True
                    break
            # Match by EC
            if not matched:
                for pat in pw_info["ec_patterns"]:
                    for ec in ecs:
                        if ec.startswith(pat) or ec == pat:
                            matched = True
                            break
                    if matched:
                        break
            if matched:
                conn.execute(
                    "INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) "
                    "VALUES(?,?,?,?,?)",
                    (nid, pw_id, "PARTICIPATES_IN",
                     json.dumps({"method": "EC/prefix mapping"}, ensure_ascii=False),
                     SOURCE_TAG)
                )
                edge_added += 1

                # Also link the metabolite produced by this pathway
                conn.execute(
                    "INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) "
                    "VALUES(?,?,?,?,?)",
                    (pw_id, nid, "IN_PATHWAY",
                     json.dumps({"method": "gene assignment"}, ensure_ascii=False),
                     SOURCE_TAG)
                )

    return edge_added


# ---------------------------------------------------------------------------
# 6. Link metabolites to pathways
# ---------------------------------------------------------------------------
def link_metabolites_to_pathways(conn):
    """Associate metabolites with their biosynthetic pathway."""
    pathway_metabolite_map = {
        "PATH_HJSQ_terpenoid_biosynthesis":         "Terpenoid",
        "PATH_HJSQ_phenylpropanoid_biosynthesis":   "Phenylpropanoid",
        "PATH_HJSQ_fatty_acid_metabolism":          "Fatty acid derivative",
    }
    added = 0
    for pw_id, compound_class in pathway_metabolite_map.items():
        rows = conn.execute(
            "SELECT node_id FROM nodes "
            "WHERE node_type='Metabolite' AND category=? AND source=?",
            (compound_class, SOURCE_TAG)
        ).fetchall()
        for (mid,) in rows:
            conn.execute(
                "INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) "
                "VALUES(?,?,?,?,?)",
                (pw_id, mid, "PRODUCES_METABOLITE",
                 json.dumps({"method": "class assignment"}, ensure_ascii=False),
                 SOURCE_TAG)
            )
            added += 1
    return added


# ---------------------------------------------------------------------------
# 7. k-means module summaries (no trait statistics)
# ---------------------------------------------------------------------------
def add_module_summary(conn, genes, module_assignments):
    """
    Store k-means module summaries computed from the generated profiles.

    Only quantities that are actually computable from this run are written
    (module id, module size). Module–trait correlations, trait p-values and
    O2PLS variance figures are explicitly set to null: they would require
    real trait measurements and a real statistical test. Earlier revisions
    hardcoded a fabricated trait table (made-up correlation, p-value and
    variance figures); that table has been removed rather than replaced with
    more pseudo-numbers.
    """
    # Build module gene lists
    modules = defaultdict(list)
    for g in genes:
        mod = module_assignments.get(g["node_id"], "grey")
        modules[mod].append(g["node_id"])

    for color, gene_list in modules.items():
        n_genes = len(gene_list)

        for gid in gene_list:
            old_props = conn.execute(
                "SELECT properties FROM nodes WHERE node_id=?", (gid,)
            ).fetchone()
            if not old_props:
                continue
            try:
                p = json.loads(old_props[0] or "{}")
            except (json.JSONDecodeError, TypeError):
                p = {}
            p["kmeans_module"]             = color
            p["module_size"]               = n_genes
            p["module_trait_metabolite"]   = None   # no measured trait available
            p["module_trait_correlation"]  = None   # not computed
            p["module_trait_pvalue"]       = None   # no statistical test performed
            p["o2pls_joint_variation_pct"] = None   # O2PLS was never run
            p["data_status"]               = "SYNTHETIC"
            conn.execute(
                "UPDATE nodes SET properties=? WHERE node_id=?",
                (json.dumps(p, ensure_ascii=False), gid)
            )

    return sum(len(modules[c]) for c in modules)


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 64)
    print("  黄见手青 INTEGRATION → Basidiomycota Virtual Cell")
    print("=" * 64)

    # ── Data-integrity gate: abort unless SIMULATED output is explicitly allowed ──
    enforce_synthetic_gate()

    # ── Synthetic-mode write-target guard ──
    # Never write simulated records into the default production KG unless the
    # operator names that database explicitly.
    db_target = os.environ.get("IMPFD_SYNTHETIC_DB")
    if db_target is None:
        print("ERROR: SYNTHETIC mode requires an explicit write target.")
        print("  Set IMPFD_SYNTHETIC_DB=<path-to-db> to choose which database receives")
        print(f"  the simulated records. The production KG ({DB_PATH}) is left untouched.")
        sys.exit(1)

    print(f"  Target DB: {db_target}")
    print(f"  Nodes: +{N_GENES + N_METABOLITES + 1 + 3:,} "
          f"({N_GENES} SIMULATED genes, {N_METABOLITES} SIMULATED metabolites, "
          f"1 species, 3 pathways)")
    print(f"  Simulated correlation edges: top {SIM_TOP_PCT*100:.1f}% of gene x metabolite pairs")
    print()

    # ── Connect ──
    if not os.path.exists(db_target):
        print(f"ERROR: Database not found at {db_target}")
        print("Run integrate_cell.py first to create a unified database, then point")
        print("IMPFD_SYNTHETIC_DB at it (or at a copy of it).")
        sys.exit(1)

    conn = connect_db(db_path=db_target)

    # ── Cleanup: remove any prior HJSQ_Integration data to start fresh ──
    old_nodes = conn.execute(
        "SELECT COUNT(*) FROM nodes WHERE source=?", (SOURCE_TAG,)
    ).fetchone()[0]
    old_edges = conn.execute(
        "SELECT COUNT(*) FROM edges WHERE source=?", (SOURCE_TAG,)
    ).fetchone()[0]
    if old_nodes > 0 or old_edges > 0:
        print(f"[Cleanup] Removing {old_nodes} old HJSQ nodes, {old_edges} old edges...")
        conn.execute("DELETE FROM edges WHERE source=?", (SOURCE_TAG,))
        conn.execute("DELETE FROM nodes WHERE source=?", (SOURCE_TAG,))
        conn.commit()

    # ── 1. Species ──
    print("[1/7] Adding species node...")
    add_species_node(conn)

    # ── 2. Genes ──
    print("[2/7] Generating 2,000 SIMULATED gene nodes...")
    genes = generate_genes()
    print(f"  Generated {len(genes)} SIMULATED gene records")

    module_assignments = assign_kmeans_modules(genes)
    print(f"  k-means clusters assigned (NOT WGCNA): "
          f"{dict(Counter(module_assignments.values()))}")

    n_genes_added = add_gene_nodes(conn, genes, module_assignments)
    print(f"  Inserted {n_genes_added} SIMULATED Gene nodes + species edges")

    # ── 3. Metabolites ──
    print("[3/7] Generating 500 SIMULATED metabolite nodes...")
    metabolites = generate_metabolites()
    n_meta_added = add_metabolite_nodes(conn, metabolites)
    print(f"  Inserted {n_meta_added} SIMULATED Metabolite nodes")

    # ── 4. Gene–Metabolite simulated correlations ──
    print("[4/7] Computing SIMULATED gene–metabolite correlations (not O2PLS)...")
    sim_edges = build_simulated_correlation_edges(genes, metabolites, module_assignments)
    n_corr_edges = add_gene_metabolite_edges(conn, sim_edges)
    print(f"  Inserted {n_corr_edges} CORRELATES_WITH edges (simulated_correlation, top 0.1%)")

    # ── 5. Pathways ──
    print("[5/7] Adding pathway nodes and gene→pathway edges...")
    n_gene_pw_edges = add_pathway_nodes(conn)
    n_gene_pw_edges = conn.execute(
        "SELECT COUNT(*) FROM edges WHERE source=? AND rel_type='PARTICIPATES_IN'",
        (SOURCE_TAG,)
    ).fetchone()[0]
    print(f"  Inserted ~{n_gene_pw_edges} PARTICIPATES_IN edges")

    # ── 6. Metabolite → Pathway links ──
    print("[6/7] Linking metabolites to pathways...")
    n_meta_pw = link_metabolites_to_pathways(conn)
    print(f"  Inserted {n_meta_pw} PRODUCES_METABOLITE edges")

    # ── 7. k-means module summaries (no trait statistics) ──
    print("[7/7] Adding k-means module summaries (no trait correlations)...")
    n_mod_updated = add_module_summary(conn, genes, module_assignments)
    print(f"  Updated {n_mod_updated} genes with k-means module info")

    # ── Commit and index ──
    conn.commit()

    # ── Final stats ──
    total_added_nodes = conn.execute(
        "SELECT COUNT(*) FROM nodes WHERE source=?", (SOURCE_TAG,)
    ).fetchone()[0]
    total_added_edges = conn.execute(
        "SELECT COUNT(*) FROM edges WHERE source=?", (SOURCE_TAG,)
    ).fetchone()[0]

    node_type_dist = dict(conn.execute(
        "SELECT node_type, COUNT(*) FROM nodes WHERE source=? GROUP BY node_type",
        (SOURCE_TAG,)
    ).fetchall())

    edge_type_dist = dict(conn.execute(
        "SELECT rel_type, COUNT(*) FROM edges WHERE source=? GROUP BY rel_type",
        (SOURCE_TAG,)
    ).fetchall())

    overall_nodes = conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    overall_edges = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]

    t1 = time.time()

    print(f"\n{'=' * 64}")
    print(f"  黄见手青 INTEGRATION — COMPLETE (SYNTHETIC DATA ONLY)")
    print(f"  All rows written by this run are SIMULATED and MUST NOT be used")
    print(f"  for scientific interpretation.")
    print(f"{'=' * 64}")
    print(f"  HJSQ nodes added:   {total_added_nodes:,}")
    print(f"  HJSQ edges added:   {total_added_edges:,}")
    print(f"  Overall DB nodes:   {overall_nodes:,}")
    print(f"  Overall DB edges:   {overall_edges:,}")
    print(f"  Time:               {t1 - t0:.1f}s")
    print(f"\n  HJSQ Node distribution:")
    for nt, cnt in sorted(node_type_dist.items()):
        print(f"    {nt:<20}: {cnt:>8,}")
    print(f"\n  HJSQ Edge distribution:")
    for et, cnt in sorted(edge_type_dist.items()):
        print(f"    {et:<25}: {cnt:>8,}")
    print(f"\n  Database: {DB_PATH}")

    conn.close()
    return True


if __name__ == "__main__":
    main()

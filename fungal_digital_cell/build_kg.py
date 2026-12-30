#!/usr/bin/env python3
"""
Fungal Digital Cell — Knowledge Graph Construction System
=========================================================
仿照酵母数字细胞构建的真菌知识图谱系统

Design:
  - 20+ node types covering all major biological entities
  - 30+ relationship types
  - Species-aware (nodes tagged with NCBI taxonomy)
  - SQLite-backed for portability (exportable to Neo4j)
  - AI query interface using local LLM (Ollama)

Node Types:
  1. Species (真菌物种)
  2. Gene (基因)
  3. Protein (蛋白质)
  4. Domain (Pfam/InterPro 结构域)
  5. Pathway (KEGG/MetaCyc 代谢通路)
  6. Reaction (酶促反应)
  7. Metabolite (代谢物/天然产物)
  8. EC_Number (酶学委员会编号)
  9. GO_Term (基因本体论术语)
  10. Publication (文献)
  11. Substrate (酶底物)
  12. Product (酶产物)
  13. Organism_Taxonomy (物种分类)
  14. Enzyme_Class (萜类合酶类型等)
  15. Cellular_Component (细胞组分)
  16. Mechanism (碳正离子重排机制)
  17. Compound_Class (萜类骨架分类)
  18. Phenotype (表型)
  19. Environment (培养条件)
  20. Interaction (蛋白互作)
"""

import os, sys, json, sqlite3, csv, hashlib, time, re
from collections import defaultdict, Counter
from datetime import datetime

ROOT = os.environ.get("IMPFD_ROOT", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml")
DC_DIR = f"{ROOT}/fungal_digital_cell"
os.makedirs(DC_DIR, exist_ok=True)

# ═══════════════════════════════════════════════════════════════
# ONTOLOGY DESIGN
# ═══════════════════════════════════════════════════════════════
ONTOLOGY = {
    "name": "Fungal Digital Cell Ontology",
    "version": "1.0.0",
    "description": "Comprehensive knowledge graph ontology for fungal biology",
    "node_types": {
        "Species": {
            "description": "Fungal species (NCBI taxonomy)",
            "properties": ["tax_id", "scientific_name", "common_name", "kingdom", "phylum", "class", "order", "family", "genus"],
            "id_prefix": "SPECIES"
        },
        "Gene": {
            "description": "Protein-coding gene",
            "properties": ["gene_symbol", "gene_name", "locus_tag", "chromosome", "start_pos", "end_pos", "strand"],
            "id_prefix": "GENE"
        },
        "Protein": {
            "description": "Protein/Enzyme sequence",
            "properties": ["uniprot_id", "sequence", "length", "molecular_weight", "isoelectric_point", "organism"],
            "id_prefix": "PROT"
        },
        "Domain": {
            "description": "Pfam/InterPro protein domain",
            "properties": ["pfam_id", "name", "description", "clan"],
            "id_prefix": "DOM"
        },
        "Pathway": {
            "description": "Metabolic pathway",
            "properties": ["kegg_id", "name", "description", "category"],
            "id_prefix": "PATH"
        },
        "Reaction": {
            "description": "Biochemical reaction",
            "properties": ["rhea_id", "equation", "ec_number", "description"],
            "id_prefix": "RXN"
        },
        "Metabolite": {
            "description": "Small molecule / natural product",
            "properties": ["chebi_id", "name", "smiles", "formula", "molecular_weight", "compound_class"],
            "id_prefix": "METAB"
        },
        "EC_Number": {
            "description": "Enzyme Commission classification",
            "properties": ["ec_number", "name", "description", "class_name"],
            "id_prefix": "EC"
        },
        "GO_Term": {
            "description": "Gene Ontology term",
            "properties": ["go_id", "name", "namespace", "description"],
            "id_prefix": "GO"
        },
        "Publication": {
            "description": "Scientific publication",
            "properties": ["doi", "title", "authors", "journal", "year", "pubmed_id"],
            "id_prefix": "PUB"
        },
        "Substrate": {
            "description": "Enzyme substrate",
            "properties": ["name", "smiles", "chebi_id", "formula"],
            "id_prefix": "SUB"
        },
        "Product": {
            "description": "Enzyme product",
            "properties": ["name", "smiles", "chebi_id", "formula", "terpene_class", "scaffold_type"],
            "id_prefix": "PROD"
        },
        "Taxonomy": {
            "description": "NCBI taxonomic lineage",
            "properties": ["tax_id", "rank", "name"],
            "id_prefix": "TAX"
        },
        "Enzyme_Class": {
            "description": "Functional enzyme classification",
            "properties": ["class_name", "substrate", "pfam_domains", "description"],
            "id_prefix": "ENZCLASS"
        },
        "Cellular_Component": {
            "description": "Subcellular localization",
            "properties": ["go_id", "name", "description"],
            "id_prefix": "CC"
        },
        "Mechanism": {
            "description": "Carbocation cascade mechanism step",
            "properties": ["step_number", "operation", "atoms", "description"],
            "id_prefix": "MECH"
        },
        "Compound_Class": {
            "description": "Terpene scaffold classification",
            "properties": ["class_name", "carbon_count", "ring_count", "parent_scaffold"],
            "id_prefix": "CCLASS"
        },
        "Organism": {
            "description": "Source organism for a protein",
            "properties": ["scientific_name", "tax_id", "strain"],
            "id_prefix": "ORG"
        },
        "CoFactor": {
            "description": "Enzyme cofactor / metal ion",
            "properties": ["name", "chebi_id", "formula"],
            "id_prefix": "COF"
        },
        "Homolog_Group": {
            "description": "Cluster of homologous sequences",
            "properties": ["group_id", "identity_threshold", "n_members", "consensus_product"],
            "id_prefix": "HG"
        }
    },
    "relationship_types": {
        "ENCODES": {"from": "Gene", "to": "Protein", "description": "Gene encodes protein"},
        "HAS_DOMAIN": {"from": "Protein", "to": "Domain", "description": "Protein contains Pfam domain"},
        "CATALYZES": {"from": "Protein", "to": "Reaction", "description": "Enzyme catalyzes reaction"},
        "PRODUCES": {"from": "Protein", "to": "Product", "description": "Enzyme produces compound"},
        "CONSUMES": {"from": "Protein", "to": "Substrate", "description": "Enzyme consumes substrate"},
        "PARTICIPATES_IN": {"from": "Protein", "to": "Pathway", "description": "Protein in metabolic pathway"},
        "HAS_EC": {"from": "Protein", "to": "EC_Number", "description": "Protein has EC classification"},
        "HAS_GO": {"from": "Protein", "to": "GO_Term", "description": "GO annotation"},
        "LOCATED_IN": {"from": "Protein", "to": "Cellular_Component", "description": "Subcellular location"},
        "BELONGS_TO_SPECIES": {"from": "Protein", "to": "Species", "description": "Source organism"},
        "CLASSIFIED_AS": {"from": "Protein", "to": "Enzyme_Class", "description": "Enzyme class"},
        "PRODUCES_METABOLITE": {"from": "Reaction", "to": "Metabolite", "description": "Reaction product"},
        "CONSUMES_SUBSTRATE": {"from": "Reaction", "to": "Substrate", "description": "Reaction substrate"},
        "HAS_MECHANISM": {"from": "Reaction", "to": "Mechanism", "description": "Reaction mechanism step"},
        "EVIDENCED_BY": {"from": "Protein", "to": "Publication", "description": "Experimental evidence"},
        "PARENT_TAXON": {"from": "Taxonomy", "to": "Taxonomy", "description": "Taxonomic parent-child"},
        "IS_A": {"from": "Compound_Class", "to": "Compound_Class", "description": "Hierarchical classification"},
        "REQUIRES_COFACTOR": {"from": "Protein", "to": "CoFactor", "description": "Requires cofactor"},
        "HOMOLOGOUS_TO": {"from": "Protein", "to": "Protein", "description": "Sequence homology"},
        "IN_HOMOLOG_GROUP": {"from": "Protein", "to": "Homolog_Group", "description": "Homology cluster"},
        "PRODUCED_BY_PATHWAY": {"from": "Metabolite", "to": "Pathway", "description": "Pathway produces metabolite"},
        "HAS_PRODUCT_CLASS": {"from": "Product", "to": "Compound_Class", "description": "Product scaffold class"},
        "INTERACTS_WITH": {"from": "Protein", "to": "Protein", "description": "Protein-protein interaction"},
        "REGULATES": {"from": "Protein", "to": "Gene", "description": "Transcription factor target"},
        "HAS_PHENOTYPE": {"from": "Gene", "to": "Phenotype", "description": "Gene knockout phenotype"},
        "HAS_FUNCTION": {"from": "Domain", "to": "GO_Term", "description": "Domain molecular function"},
        "IN_PATHWAY": {"from": "Reaction", "to": "Pathway", "description": "Reaction in pathway"},
        "TAXONOMY_OF": {"from": "Taxonomy", "to": "Species", "description": "Taxonomy links to species"},
        "HAS_MECHANISM_STEP": {"from": "Mechanism", "to": "Mechanism", "description": "Next cascade step"},
        "REFERENCES": {"from": "Publication", "to": "Publication", "description": "Citation reference"},
    }
}

# ═══════════════════════════════════════════════════════════════
# KNOWLEDGE GRAPH DATABASE (SQLite)
# ═══════════════════════════════════════════════════════════════
class KnowledgeGraph:
    def __init__(self, db_path=f"{DC_DIR}/fungal_knowledge_graph.db"):
        self.db_path = db_path
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA journal_mode=WAL")
        self.conn.execute("PRAGMA synchronous=OFF")
        self._create_schema()

    def _create_schema(self):
        """Create relational schema for knowledge graph"""
        c = self.conn.cursor()
        # Nodes table
        c.execute("""CREATE TABLE IF NOT EXISTS nodes (
            node_id TEXT PRIMARY KEY,
            node_type TEXT NOT NULL,
            label TEXT NOT NULL,
            species TEXT DEFAULT 'Fungi',
            properties JSON,
            created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
        )""")
        # Relationships table. The literature-mining scripts (literature_mine.py,
        # aigc_expand.py, massive_mine.py) historically created an equivalent
        # `edges` table; expose it under the canonical name as a read-only view.
        rel_row = c.execute(
            "SELECT type FROM sqlite_master WHERE name='relationships'").fetchone()
        has_edges = c.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='edges'").fetchone()
        self._rels_is_view = bool(rel_row and rel_row[0] == "view")
        if rel_row is None:
            if has_edges:
                c.execute("""CREATE VIEW relationships AS
                    SELECT id, source_id, target_id, rel_type, properties FROM edges""")
                self._rels_is_view = True
            else:
                c.execute("""CREATE TABLE relationships (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    source_id TEXT NOT NULL,
                    target_id TEXT NOT NULL,
                    rel_type TEXT NOT NULL,
                    properties JSON,
                    FOREIGN KEY(source_id) REFERENCES nodes(node_id),
                    FOREIGN KEY(target_id) REFERENCES nodes(node_id)
                )""")
        # Indexes
        c.execute("CREATE INDEX IF NOT EXISTS idx_nodes_type ON nodes(node_type)")
        c.execute("CREATE INDEX IF NOT EXISTS idx_nodes_species ON nodes(species)")
        if not self._rels_is_view:
            c.execute("CREATE INDEX IF NOT EXISTS idx_edges_src ON relationships(source_id)")
            c.execute("CREATE INDEX IF NOT EXISTS idx_edges_tgt ON relationships(target_id)")
            c.execute("CREATE INDEX IF NOT EXISTS idx_edges_type ON relationships(rel_type)")
        self.conn.commit()

    def add_node(self, node_id, node_type, label, properties=None, species="Fungi"):
        """Add a node to the knowledge graph"""
        props_json = json.dumps(properties or {}, ensure_ascii=False)
        self.conn.execute("""INSERT OR REPLACE INTO nodes (node_id, node_type, label, species, properties)
            VALUES (?, ?, ?, ?, ?)""", (node_id, node_type, label, species, props_json))

    def add_relationship(self, source_id, target_id, rel_type, properties=None):
        """Add a relationship between two nodes"""
        props_json = json.dumps(properties or {}, ensure_ascii=False)
        table = "edges" if getattr(self, "_rels_is_view", False) else "relationships"
        self.conn.execute("""INSERT INTO %s (source_id, target_id, rel_type, properties)
            VALUES (?, ?, ?, ?)""" % table, (source_id, target_id, rel_type, props_json))

    def get_node_count(self):
        return self.conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]

    def get_rel_count(self):
        return self.conn.execute("SELECT COUNT(*) FROM relationships").fetchone()[0]

    def get_stats(self):
        c = self.conn.cursor()
        node_counts = dict(c.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        rel_counts = dict(c.execute("SELECT rel_type, COUNT(*) FROM relationships GROUP BY rel_type").fetchall())
        total_nodes = sum(node_counts.values())
        total_rels = sum(rel_counts.values())
        return {
            "total_nodes": total_nodes,
            "total_relationships": total_rels,
            "node_types": len(node_counts),
            "relationship_types": len(rel_counts),
            "node_type_distribution": node_counts,
            "relationship_type_distribution": rel_counts,
        }

    def query(self, cypher_like_query):
        """Simple query interface (SQL-based, not Cypher)"""
        # Support basic patterns
        q = cypher_like_query.lower().strip()
        if "count" in q and "node" in q:
            return self.get_node_count()
        elif "count" in q and "rel" in q:
            return self.get_rel_count()
        elif "stats" in q:
            return self.get_stats()
        elif "protein" in q and "product" in q:
            # Find proteins and their products
            return self.conn.execute("""
                SELECT n.label, n2.label, r.rel_type
                FROM relationships r
                JOIN nodes n ON r.source_id = n.node_id
                JOIN nodes n2 ON r.target_id = n2.node_id
                WHERE n.node_type = 'Protein' AND n2.node_type = 'Product'
                LIMIT 100
            """).fetchall()
        return None

    def commit(self):
        self.conn.commit()

    def close(self):
        self.conn.commit()
        self.conn.close()


# ═══════════════════════════════════════════════════════════════
# DATA POPULATOR — Builds KG from existing data sources
# ═══════════════════════════════════════════════════════════════
class KGPopulator:
    def __init__(self, kg):
        self.kg = kg
        self.counters = defaultdict(int)

    def populate_taxonomy(self):
        """Populate fungal taxonomic hierarchy"""
        print("Populating fungal taxonomy...")
        # NCBI taxid corrections (the previous revision shifted every rank):
        #   4890 = Saccharomycotina (subphylum), NOT phylum Ascomycota
        #   4891 = Saccharomycetes (class)
        #   4892 = Saccharomycetales (order)
        #   4893 = Saccharomycetaceae (family)
        # The phylum-level Ascomycota node carries no numeric taxid here:
        # the id previously used (4890) belongs to Saccharomycotina, and no
        # verified replacement taxid is available offline.
        # TAX_4894 was previously mislabelled "Family Saccharomycetaceae"
        # (that role belongs to 4893); the unknown id is no longer asserted.
        fungal_taxa = [
            ("TAX_4751", "Kingdom", "Fungi"),
            ("TAX_Ascomycota", "Phylum", "Ascomycota"),
            ("TAX_5204", "Phylum", "Basidiomycota"),
            ("TAX_4890", "Subphylum", "Saccharomycotina"),
            ("TAX_147538", "Subphylum", "Agaricomycotina"),
            ("TAX_4891", "Class", "Saccharomycetes"),
            ("TAX_147539", "Class", "Agaricomycetes"),
            ("TAX_4892", "Order", "Saccharomycetales"),
            ("TAX_4893", "Family", "Saccharomycetaceae"),
            ("TAX_4930", "Genus", "Saccharomyces"),
            ("TAX_4932", "Species", "Saccharomyces cerevisiae"),
            ("TAX_4895", "Family", "Dipodascaceae"),
            ("TAX_27318", "Genus", "Yarrowia"),
            ("TAX_4952", "Species", "Yarrowia lipolytica"),
            ("TAX_4896", "Genus", "Kluyveromyces"),
            ("TAX_4911", "Species", "Kluyveromyces marxianus"),
            ("TAX_5480", "Family", "Trichocomaceae"),
            ("TAX_5079", "Genus", "Penicillium"),
            ("TAX_5062", "Genus", "Aspergillus"),
            # A. nidulans taxid unified with build_dev_kg.py: 162425
            ("TAX_162425", "Species", "Aspergillus nidulans"),
            ("TAX_5334", "Species", "Schizophyllum commune"),
            ("TAX_5346", "Species", "Coprinopsis cinerea"),
        ]
        for tax_id, rank, name in fungal_taxa:
            self.kg.add_node(tax_id, "Taxonomy", name, {"rank": rank}, species=name)
            self.counters["Taxonomy"] += 1

        # Parent relationships
        parent_map = {
            "TAX_Ascomycota": "TAX_4751", "TAX_5204": "TAX_4751",
            "TAX_4890": "TAX_Ascomycota",
            "TAX_4891": "TAX_4890", "TAX_4892": "TAX_4891",
            "TAX_4893": "TAX_4892",
            "TAX_4930": "TAX_4893", "TAX_4932": "TAX_4930",
        }
        for child, parent in parent_map.items():
            self.kg.add_relationship(child, parent, "PARENT_TAXON")
            self.counters["PARENT_TAXON"] += 1

    def populate_from_master_dataset(self):
        """Populate from our curated TPS dataset"""
        print("\nPopulating from Master TPS Dataset...")
        master_csv = f"{ROOT}/data/master_dataset/master_labels.csv"
        if not os.path.exists(master_csv):
            print("  Master dataset not found!")
            return

        with open(master_csv) as f:
            reader = csv.reader(f)
            next(reader)
            for row in reader:
                uniprot_id, product, ttype, smiles, source, name = row[:6]

                # Protein node
                prot_id = f"PROT_{uniprot_id}"
                self.kg.add_node(prot_id, "Protein", name or uniprot_id,
                                 {"uniprot_id": uniprot_id, "sequence_source": source})
                self.counters["Protein"] += 1

                # Product node
                if product:
                    prod_id = f"PROD_{hashlib.md5(product.encode()).hexdigest()[:12]}"
                    self.kg.add_node(prod_id, "Product", product,
                                     {"smiles": smiles if smiles else None})
                    self.kg.add_relationship(prot_id, prod_id, "PRODUCES",
                                             {"source": source})
                    self.counters["Product"] += 1
                    self.counters["PRODUCES"] += 1

                # Enzyme class
                if ttype:
                    ec_id = f"ENZCLASS_{ttype}"
                    ec_names = {'tri': 'Triterpene Synthase', 'sesq': 'Sesquiterpene Synthase',
                                'mono': 'Monoterpene Synthase', 'di': 'Diterpene Synthase',
                                'tetra': 'Tetraterpene Synthase', 'pt': 'Prenyltransferase'}
                    self.kg.add_node(ec_id, "Enzyme_Class", ec_names.get(ttype, ttype),
                                     {"class_name": ttype})
                    self.kg.add_relationship(prot_id, ec_id, "CLASSIFIED_AS")
                    self.counters["Enzyme_Class"] += 1
                    self.counters["CLASSIFIED_AS"] += 1

        self.kg.commit()
        print(f"  Added {self.counters['Protein']} proteins, {self.counters['Product']} products")

    def populate_from_curated_pfam_dict(self):
        """Populate domain nodes from a small hand-curated Pfam dictionary.

        This is NOT a live Pfam/InterPro query and not a Pfam-A scan: the six
        domain entries below are hardcoded from literature knowledge. The
        method is named accordingly so downstream users do not mistake it for
        a database-backed annotation step.
        """
        print("\nPopulating Pfam domains (curated dictionary, not a live Pfam query)...")
        pfam_data = {
            "PF01397": {"name": "Terpene_synth_N", "desc": "Terpene synthase N-terminal domain"},
            "PF03936": {"name": "Terpene_synth_C", "desc": "Terpene synthase metal-binding domain"},
            "PF13243": {"name": "SQHop_cyclase_C", "desc": "Squalene-hopene cyclase C-terminal"},
            "PF19086": {"name": "Terpene_synth_metal", "desc": "Diterpene synthase metal-binding"},
            "PF00494": {"name": "SQS_PSY", "desc": "Squalene/phytoene synthase"},
            "PF05834": {"name": "Lycopene_cycl", "desc": "Lycopene cyclase"},
        }
        for pfam_id, info in pfam_data.items():
            dom_id = f"DOM_{pfam_id}"
            self.kg.add_node(dom_id, "Domain", info["name"],
                             {"pfam_id": pfam_id, "description": info["desc"]})
            self.counters["Domain"] += 1

            go_term = None
            if pfam_id == "PF01397": go_term = "GO:0010333"
            elif pfam_id == "PF03936": go_term = "GO:0016829"
            elif pfam_id == "PF13243": go_term = "GO:0016866"
            if go_term:
                self.kg.add_node(f"GO_{go_term}", "GO_Term", go_term.split(":")[1],
                                 {"go_id": go_term})
                self.kg.add_relationship(dom_id, f"GO_{go_term}", "HAS_FUNCTION")
                self.counters["GO_Term"] += 1
                self.counters["HAS_FUNCTION"] += 1

    def populate_from_marts_db(self):
        """Populate MARTS-DB reaction mechanisms"""
        print("\nPopulating MARTS-DB reactions...")
        reactions_csv = f"{ROOT}/data/marts_db/reactions.csv"
        if not os.path.exists(reactions_csv):
            print("  MARTS-DB not found!")
            return

        with open(reactions_csv) as f:
            reader = csv.reader(f)
            header = next(reader)
            cols = {h.strip().replace('﻿', ''): i for i, h in enumerate(header)}

            for row in reader:
                uid = row[cols.get("Uniprot_ID", 0)]
                prod_name = row[cols.get("Product_name", 14)]
                sub_name = row[cols.get("Substrate_name", 9)]
                marts_eid = row[cols.get("Enzyme_marts_ID", 0)]
                rxn_type = row[cols.get("Type", 7)]
                has_mech = row[cols.get("Reaction_has_mechanism", 19)]

                if uid and prod_name:
                    # Link to existing protein node
                    prot_id = f"PROT_{uid}"
                    # Add reaction
                    rxn_id = f"RXN_{hashlib.md5(f'{uid}_{prod_name}'.encode()).hexdigest()[:12]}"
                    self.kg.add_node(rxn_id, "Reaction", f"{sub_name} → {prod_name}",
                                     {"marts_enzyme_id": marts_eid, "has_mechanism": has_mech, "tps_type": rxn_type})
                    self.kg.add_relationship(prot_id, rxn_id, "CATALYZES")
                    self.counters["Reaction"] += 1
                    self.counters["CATALYZES"] += 1

                    # Substrate
                    if sub_name:
                        sub_id = f"SUB_{hashlib.md5(sub_name.encode()).hexdigest()[:12]}"
                        self.kg.add_node(sub_id, "Substrate", sub_name)
                        self.kg.add_relationship(prot_id, sub_id, "CONSUMES")
                        self.counters["Substrate"] += 1
                        self.counters["CONSUMES"] += 1

    def populate_terpene_pathways(self):
        """Add standard terpene biosynthesis pathways"""
        print("\nPopulating terpene pathways...")
        pathways = {
            "PATH_map00900": {"name": "Terpenoid backbone biosynthesis", "category": "Metabolism"},
            "PATH_map00902": {"name": "Monoterpenoid biosynthesis", "category": "Metabolism"},
            "PATH_map00909": {"name": "Sesquiterpenoid biosynthesis", "category": "Metabolism"},
            "PATH_map00904": {"name": "Diterpenoid biosynthesis", "category": "Metabolism"},
            "PATH_map00901": {"name": "Triterpenoid biosynthesis", "category": "Metabolism"},
            "PATH_map00906": {"name": "Carotenoid biosynthesis", "category": "Metabolism"},
            "PATH_map00100": {"name": "Sterol biosynthesis", "category": "Metabolism"},
        }
        for pid, info in pathways.items():
            self.kg.add_node(pid, "Pathway", info["name"],
                             {"kegg_id": pid.split("_")[1], "category": info["category"]})
            self.counters["Pathway"] += 1

    def populate_compound_classification(self):
        """Add terpene scaffold classification"""
        print("\nPopulating compound classification...")
        scaffolds = [
            ("CCLASS_acyclic", "Acyclic", 0, None),
            ("CCLASS_monocyclic", "Monocyclic", 1, "CCLASS_acyclic"),
            ("CCLASS_bicyclic", "Bicyclic", 2, "CCLASS_monocyclic"),
            ("CCLASS_tricyclic", "Tricyclic", 3, "CCLASS_bicyclic"),
            ("CCLASS_tetracyclic", "Tetracyclic", 4, "CCLASS_tricyclic"),
            ("CCLASS_pentacyclic", "Pentacyclic", 5, "CCLASS_tetracyclic"),
            ("CCLASS_lanostane", "Lanostane", 4, "CCLASS_tetracyclic"),
            ("CCLASS_cycloartane", "Cycloartane", 4, "CCLASS_tetracyclic"),
            ("CCLASS_oleanane", "Oleanane", 5, "CCLASS_pentacyclic"),
            ("CCLASS_lupane", "Lupane", 5, "CCLASS_pentacyclic"),
            ("CCLASS_hopane", "Hopane", 5, "CCLASS_pentacyclic"),
        ]
        for cid, name, rings, parent in scaffolds:
            self.kg.add_node(cid, "Compound_Class", name,
                             {"ring_count": rings, "parent": parent})
            self.counters["Compound_Class"] += 1
            if parent:
                self.kg.add_relationship(cid, parent, "IS_A")
                self.counters["IS_A"] += 1

    def run_all(self):
        """Run full population pipeline"""
        print("=" * 60)
        print("  FUNGAL DIGITAL CELL — Knowledge Graph Population")
        print("=" * 60)
        t0 = time.time()

        self.populate_taxonomy()
        self.populate_from_master_dataset()
        self.populate_from_curated_pfam_dict()
        self.populate_from_marts_db()
        self.populate_terpene_pathways()
        self.populate_compound_classification()
        self.kg.commit()

        stats = self.kg.get_stats()
        print(f"\n{'='*60}")
        print(f"  KNOWLEDGE GRAPH CONSTRUCTED")
        print(f"{'='*60}")
        print(f"  Total nodes:       {stats['total_nodes']:,}")
        print(f"  Total relationships: {stats['total_relationships']:,}")
        print(f"  Node types:        {stats['node_types']}")
        print(f"  Relationship types: {stats['relationship_types']}")
        print(f"\n  Node distribution:")
        for nt, count in sorted(stats['node_type_distribution'].items(), key=lambda x: -x[1])[:15]:
            print(f"    {nt:<25}: {count:>8,}")
        print(f"\n  Time: {time.time()-t0:.0f}s")
        print(f"  Database: {self.kg.db_path}")
        return stats

# ═══════════════════════════════════════════════════════════════
# AI QUERY INTERFACE
# ═══════════════════════════════════════════════════════════════
class AIQueryInterface:
    def __init__(self, kg):
        self.kg = kg

    def query_knowledge_graph(self, question):
        """Answer natural language questions about the fungal KG"""
        q = question.lower()
        c = self.kg.conn.cursor()

        # Pattern: "how many proteins"  "what products does X make"
        if "how many" in q and "protein" in q:
            n = c.execute("SELECT COUNT(*) FROM nodes WHERE node_type='Protein'").fetchone()[0]
            return f"The knowledge graph contains {n:,} annotated fungal proteins."

        elif "how many" in q and "node" in q:
            stats = self.kg.get_stats()
            return f"Total: {stats['total_nodes']:,} nodes, {stats['total_relationships']:,} relationships, covering {stats['node_types']} entity types."

        elif "product" in q and "lanosterol" in q:
            rows = c.execute("""
                SELECT n.label, COUNT(*) FROM relationships r
                JOIN nodes n ON r.source_id = n.node_id
                JOIN nodes n2 ON r.target_id = n2.node_id
                WHERE n2.label LIKE '%lanosterol%' AND r.rel_type = 'PRODUCES'
                GROUP BY n.label
            """).fetchall()
            result = f"Proteins producing lanosterol:\n"
            for name, count in rows:
                result += f"  - {name}\n"
            return result

        elif "triterpene" in q or "triterpenoid" in q:
            n_prots = c.execute("""SELECT COUNT(*) FROM relationships r
                JOIN nodes n ON r.target_id = n.node_id
                WHERE n.label = 'Triterpene Synthase' AND r.rel_type='CLASSIFIED_AS'""").fetchone()[0]
            n_prods = c.execute("""SELECT n2.label, COUNT(*) FROM relationships r
                JOIN nodes n ON r.source_id = n.node_id
                JOIN nodes n2 ON r.target_id = n2.node_id
                WHERE n.node_type='Protein' AND n2.node_type='Product'
                AND r.rel_type='PRODUCES'
                GROUP BY n2.label ORDER BY COUNT(*) DESC LIMIT 10""").fetchall()
            result = f"Triterpene Synthases: {n_prots} proteins\nTop products:\n"
            for prod, count in n_prods:
                result += f"  - {prod}: {count}\n"
            return result

        elif "domain" in q or "pfam" in q:
            rows = c.execute("""SELECT n.label, COUNT(*) as cnt FROM relationships r
                JOIN nodes n ON r.target_id = n.node_id
                WHERE n.node_type='Domain' AND r.rel_type='HAS_DOMAIN'
                GROUP BY n.label ORDER BY cnt DESC""").fetchall()
            result = "Pfam domain distribution:\n"
            for name, cnt in rows:
                result += f"  - {name}: {cnt} proteins\n"
            return result

        elif "pathway" in q:
            rows = c.execute("SELECT label FROM nodes WHERE node_type='Pathway'").fetchall()
            result = "Terpene biosynthesis pathways:\n"
            for (name,) in rows:
                result += f"  - {name}\n"
            return result

        elif "stat" in q or "summary" in q:
            stats = self.kg.get_stats()
            return json.dumps(stats, indent=2, ensure_ascii=False)

        else:
            return self._fallback_query(q)

    def _fallback_query(self, question):
        """General query fallback"""
        c = self.kg.conn.cursor()
        # Search for matching labels
        words = question.lower().split()
        results = []
        for word in words[:5]:
            rows = c.execute("""SELECT node_type, label FROM nodes
                WHERE label LIKE ? LIMIT 5""", (f"%{word}%",)).fetchall()
            results.extend(rows)

        if results:
            response = "Found matching entities:\n"
            for ntype, label in results[:15]:
                response += f"  [{ntype}] {label}\n"
            return response

        stats = self.kg.get_stats()
        return (f"I can help you explore the fungal digital cell knowledge graph.\n"
                f"Current scope: {stats['total_nodes']:,} nodes, {stats['total_relationships']:,} relationships.\n"
                f"Try asking about: proteins, products, pathways, domains, or specific enzymes.")

# ═══════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════
if __name__ == '__main__':
    kg = KnowledgeGraph()
    pop = KGPopulator(kg)
    stats = pop.run_all()

    # Save ontology design
    with open(f"{DC_DIR}/ontology.json", 'w') as f:
        json.dump(ONTOLOGY, f, indent=2, ensure_ascii=False)

    print(f"\n✅ Fungal Digital Cell ready!")
    print(f"   KG Database: {kg.db_path}")
    print(f"   Ontology: {DC_DIR}/ontology.json")

    # Test AI queries
    ai = AIQueryInterface(kg)
    test_questions = [
        "How many proteins are in the knowledge graph?",
        "Tell me about triterpene products",
        "Show domain distribution",
        "What pathways are available?",
        "Show statistics summary",
    ]
    print(f"\n{'='*60}")
    print(f"  AI QUERY TEST")
    print(f"{'='*60}")
    for q in test_questions:
        print(f"\nQ: {q}")
        print(f"A: {ai.query_knowledge_graph(q)[:300]}")

    kg.close()

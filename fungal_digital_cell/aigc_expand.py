#!/usr/bin/env python3
"""
AIGC Pipeline — Automated Fungal Knowledge Graph Expansion
===========================================================
Harvests fungal protein records from the UniProt REST API and writes them to
a local knowledge graph. Target: fungal secondary metabolites, enzymes,
pathways, developmental genes.

LLM STATUS (honest note)
------------------------
Despite the pipeline name, NO LLM is used at runtime: the llm_extract()
function below is dead code (it is never called), and the Ollama endpoint
constants are unused placeholders. All extracted fields come from the UniProt
entry payload (extract_from_uniprot_entry). AIGC/LLM extraction has not been
wired up.
"""
import os, sys, json, sqlite3, time, re, hashlib, csv, urllib.request, urllib.parse
from collections import defaultdict, Counter
from datetime import datetime

DC_DIR = os.environ.get("IMPFD_DC_DIR", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
os.makedirs(DC_DIR, exist_ok=True)

OLLAMA_URL = "http://localhost:11434/api/generate"
OLLAMA_MODEL = "qwen2.5:7b"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"

# ═══════════════════════════════════════════════════════════════
# FUNGAL KNOWLEDGE CATEGORIES FOR EXPANSION
# ═══════════════════════════════════════════════════════════════
EXPANSION_CATEGORIES = {
    # ── Secondary Metabolite Biosynthesis ──
    "polyketide_synthase": {
        "query": "(polyketide synthase OR PKS) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Polyketide biosynthesis",
        "go_terms": ["GO:0030639", "GO:0016219"]
    },
    "nonribosomal_peptide": {
        "query": "(nonribosomal peptide synthetase OR NRPS) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "NRPS biosynthesis",
        "go_terms": ["GO:0044550"]
    },
    "alkaloid_biosynthesis": {
        "query": "(alkaloid biosynthesis) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Alkaloid biosynthesis",
        "go_terms": ["GO:0009820"]
    },
    "cytochrome_p450": {
        "query": "(cytochrome P450) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Cytochrome P450",
        "go_terms": ["GO:0020037", "GO:0004497"]
    },
    # ── Cell Wall & Morphology ──
    "cell_wall": {
        "query": "(cell wall organization OR glucan synthase OR chitin) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Cell wall biogenesis",
        "go_terms": ["GO:0071555", "GO:0009277"]
    },
    "cytoskeleton": {
        "query": "(actin OR tubulin OR microtubule OR septin) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Cytoskeleton",
        "go_terms": ["GO:0007010", "GO:0000226"]
    },
    # ── Signaling ──
    "kinase_signaling": {
        "query": "(protein kinase) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Kinase signaling",
        "go_terms": ["GO:0004672", "GO:0006468"]
    },
    "gpcr_signaling": {
        "query": "(G-protein coupled receptor) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "GPCR signaling",
        "go_terms": ["GO:0007186"]
    },
    "transcription_factor": {
        "query": "(transcription factor) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Transcriptional regulation",
        "go_terms": ["GO:0006355", "GO:0003700"]
    },
    # ── Metabolism ──
    "carbohydrate_metabolism": {
        "query": "(glycolysis OR gluconeogenesis OR TCA cycle OR pentose phosphate) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Carbohydrate metabolism",
        "go_terms": ["GO:0005975"]
    },
    "lipid_metabolism": {
        "query": "(fatty acid biosynthesis OR lipid metabolism OR sterol biosynthesis) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Lipid metabolism",
        "go_terms": ["GO:0006629"]
    },
    "amino_acid_metabolism": {
        "query": "(amino acid biosynthesis OR amino acid metabolism) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Amino acid metabolism",
        "go_terms": ["GO:0006520"]
    },
    # ── Transport ──
    "membrane_transport": {
        "query": "(transporter OR permease OR ATPase OR channel) AND (taxonomy:Fungi) AND reviewed:true AND membrane",
        "node_type": "Protein", "category": "Membrane transport",
        "go_terms": ["GO:0055085", "GO:0006810"]
    },
    # ── DNA/RNA ──
    "dna_replication": {
        "query": "(DNA replication OR DNA repair) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "DNA replication/repair",
        "go_terms": ["GO:0006260", "GO:0006281"]
    },
    "rna_processing": {
        "query": "(RNA splicing OR transcription) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "RNA processing",
        "go_terms": ["GO:0006396", "GO:0006351"]
    },
    # ── Protein Homeostasis ──
    "protein_folding": {
        "query": "(chaperone OR protein folding OR unfolded protein response) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Protein folding/homeostasis",
        "go_terms": ["GO:0006457", "GO:0030968"]
    },
    "proteasome": {
        "query": "(proteasome OR ubiquitin OR autophagy) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Protein degradation",
        "go_terms": ["GO:0006508", "GO:0006914"]
    },
    # ── Mitochondria ──
    "mitochondria": {
        "query": "(mitochondrial OR respiration OR oxidative phosphorylation) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Mitochondrial function",
        "go_terms": ["GO:0005739", "GO:0006119"]
    },
    # ── Secretion ──
    "secretion": {
        "query": "(secretion OR ER OR golgi OR vesicle) AND (taxonomy:Fungi) AND reviewed:true",
        "node_type": "Protein", "category": "Secretion/vesicle transport",
        "go_terms": ["GO:0046903", "GO:0006886"]
    },
}

# ═══════════════════════════════════════════════════════════════
# UNIPROT HARVESTER
# ═══════════════════════════════════════════════════════════════
def fetch_uniprot_batch(query, max_results=200, batch_size=50):
    """Fetch UniProt entries via REST API"""
    headers = {"User-Agent": "FungalDC/2.0"}
    all_entries = []
    cursor = None

    while len(all_entries) < max_results:
        params = {'query': query, 'format': 'json', 'size': min(batch_size, max_results - len(all_entries))}
        url = UNIPROT_API + '?' + urllib.parse.urlencode(params)
        if cursor: url += f'&cursor={cursor}'

        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers=headers)
                with urllib.request.urlopen(req, timeout=30) as resp:
                    data = json.loads(resp.read())
                    results = data.get('results', [])
                    all_entries.extend(results)
                    link = resp.getheader('Link', '')
                    cursor_match = re.search(r'cursor=([^&>]+)', link)
                    cursor = cursor_match.group(1) if cursor_match and 'next' in link else None
                break
            except Exception as e:
                if attempt == 2:
                    print(f"    Error: {e}")
                    cursor = None
                time.sleep(1)

        if not cursor: break
        time.sleep(0.3)

    return all_entries[:max_results]

# ═══════════════════════════════════════════════════════════════
# LLM EXTRACTOR
# ═══════════════════════════════════════════════════════════════
def llm_extract(text, entity_type):
    """Dead code: intended Ollama LLM extraction, never called (not wired up).

    Kept only as a placeholder; the pipeline currently uses
    extract_from_uniprot_entry() exclusively.
    """
    prompt = f"""Extract structured information from this UniProt protein entry. Return ONLY valid JSON, no explanation.

Entity type to extract: {entity_type}

Text:
{text[:3000]}

Return JSON format:
{{"gene_name": "extracted gene symbol", "protein_name": "full protein name",
 "function": "molecular function description", "ec_numbers": ["EC X.X.X.X"],
 "pathways": ["pathway name"], "subcellular": "location", "organism": "species name",
 "catalytic_activity": "reaction description", "cofactors": ["cofactor names"],
 "go_biological_process": ["GO:XXXXXXX"], "go_molecular_function": ["GO:XXXXXXX"],
 "interactors": ["interacting protein names"], "substrates": ["substrate names"],
 "products": ["product names"]}}"""

    try:
        resp = requests.post(OLLAMA_URL, json={
            "model": OLLAMA_MODEL, "prompt": prompt, "stream": False,
            "options": {"temperature": 0.1, "num_predict": 500}
        }, timeout=45)
        result = resp.json().get("response", "{}")
        # Extract JSON from response
        json_match = re.search(r'\{.*\}', result, re.DOTALL)
        if json_match:
            return json.loads(json_match.group(0))
        return {}
    except Exception as e:
        return {}

def extract_from_uniprot_entry(entry):
    """Extract structured data from a UniProt JSON entry without LLM (faster)"""
    info = {
        "uniprot_id": entry.get("primaryAccession", ""),
        "gene_name": "",
        "protein_name": "",
        "function": "",
        "ec_numbers": [],
        "pathways": [],
        "organism": "",
        "tax_id": "",
        "go_terms": [],
        "sequence": "",
        "length": 0,
        "subcellular": [],
        "catalytic_activities": [],
        "cofactors": [],
        "interactors": [],
        "pfam_domains": [],
    }

    # Gene name
    genes = entry.get("genes", [])
    if genes:
        info["gene_name"] = genes[0].get("geneName", {}).get("value", "")

    # Protein name
    pd = entry.get("proteinDescription", {})
    rec_name = pd.get("recommendedName", {}).get("fullName", {}).get("value", "")
    sub_names = [s.get("fullName", {}).get("value", "") for s in pd.get("submissionNames", [])]
    info["protein_name"] = rec_name or (sub_names[0] if sub_names else "")

    # Function from comments
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            texts = [t.get("value", "") for t in comment.get("texts", [])]
            info["function"] = " ".join(texts)[:500]
        elif comment.get("commentType") == "CATALYTIC_ACTIVITY":
            reaction = comment.get("reaction", {}).get("name", "")
            if reaction: info["catalytic_activities"].append(reaction)
        elif comment.get("commentType") == "COFACTOR":
            for cof in comment.get("cofactors", []):
                name = cof.get("name", "")
                if name: info["cofactors"].append(name)
        elif comment.get("commentType") == "PATHWAY":
            for pw in comment.get("pathways", []):
                info["pathways"].append(pw)
        elif comment.get("commentType") == "SUBCELLULAR_LOCATION":
            for loc in comment.get("subcellularLocations", []):
                loc_name = loc.get("location", {}).get("value", "")
                if loc_name: info["subcellular"].append(loc_name)
        elif comment.get("commentType") == "INTERACTION":
            for itx in comment.get("interactions", []):
                i1 = itx.get("interactantOne", {}).get("uniProtKBAccession", "")
                i2 = itx.get("interactantTwo", {}).get("uniProtKBAccession", "")
                if i1 and i2: info["interactors"].extend([i1, i2])

    # EC numbers
    pd_ec = pd.get("recommendedName", {}).get("ecNumbers", [])
    info["ec_numbers"] = [ec.get("value", "") for ec in pd_ec]

    # GO terms
    for ref in entry.get("uniProtKBCrossReferences", []):
        db = ref.get("database", "")
        if db == "GO":
            go_id = ref.get("id", "")
            info["go_terms"].append(go_id)
        elif db == "Pfam":
            pfam_id = ref.get("id", "")
            info["pfam_domains"].append(pfam_id)

    # Organism
    org = entry.get("organism", {})
    info["organism"] = org.get("scientificName", "")
    info["tax_id"] = str(org.get("taxonId", ""))

    # Sequence
    seq_data = entry.get("sequence", {})
    info["sequence"] = seq_data.get("value", "")
    info["length"] = seq_data.get("length", 0)

    return info

# ═══════════════════════════════════════════════════════════════
# KNOWLEDGE GRAPH BUILDER
# ═══════════════════════════════════════════════════════════════
class FungalKG:
    def __init__(self, db_path=f"{DC_DIR}/fungal_full_kg.db"):
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA journal_mode=WAL")
        self.conn.execute("PRAGMA synchronous=OFF")
        self._create_schema()
        self.stats = Counter()

    def _create_schema(self):
        c = self.conn.cursor()
        c.execute("""CREATE TABLE IF NOT EXISTS nodes (
            node_id TEXT PRIMARY KEY, node_type TEXT, label TEXT,
            species TEXT, category TEXT, properties JSON)""")
        c.execute("""CREATE TABLE IF NOT EXISTS edges (
            id INTEGER PRIMARY KEY AUTOINCREMENT, source_id TEXT, target_id TEXT,
            rel_type TEXT, properties JSON)""")
        for idx in ["node_type", "species", "category"]:
            c.execute(f"CREATE INDEX IF NOT EXISTS idx_{idx} ON nodes({idx})")
        c.execute("CREATE INDEX IF NOT EXISTS idx_edge_src ON edges(source_id)")
        c.execute("CREATE INDEX IF NOT EXISTS idx_edge_type ON edges(rel_type)")
        self.conn.commit()

    def add_node(self, nid, ntype, label, species="Fungi", category="", props=None):
        self.conn.execute("INSERT OR REPLACE INTO nodes VALUES(?,?,?,?,?,?)",
                          (nid, ntype, label[:500], species, category,
                           json.dumps(props or {}, ensure_ascii=False)))
        self.stats[ntype] += 1

    def add_edge(self, src, tgt, rtype, props=None):
        self.conn.execute("INSERT INTO edges(source_id,target_id,rel_type,properties) VALUES(?,?,?,?)",
                          (src, tgt, rtype, json.dumps(props or {}, ensure_ascii=False)))
        self.stats[rtype] += 1

    def commit(self): self.conn.commit()

    def get_stats(self):
        c = self.conn.cursor()
        nodes = dict(c.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        edges = dict(c.execute("SELECT rel_type, COUNT(*) FROM edges GROUP BY rel_type").fetchall())
        return {"total_nodes": sum(nodes.values()), "total_edges": sum(edges.values()),
                "node_types": len(nodes), "edge_types": len(edges),
                "node_dist": nodes, "edge_dist": edges}

    def close(self): self.conn.commit(); self.conn.close()

# ═══════════════════════════════════════════════════════════════
# MAIN EXPANSION PIPELINE
# ═══════════════════════════════════════════════════════════════
def expand_knowledge_graph(max_per_category=50):
    """Main expansion loop"""
    kg = FungalKG()
    total_added = 0
    all_entries = {}

    print("=" * 60)
    print("  🍄 AIGC FUNGAL KNOWLEDGE GRAPH EXPANSION")
    print("=" * 60)
    print(f"  Categories: {len(EXPANSION_CATEGORIES)}")
    print(f"  Max per category: {max_per_category}")
    print()

    for cat_name, cat_info in EXPANSION_CATEGORIES.items():
        query = cat_info["query"]
        category = cat_info["category"]
        print(f"[{cat_name}] {category}")
        print(f"  Query: {query[:80]}...")

        try:
            entries = fetch_uniprot_batch(query, max_results=max_per_category)
            print(f"  Fetched: {len(entries)} entries")
        except Exception as e:
            print(f"  ❌ Fetch failed: {e}")
            continue

        for entry in entries:
            info = extract_from_uniprot_entry(entry)
            uid = info["uniprot_id"]
            if not uid: continue
            if uid in all_entries:
                # Update category
                all_entries[uid]["categories"].append(category)
                continue

            info["categories"] = [category]
            all_entries[uid] = info

            # ── Add Protein node ──
            prot_id = f"PROT_{uid}"
            gene_name = info["gene_name"] or uid
            species_name = info["organism"][:100] if info["organism"] else "Fungi"
            kg.add_node(prot_id, "Protein", gene_name, species=species_name,
                        category=category, props={
                            "uniprot_id": uid,
                            "protein_name": info["protein_name"][:300],
                            "function": info["function"][:500],
                            "length": info["length"],
                            "ec_numbers": info["ec_numbers"],
                            "go_terms": info["go_terms"],
                        })
            total_added += 1

            # ── Add Gene node ──
            if info["gene_name"]:
                gene_id = f"GENE_{uid}"
                kg.add_node(gene_id, "Gene", info["gene_name"],
                            species=species_name, category=category,
                            props={"uniprot_id": uid})
                kg.add_edge(gene_id, prot_id, "ENCODES")

            # ── EC Numbers ──
            for ec in info["ec_numbers"]:
                ec_id = f"EC_{ec}"
                kg.add_node(ec_id, "EC_Number", ec, species="Fungi",
                            category="Enzyme classification", props={"ec_number": ec})
                kg.add_edge(prot_id, ec_id, "HAS_EC")

            # ── GO Terms ──
            for go in info["go_terms"][:10]:
                go_id = f"GO_{go}"
                kg.add_node(go_id, "GO_Term", go, species="Fungi",
                            category="Gene Ontology", props={"go_id": go})
                kg.add_edge(prot_id, go_id, "HAS_GO")

            # ── Pfam Domains ──
            for pfam in info["pfam_domains"][:5]:
                pf_id = f"DOM_{pfam}"
                kg.add_node(pf_id, "Domain", pfam, species="Fungi",
                            category="Protein domain", props={"pfam_id": pfam})
                kg.add_edge(prot_id, pf_id, "HAS_DOMAIN")

            # ── Subcellular Location ──
            for loc in info["subcellular"][:3]:
                loc_id = f"LOC_{hashlib.md5(loc.encode()).hexdigest()[:12]}"
                kg.add_node(loc_id, "Cellular_Component", loc, species="Fungi",
                            category="Subcellular location")
                kg.add_edge(prot_id, loc_id, "LOCATED_IN")

            # ── Pathway ──
            for pw in info["pathways"][:5]:
                pw_id = f"PATH_{hashlib.md5(pw.encode()).hexdigest()[:12]}"
                kg.add_node(pw_id, "Pathway", pw[:200], species="Fungi",
                            category="Metabolic pathway")
                kg.add_edge(prot_id, pw_id, "PARTICIPATES_IN")

            # ── Species ──
            if info["tax_id"]:
                tax_id = f"TAX_{info['tax_id']}"
                kg.add_node(tax_id, "Taxonomy", species_name, species=species_name,
                            category="Taxonomy", props={"tax_id": info["tax_id"]})

            # ── Catalytic Activity → Metabolite ──
            for act in info["catalytic_activities"][:3]:
                rxn_id = f"RXN_{hashlib.md5(act.encode()).hexdigest()[:12]}"
                kg.add_node(rxn_id, "Reaction", act[:300], species=species_name,
                            category="Biochemical reaction", props={"equation": act})
                kg.add_edge(prot_id, rxn_id, "CATALYZES")

        kg.commit()
        # Report actual row counts from the database rather than the number of
        # INSERT OR REPLACE calls (which also counts overwritten duplicates).
        s_now = kg.get_stats()
        print(f"  ✅ Processed {total_added} new UniProt entries so far "
              f"(KG now: {s_now['total_nodes']:,} nodes, {s_now['total_edges']:,} edges)")

    # ── Final Stats ──
    s = kg.get_stats()
    # Actual number of Protein rows in the DB (not the in-run counter)
    n_prot_db = kg.conn.execute(
        "SELECT COUNT(*) FROM nodes WHERE node_type='Protein'").fetchone()[0]
    print(f"\n{'='*60}")
    print(f"  EXPANSION COMPLETE")
    print(f"{'='*60}")
    print(f"  New entries processed this run: {total_added:,}")
    print(f"  Protein nodes in DB:            {n_prot_db:,}")
    print(f"  Total nodes:      {s['total_nodes']:,}")
    print(f"  Total edges:      {s['total_edges']:,}")
    print(f"  Node types:       {s['node_types']}")
    print(f"  Edge types:       {s['edge_types']}")
    print(f"\n  Node distribution:")
    for nt, cnt in sorted(s['node_dist'].items(), key=lambda x: -x[1]):
        print(f"    {nt:<25}: {cnt:>8,}")

    kg.close()
    return s

if __name__ == '__main__':
    import requests  # Import here to avoid crash if missing
    expand_knowledge_graph(max_per_category=50)

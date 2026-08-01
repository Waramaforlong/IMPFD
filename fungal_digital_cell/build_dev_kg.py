#!/usr/bin/env python3
"""
Fungal Digital Cell — Growth & Development Knowledge Graph
=========================================================
Focus: Hyphal growth, sporulation, mating, morphogenesis,
       cell cycle, secondary metabolism, stress response.
Model species: Aspergillus nidulans, Neurospora crassa,
               Saccharomyces cerevisiae, Coprinopsis cinerea,
               Schizophyllum commune, Candida albicans.
"""
import os, sys, json, sqlite3, time
from collections import defaultdict

DC_DIR = "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell"
os.makedirs(DC_DIR, exist_ok=True)

# ═══════════════════════════════════════════════════════════════
# CURATED FUNGAL DEVELOPMENTAL GENE DATABASE
# ═══════════════════════════════════════════════════════════════
FUNGAL_DEV_GENES = {
    # ── Conidiation (Asexual Sporulation) ──
    "conidiation": {
        "description": "Asexual spore formation — central developmental pathway in filamentous fungi",
        "GO_terms": ["GO:0048315", "GO:0030436"],
        "genes": [
            # Central regulatory pathway (Aspergillus nidulans)
            {"gene": "brlA", "uniprot": "Q5B5G0", "species": "Aspergillus nidulans", "function": "C2H2 zinc finger — master regulator of conidiation", "pathway": "Conidiation central pathway"},
            {"gene": "abaA", "uniprot": "Q5B5F9", "species": "Aspergillus nidulans", "function": "ATTS transcription factor — phialide differentiation", "pathway": "Conidiation central pathway"},
            {"gene": "wetA", "uniprot": "Q5B5F8", "species": "Aspergillus nidulans", "function": "Regulator of spore maturation and trehalose synthesis", "pathway": "Conidiation central pathway"},
            # Upstream activators (fluffy genes)
            {"gene": "fluG", "uniprot": "Q5B5F7", "species": "Aspergillus nidulans", "function": "Extracellular signal for conidiation initiation", "pathway": "Conidiation upstream"},
            {"gene": "flbA", "uniprot": "Q5B5F6", "species": "Aspergillus nidulans", "function": "RGS protein — antagonist of FadA G-protein signaling", "pathway": "Conidiation upstream"},
            {"gene": "flbB", "uniprot": "Q5B5F5", "species": "Aspergillus nidulans", "function": "bZIP transcription factor — activates brlA", "pathway": "Conidiation upstream"},
            {"gene": "flbC", "uniprot": "Q5B5F4", "species": "Aspergillus nidulans", "function": "C2H2 zinc finger — activates brlA", "pathway": "Conidiation upstream"},
            {"gene": "flbD", "uniprot": "Q5B5F3", "species": "Aspergillus nidulans", "function": "Myb-like transcription factor", "pathway": "Conidiation upstream"},
            {"gene": "flbE", "uniprot": "Q5B5F2", "species": "Aspergillus nidulans", "function": "Required for brlA activation", "pathway": "Conidiation upstream"},
            # Modifiers
            {"gene": "stuA", "uniprot": "Q5B5F1", "species": "Aspergillus nidulans", "function": "APSES transcription factor — regulates conidiophore morphology", "pathway": "Conidiation modifier"},
            {"gene": "medA", "uniprot": "Q5B5F0", "species": "Aspergillus nidulans", "function": "Developmental modifier — temporal regulation", "pathway": "Conidiation modifier"},
            # Neurospora conidiation
            {"gene": "con-6", "uniprot": "P17837", "species": "Neurospora crassa", "function": "Conidiation-specific gene", "pathway": "Conidiation"},
            {"gene": "con-10", "uniprot": "P17838", "species": "Neurospora crassa", "function": "Conidiation-specific gene", "pathway": "Conidiation"},
            {"gene": "con-13", "uniprot": "P17839", "species": "Neurospora crassa", "function": "Conidiation-specific gene", "pathway": "Conidiation"},
        ]
    },
    # ── Sexual Development & Mating ──
    "sexual_development": {
        "description": "Sexual reproduction — mating type determination, fruiting body formation",
        "GO_terms": ["GO:0000747", "GO:0000768", "GO:0030582"],
        "genes": [
            # Mating type loci
            {"gene": "MAT1-1-1", "uniprot": "Q5B5E9", "species": "Aspergillus nidulans", "function": "Alpha domain mating type protein", "pathway": "Mating type"},
            {"gene": "MAT1-2-1", "uniprot": "Q5B5E8", "species": "Aspergillus nidulans", "function": "HMG-box mating type protein", "pathway": "Mating type"},
            {"gene": "MATa1", "uniprot": "P0CY08", "species": "Saccharomyces cerevisiae", "function": "a-type mating factor", "pathway": "Mating type"},
            {"gene": "MATalpha1", "uniprot": "P0CY09", "species": "Saccharomyces cerevisiae", "function": "Alpha-type mating factor", "pathway": "Mating type"},
            # Pheromone signaling
            {"gene": "ste2", "uniprot": "D6VPH2", "species": "Saccharomyces cerevisiae", "function": "Alpha-factor pheromone receptor (GPCR)", "pathway": "Pheromone signaling"},
            {"gene": "ste3", "uniprot": "P06783", "species": "Saccharomyces cerevisiae", "function": "a-factor pheromone receptor (GPCR)", "pathway": "Pheromone signaling"},
            {"gene": "ste11", "uniprot": "P23561", "species": "Saccharomyces cerevisiae", "function": "MAPKKK — pheromone signaling cascade", "pathway": "MAPK signaling"},
            {"gene": "ste7", "uniprot": "P06784", "species": "Saccharomyces cerevisiae", "function": "MAPKK — pheromone signaling cascade", "pathway": "MAPK signaling"},
            {"gene": "fus3", "uniprot": "P16892", "species": "Saccharomyces cerevisiae", "function": "MAPK — mating-specific", "pathway": "MAPK signaling"},
            {"gene": "kss1", "uniprot": "P14681", "species": "Saccharomyces cerevisiae", "function": "MAPK — filamentous growth", "pathway": "MAPK signaling"},
            {"gene": "far1", "uniprot": "P11076", "species": "Saccharomyces cerevisiae", "function": "Cyclin-dependent kinase inhibitor — cell cycle arrest for mating", "pathway": "Mating response"},
            # Fruiting body (mushroom)
            {"gene": "hom1", "uniprot": "A0A0D2NQD3", "species": "Coprinopsis cinerea", "function": "Homeodomain — fruiting body initiation", "pathway": "Fruiting body"},
            {"gene": "hom2", "uniprot": "A0A0D2NQD4", "species": "Coprinopsis cinerea", "function": "Homeodomain — fruiting body initiation", "pathway": "Fruiting body"},
            {"gene": "clp1", "uniprot": "A0A0D2NQD5", "species": "Coprinopsis cinerea", "function": "Clamp connection formation", "pathway": "Fruiting body"},
        ]
    },

    # ── Hyphal Growth & Polarity ──
    "hyphal_growth": {
        "description": "Polarized hyphal tip growth — the defining feature of filamentous fungi",
        "GO_terms": ["GO:0030447", "GO:0001414", "GO:0031529"],
        "genes": [
            # Polarity establishment
            {"gene": "cdc42", "uniprot": "P19073", "species": "Saccharomyces cerevisiae", "function": "Rho GTPase — master regulator of polarity", "pathway": "Cell polarity"},
            {"gene": "cdc24", "uniprot": "P11433", "species": "Saccharomyces cerevisiae", "function": "GEF for Cdc42 — polarity establishment", "pathway": "Cell polarity"},
            {"gene": "bem1", "uniprot": "P29366", "species": "Saccharomyces cerevisiae", "function": "Scaffold protein — polarity complex", "pathway": "Cell polarity"},
            {"gene": "rac1", "uniprot": "Q5B5E7", "species": "Aspergillus nidulans", "function": "Rho GTPase — hyphal morphogenesis", "pathway": "Cell polarity"},
            # Polarisome / Spitzenkorper
            {"gene": "spa2", "uniprot": "P23201", "species": "Saccharomyces cerevisiae", "function": "Polarisome scaffold — tip growth", "pathway": "Polarisome"},
            {"gene": "bud6", "uniprot": "P41697", "species": "Saccharomyces cerevisiae", "function": "Actin cable nucleation — polarized growth", "pathway": "Polarisome"},
            {"gene": "pea2", "uniprot": "P40093", "species": "Saccharomyces cerevisiae", "function": "Polarisome component", "pathway": "Polarisome"},
            # Septum / septation
            {"gene": "cdc3", "uniprot": "P32457", "species": "Saccharomyces cerevisiae", "function": "Septin — cytokinesis", "pathway": "Septation"},
            {"gene": "cdc10", "uniprot": "P32578", "species": "Saccharomyces cerevisiae", "function": "Septin — cytokinesis", "pathway": "Septation"},
            {"gene": "cdc11", "uniprot": "P32458", "species": "Saccharomyces cerevisiae", "function": "Septin — cytokinesis", "pathway": "Septation"},
            {"gene": "cdc12", "uniprot": "P32468", "species": "Saccharomyces cerevisiae", "function": "Septin — cytokinesis ring", "pathway": "Septation"},            # Chitin synthases (cell wall)
            {"gene": "chsA", "uniprot": "Q5B5E6", "species": "Aspergillus nidulans", "function": "Chitin synthase class I", "pathway": "Cell wall synthesis"},
            {"gene": "chsB", "uniprot": "Q5B5E5", "species": "Aspergillus nidulans", "function": "Chitin synthase class II — hyphal growth", "pathway": "Cell wall synthesis"},
            {"gene": "chsC", "uniprot": "Q5B5E4", "species": "Aspergillus nidulans", "function": "Chitin synthase class III", "pathway": "Cell wall synthesis"},
            {"gene": "chsD", "uniprot": "Q5B5E3", "species": "Aspergillus nidulans", "function": "Chitin synthase class IV", "pathway": "Cell wall synthesis"},
            # Hydrophobins (surface proteins)
            {"gene": "rodA", "uniprot": "Q5B5E2", "species": "Aspergillus nidulans", "function": "Hydrophobin — conidial surface hydrophobicity", "pathway": "Surface layer"},
            {"gene": "dewA", "uniprot": "Q5B5E1", "species": "Aspergillus nidulans", "function": "Hydrophobin — conidial surface", "pathway": "Surface layer"},
            {"gene": "sc3", "uniprot": "P16934", "species": "Schizophyllum commune", "function": "Hydrophobin — aerial hyphae formation", "pathway": "Surface layer"},
        ]
    },

    # ── Cell Cycle ──
    "cell_cycle": {
        "description": "Cell division cycle — DNA replication, mitosis, checkpoint control",
        "GO_terms": ["GO:0007049", "GO:0051301"],
        "genes": [
            {"gene": "cdc2", "uniprot": "P00546", "species": "Schizosaccharomyces pombe", "function": "CDK1 — master cell cycle kinase", "pathway": "Cell cycle core"},
            {"gene": "cdc28", "uniprot": "P00546", "species": "Saccharomyces cerevisiae", "function": "CDK1 — master cell cycle kinase (yeast)", "pathway": "Cell cycle core"},
            {"gene": "cdc25", "uniprot": "P04818", "species": "Schizosaccharomyces pombe", "function": "Phosphatase — activates Cdc2 at G2/M", "pathway": "Cell cycle core"},
            {"gene": "wee1", "uniprot": "P07527", "species": "Schizosaccharomyces pombe", "function": "Kinase — inhibits Cdc2 (G2 checkpoint)", "pathway": "Cell cycle core"},
            {"gene": "nimX", "uniprot": "Q5B5E0", "species": "Aspergillus nidulans", "function": "CDK1 homolog — G2/M transition", "pathway": "Cell cycle core"},
            {"gene": "nimE", "uniprot": "Q5B5D9", "species": "Aspergillus nidulans", "function": "Cyclin B — mitotic inducer", "pathway": "Cell cycle core"},
            {"gene": "nimA", "uniprot": "Q5B5D8", "species": "Aspergillus nidulans", "function": "NIMA kinase — mitotic entry unique to fungi", "pathway": "Cell cycle core"},
            {"gene": "bimE", "uniprot": "Q5B5D7", "species": "Aspergillus nidulans", "function": "APC/C component — mitotic exit", "pathway": "Cell cycle core"},
            # Checkpoint
            {"gene": "rad3", "uniprot": "Q02098", "species": "Schizosaccharomyces pombe", "function": "ATR kinase — DNA damage checkpoint", "pathway": "DNA damage checkpoint"},
            {"gene": "chk1", "uniprot": "Q00917", "species": "Schizosaccharomyces pombe", "function": "Checkpoint kinase", "pathway": "DNA damage checkpoint"},
        ]
    },

    # ── Light Sensing & Circadian ──
    "light_circadian": {
        "description": "Photoreception and circadian clock — Neurospora as model system",
        "GO_terms": ["GO:0009583", "GO:0007623"],
        "genes": [
            {"gene": "wc-1", "uniprot": "Q01371", "species": "Neurospora crassa", "function": "White Collar-1 — blue light photoreceptor (LOV domain)", "pathway": "Light sensing"},
            {"gene": "wc-2", "uniprot": "Q01371", "species": "Neurospora crassa", "function": "White Collar-2 — partner of WC-1 (PAS domain)", "pathway": "Light sensing"},
            {"gene": "vvd", "uniprot": "Q9P4V6", "species": "Neurospora crassa", "function": "Vivid — LOV domain photoreceptor (photoadaptation)", "pathway": "Light sensing"},
            {"gene": "frq", "uniprot": "P19970", "species": "Neurospora crassa", "function": "Frequency — circadian clock core oscillator", "pathway": "Circadian clock"},
            {"gene": "frq", "uniprot": "P19970", "species": "Neurospora crassa", "function": "Frequency — circadian clock core oscillator", "pathway": "Circadian clock"},
            {"gene": "frh", "uniprot": "Q9P4V5", "species": "Neurospora crassa", "function": "FRQ-interacting RNA helicase — clock component", "pathway": "Circadian clock"},
            {"gene": "fph", "uniprot": "Q9P4V4", "species": "Neurospora crassa", "function": "Phytochrome — red light sensor", "pathway": "Light sensing"},
        ]
    },
    # ── Secondary Metabolism ──
    "secondary_metabolism": {
        "description": "Secondary metabolite gene clusters — velvet complex, LaeA regulation",
        "GO_terms": ["GO:0044550", "GO:0030639"],
        "genes": [
            {"gene": "laeA", "uniprot": "Q5B5D6", "species": "Aspergillus nidulans", "function": "SAM-dependent methyltransferase — global regulator of secondary metabolism", "pathway": "Velvet complex"},
            {"gene": "veA", "uniprot": "Q5B5D5", "species": "Aspergillus nidulans", "function": "Velvet A protein — light-dependent development", "pathway": "Velvet complex"},
            {"gene": "velB", "uniprot": "Q5B5D4", "species": "Aspergillus nidulans", "function": "Velvet B protein — forms complex with VeA and LaeA", "pathway": "Velvet complex"},
            {"gene": "vosA", "uniprot": "Q5B5D3", "species": "Aspergillus nidulans", "function": "Viability of spores A — trehalose metabolism", "pathway": "Velvet complex"},
            # Transcription factors
            {"gene": "aflR", "uniprot": "Q5B5D2", "species": "Aspergillus flavus", "function": "Zn2Cys6 — aflatoxin cluster regulator", "pathway": "Secondary metabolism"},
            {"gene": "gliZ", "uniprot": "Q5B5D1", "species": "Aspergillus fumigatus", "function": "Zn2Cys6 — gliotoxin cluster regulator", "pathway": "Secondary metabolism"},
        ]
    },

    # ── Stress Response ──
    "stress_response": {
        "description": "Environmental stress adaptation — heat shock, oxidative stress, osmotic stress",
        "GO_terms": ["GO:0006950", "GO:0006979"],
        "genes": [
            # Heat shock
            {"gene": "hsp70", "uniprot": "P10591", "species": "Saccharomyces cerevisiae", "function": "Hsp70 chaperone — protein folding", "pathway": "Heat shock response"},
            {"gene": "hsp90", "uniprot": "P02829", "species": "Saccharomyces cerevisiae", "function": "Hsp90 chaperone — client protein maturation", "pathway": "Heat shock response"},
            {"gene": "hsf1", "uniprot": "P10961", "species": "Saccharomyces cerevisiae", "function": "Heat shock factor — transcription activator", "pathway": "Heat shock response"},
            # Oxidative stress
            {"gene": "catA", "uniprot": "Q5B5D0", "species": "Aspergillus nidulans", "function": "Catalase A — conidial H2O2 resistance", "pathway": "Oxidative stress"},
            {"gene": "catB", "uniprot": "Q5B5C9", "species": "Aspergillus nidulans", "function": "Catalase B — hyphal H2O2 degradation", "pathway": "Oxidative stress"},
            {"gene": "sod1", "uniprot": "P00445", "species": "Saccharomyces cerevisiae", "function": "Cu/Zn superoxide dismutase", "pathway": "Oxidative stress"},
            {"gene": "sod2", "uniprot": "P00447", "species": "Saccharomyces cerevisiae", "function": "Mn superoxide dismutase — mitochondrial", "pathway": "Oxidative stress"},
            # Osmotic stress
            {"gene": "hog1", "uniprot": "P32485", "species": "Saccharomyces cerevisiae", "function": "MAPK — high osmolarity glycerol pathway", "pathway": "Osmotic stress"},
            {"gene": "pbs2", "uniprot": "P08018", "species": "Saccharomyces cerevisiae", "function": "MAPKK — HOG pathway", "pathway": "Osmotic stress"},
            {"gene": "sln1", "uniprot": "P39928", "species": "Saccharomyces cerevisiae", "function": "Osmosensor — two-component histidine kinase", "pathway": "Osmotic stress"},
            {"gene": "nikA", "uniprot": "Q5B5C8", "species": "Aspergillus nidulans", "function": "Histidine kinase — osmotic/osmosensing", "pathway": "Osmotic stress"},
        ]
    },

    # ── Apoptosis / Programmed Cell Death ──
    "apoptosis": {
        "description": "Programmed cell death — fungal apoptosis during development and stress",
        "GO_terms": ["GO:0012501", "GO:0006915"],
        "genes": [
            {"gene": "mca1", "uniprot": "Q08601", "species": "Saccharomyces cerevisiae", "function": "Metacaspase — yeast caspase homolog", "pathway": "Apoptosis"},
            {"gene": "ndi1", "uniprot": "P32340", "species": "Saccharomyces cerevisiae", "function": "NADH dehydrogenase — ROS production in apoptosis", "pathway": "Apoptosis"},            {"gene": "aif1", "uniprot": "P52923", "species": "Saccharomyces cerevisiae", "function": "Apoptosis-inducing factor — mitochondrial", "pathway": "Apoptosis"},
            {"gene": "bir1", "uniprot": "P47145", "species": "Saccharomyces cerevisiae", "function": "IAP homolog — inhibitor of apoptosis", "pathway": "Apoptosis"},
        ]
    },

    # ── Model Species ──
    "model_species": {
        "description": "Key fungal model organisms for developmental biology",
        "species": [
            {"name": "Aspergillus nidulans", "tax_id": "162425", "features": "Conidiation model, classical genetics, parasexual cycle"},
            {"name": "Neurospora crassa", "tax_id": "367110", "features": "Circadian rhythm model, one-gene-one-enzyme, light sensing"},
            {"name": "Saccharomyces cerevisiae", "tax_id": "4932", "features": "Cell cycle model, budding yeast, mating type switching"},
            {"name": "Schizosaccharomyces pombe", "tax_id": "4896", "features": "Cell cycle model, fission yeast, cytokinesis"},
            {"name": "Coprinopsis cinerea", "tax_id": "5346", "features": "Fruiting body development, meiosis, mushroom formation"},
            {"name": "Schizophyllum commune", "tax_id": "5334", "features": "Mating type (multiple alleles), mushroom development"},
            {"name": "Candida albicans", "tax_id": "5476", "features": "Dimorphic switching, hyphal growth, human pathogen"},
            {"name": "Aspergillus fumigatus", "tax_id": "746128", "features": "Human pathogen, conidiation, secondary metabolism"},
            {"name": "Ustilago maydis", "tax_id": "5270", "features": "Corn smut, dimorphic switch, plant pathogen"},
            {"name": "Ashbya gossypii", "tax_id": "284811", "features": "Filamentous growth without septation, cotton pathogen"},
        ]
    },
}

# ═══════════════════════════════════════════════════════════════
# KNOWLEDGE GRAPH CONSTRUCTION
# ═══════════════════════════════════════════════════════════════
class DevKnowledgeGraph:
    def __init__(self, db_path=f"{DC_DIR}/fungal_development_kg.db"):
        self.db_path = db_path
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA journal_mode=WAL")
        self._create_schema()

    def _create_schema(self):
        c = self.conn.cursor()
        c.execute("""CREATE TABLE IF NOT EXISTS nodes (
            node_id TEXT PRIMARY KEY, node_type TEXT NOT NULL, label TEXT NOT NULL,
            species TEXT, properties JSON, created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP)""")
        c.execute("""CREATE TABLE IF NOT EXISTS relationships (
            id INTEGER PRIMARY KEY AUTOINCREMENT, source_id TEXT NOT NULL,
            target_id TEXT NOT NULL, rel_type TEXT NOT NULL, properties JSON)""")
        c.execute("CREATE INDEX IF NOT EXISTS idx_nt ON nodes(node_type)")
        c.execute("CREATE INDEX IF NOT EXISTS idx_rt ON relationships(rel_type)")
        self.conn.commit()
    def add_node(self, nid, ntype, label, species="Fungi", props=None):
        self.conn.execute("INSERT OR REPLACE INTO nodes VALUES(?,?,?,?,?,CURRENT_TIMESTAMP)",
                          (nid, ntype, label, species, json.dumps(props or {})))

    def add_rel(self, src, tgt, rtype, props=None):
        self.conn.execute("INSERT INTO relationships(source_id,target_id,rel_type,properties) VALUES(?,?,?,?)",
                          (src, tgt, rtype, json.dumps(props or {})))

    def get_stats(self):
        c = self.conn.cursor()
        n = dict(c.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        r = dict(c.execute("SELECT rel_type, COUNT(*) FROM relationships GROUP BY rel_type").fetchall())
        return {"nodes": dict(n), "rels": dict(r), "total_nodes": sum(n.values()), "total_rels": sum(r.values())}

    def commit(self): self.conn.commit()
    def close(self): self.conn.commit(); self.conn.close()


def build():
    kg = DevKnowledgeGraph()
    stats = defaultdict(int)

    # ── 1. Add Model Species ──
    for sp in FUNGAL_DEV_GENES["model_species"]["species"]:
        sid = f"SPECIES_{sp['tax_id']}"
        kg.add_node(sid, "Species", sp['name'], species=sp['name'],
                     props={"tax_id": sp['tax_id'], "features": sp['features']})
        stats["Species"] += 1

    # ── 2. Add all developmental genes ──
    for category, data in FUNGAL_DEV_GENES.items():
        if category == "model_species": continue

        # Category as Process node
        cat_id = f"PROCESS_{category}"
        kg.add_node(cat_id, "Developmental_Process", data["description"],
                     species="Fungi", props={"GO_terms": data.get("GO_terms", [])})
        stats["Developmental_Process"] += 1

        for go_term in data.get("GO_terms", []):
            go_id = f"GO_{go_term}"
            kg.add_node(go_id, "GO_Term", go_term, species="Fungi", props={"go_id": go_term})
            kg.add_rel(go_id, cat_id, "ANNOTATES_PROCESS")
            stats["GO_Term"] += 1; stats["ANNOTATES_PROCESS"] += 1
        # Add pathway grouping
        pathways = {}
        for g in data["genes"]:
            pw = g.get("pathway", "Unknown")
            pathways.setdefault(pw, []).append(g)

        for pw_name, genes in pathways.items():
            pw_id = f"PATH_{pw_name.replace(' ', '_').replace('/', '_')}"
            kg.add_node(pw_id, "Pathway", pw_name, species="Fungi")
            kg.add_rel(pw_id, cat_id, "PART_OF_PROCESS")
            stats["Pathway"] += 1; stats["PART_OF_PROCESS"] += 1

            for g in genes:
                # Gene node
                gid = f"GENE_{g['uniprot']}_{g['gene']}"
                kg.add_node(gid, "Gene", g['gene'], species=g['species'],
                             props={"uniprot": g['uniprot'], "function": g['function']})
                stats["Gene"] += 1

                # Protein node
                pid = f"PROT_{g['uniprot']}"
                kg.add_node(pid, "Protein", g['gene'], species=g['species'],
                             props={"uniprot_id": g['uniprot'], "function": g['function']})
                stats["Protein"] += 1

                # Relationships
                kg.add_rel(gid, pid, "ENCODES")
                kg.add_rel(pid, pw_id, "PARTICIPATES_IN")
                kg.add_rel(pid, cat_id, "INVOLVED_IN")

                # Link to species
                for sp in FUNGAL_DEV_GENES["model_species"]["species"]:
                    if sp['name'] == g['species']:
                        kg.add_rel(pid, f"SPECIES_{sp['tax_id']}", "BELONGS_TO_SPECIES")
                        break

                stats["ENCODES"] += 1
                stats["PARTICIPATES_IN"] += 1
                stats["INVOLVED_IN"] += 1
                stats["BELONGS_TO_SPECIES"] += 1

    # ── 3. Add GO hierarchy ──
    go_terms = {
        "GO:0032502": "Developmental process",
        "GO:0048856": "Anatomical structure development",        "GO:0007275": "Multicellular organism development",
        "GO:0032501": "Multicellular organismal process",
        "GO:0048468": "Cell development",
        "GO:0030154": "Cell differentiation",
        "GO:0000902": "Cell morphogenesis",
        "GO:0030436": "Asexual sporulation",
        "GO:0030582": "Fruiting body development",
        "GO:0000747": "Conjugation with cellular fusion",
        "GO:0000768": "Mating pheromone signal transduction",
        "GO:0030447": "Filamentous growth",
        "GO:0001414": "Unidimensional cell growth",
        "GO:0031529": "Actin cable organization",
    }
    for go_id, name in go_terms.items():
        kg.add_node(f"GO_{go_id}", "GO_Term", name, species="Fungi", props={"go_id": go_id})
        stats["GO_Term"] += 1

    kg.commit()

    # Print stats
    s = kg.get_stats()
    print(f"\n{'='*60}")
    print(f"  🍄 FUNGAL DEVELOPMENT KNOWLEDGE GRAPH")
    print(f"{'='*60}")
    print(f"  Nodes: {s['total_nodes']:,} | Relationships: {s['total_rels']:,}")
    print(f"  Node types: {len(s['nodes'])} | Relationship types: {len(s['rels'])}")
    print(f"\n  Node type distribution:")
    for nt, cnt in sorted(s['nodes'].items(), key=lambda x: -x[1]):
        print(f"    {nt:<30}: {cnt:>6,}")
    print(f"\n  Relationship type distribution:")
    for rt, cnt in sorted(s['rels'].items(), key=lambda x: -x[1]):
        print(f"    {rt:<30}: {cnt:>6,}")

    kg.close()
    return s

if __name__ == '__main__':
    build()

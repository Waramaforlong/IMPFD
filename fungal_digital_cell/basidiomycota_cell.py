#!/usr/bin/env python3
"""
Basidiomycota Digital Cell — Literature-Mined Knowledge Graph
=============================================================
Focus: Basidiomycota (担子菌门) — mushrooms, rusts, smuts, Cryptococcus
Uses: UniProt API + EuropePMC + Ollama LLM for literature mining

LLM VERIFICATION POLICY
-----------------------
All LLM-extracted content is marked "method": "ollama_llm" and checked
against the source abstract/title:
  * gene symbols that cannot be located in the source text are dropped;
  * evidence quotes are only stored when they can be found (normalized) in
    the source, otherwise "evidence_verified": false is recorded;
  * other items that cannot be located are kept with "unverified_llm": true.
Edges are never written to nodes that do not exist: missing participant
nodes are created first.

Key Basidiomycota species:
  - Schizophyllum commune (裂褶菌) — model for mushroom development
  - Coprinopsis cinerea (灰盖鬼伞) — model for meiosis
  - Ustilago maydis (玉米黑粉菌) — model for dimorphism
  - Cryptococcus neoformans (新型隐球菌) — human pathogen
  - Puccinia graminis (小麦杆锈菌) — plant pathogen
  - Agaricus bisporus (双孢蘑菇) — cultivated mushroom
  - Ganoderma lucidum (灵芝) — medicinal mushroom
"""
import os, sys, json, sqlite3, time, re, hashlib, csv
import urllib.request, urllib.parse
from collections import defaultdict, Counter

DC_DIR = "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell"
os.makedirs(DC_DIR, exist_ok=True)

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
EPMC_API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
OLLAMA_URL = "http://localhost:11434/api/generate"
OLLAMA_MODEL = "qwen2.5:3b"

# ═══════════════════════════════════════════════════════════════
# KEY BASIDIOMYCOTA SPECIES (NCBI tax IDs)
# ═══════════════════════════════════════════════════════════════
BASIDIO_SPECIES = {
    "Schizophyllum_commune": {"tax_id": "5334", "common": "裂褶菌 Split Gill", "category": "Mushroom development model"},
    "Coprinopsis_cinerea": {"tax_id": "5346", "common": "灰盖鬼伞 Ink Cap", "category": "Meiosis model"},
    "Ustilago_maydis": {"tax_id": "5270", "common": "玉米黑粉菌 Corn Smut", "category": "Dimorphism model"},
    "Cryptococcus_neoformans": {"tax_id": "5207", "common": "新型隐球菌", "category": "Human pathogen"},
    "Puccinia_graminis": {"tax_id": "5297", "common": "小麦杆锈菌 Stem Rust", "category": "Plant pathogen"},
    "Agaricus_bisporus": {"tax_id": "5341", "common": "双孢蘑菇 Button Mushroom", "category": "Cultivated edible"},
    "Ganoderma_lucidum": {"tax_id": "5315", "common": "灵芝 Reishi", "category": "Medicinal mushroom"},
    "Pleurotus_ostreatus": {"tax_id": "5322", "common": "平菇 Oyster Mushroom", "category": "Cultivated edible"},
    "Lentinula_edodes": {"tax_id": "5353", "common": "香菇 Shiitake", "category": "Cultivated edible"},
    "Phanerochaete_chrysosporium": {"tax_id": "5306", "common": "白腐菌 White Rot", "category": "Lignin degradation"},
    "Malassezia_globosa": {"tax_id": "76773", "common": "球形马拉色菌", "category": "Skin commensal"},
    "Serpula_lacrymans": {"tax_id": "5336", "common": "干朽菌 Dry Rot", "category": "Wood decay"},
}

# ═══════════════════════════════════════════════════════════════
# 1. UNIPROT HARVEST — Basidiomycota proteins
# ═══════════════════════════════════════════════════════════════
def fetch_uniprot(query, max_results=200, size=50):
    headers = {'User-Agent': 'BasidioDC/1.0'}
    results = []; cursor = None
    while len(results) < max_results:
        params = {'query': query, 'format': 'json', 'size': min(size, max_results - len(results))}
        url = UNIPROT_API + '?' + urllib.parse.urlencode(params)
        if cursor: url += f'&cursor={cursor}'
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read())
                results.extend(data.get('results', []))
                link = resp.getheader('Link', '')
                m = re.search(r'cursor=([^&>]+)', link)
                cursor = m.group(1) if m and 'next' in link else None
        except Exception as e:
            print(f"  UniProt error: {e}"); break
        if not cursor: break
        time.sleep(0.2)
    return results[:max_results]

def extract_protein_info(entry):
    acc = entry.get('primaryAccession', '')
    org = entry.get('organism', {})
    pd = entry.get('proteinDescription', {})
    rec = pd.get('recommendedName', {})
    genes = entry.get('genes', [{}])[0].get('geneName', {}).get('value', '') if entry.get('genes') else ''

    # GO, Pfam, EC
    go_terms = []; pfam = []; ec_nums = []
    for ref in entry.get('uniProtKBCrossReferences', []):
        db = ref.get('database', ''); rid = ref.get('id', '')
        if db == 'GO': go_terms.append(rid)
        elif db == 'Pfam': pfam.append(rid)
    for ec in rec.get('ecNumbers', []):
        ec_nums.append(ec.get('value', ''))

    # Function from comments
    func = ''; pathways = []; subcell = []
    for c in entry.get('comments', []):
        ct = c.get('commentType', '')
        if ct == 'FUNCTION':
            func = ' '.join(t.get('value','') for t in c.get('texts',[]))[:500]
        elif ct == 'PATHWAY':
            pathways.extend(c.get('pathways', []))
        elif ct == 'SUBCELLULAR_LOCATION':
            for loc in c.get('subcellularLocations', []):
                l = loc.get('location', {}).get('value', '')
                if l: subcell.append(l)

    seq = entry.get('sequence', {})
    return {
        'acc': acc, 'gene': genes, 'name': rec.get('fullName',{}).get('value','')[:200],
        'organism': org.get('scientificName','')[:100],
        'tax_id': str(org.get('taxonId','')), 'length': seq.get('length', 0),
        'ec': ec_nums, 'go': go_terms, 'pfam': pfam,
        'function': func, 'pathways': pathways, 'subcell': subcell,
        'sequence': seq.get('value', '')[:500],
    }

# ═══════════════════════════════════════════════════════════════
# 2. LITERATURE MINING — EuropePMC + Ollama LLM
# ═══════════════════════════════════════════════════════════════
def search_literature(query, max_results=20):
    """Search EuropePMC for Basidiomycota papers"""
    params = {'query': query, 'resultType': 'core', 'pageSize': str(max_results),
              'format': 'json', 'sort': 'CITED desc'}
    url = EPMC_API + '?' + urllib.parse.urlencode(params)
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'BasidioDC/1.0'})
        with urllib.request.urlopen(req, timeout=20) as resp:
            data = json.loads(resp.read())
            return data.get('resultList', {}).get('result', [])
    except Exception as e:
        print(f"  EPMC error: {e}")
        return []

def extract_paper_info(paper):
    """Extract metadata from EPMC result"""
    return {
        'pmid': paper.get('pmid', ''),
        'pmcid': paper.get('pmcid', ''),
        'title': paper.get('title', '')[:300],
        'abstract': (paper.get('abstractText', '') or '')[:2000],
        'journal': paper.get('journalTitle', ''),
        'year': paper.get('pubYear', ''),
        'authors': paper.get('authorString', '')[:200],
        'doi': paper.get('doi', ''),
    }

def llm_mine_abstract(abstract, title, species_name):
    """Use Ollama LLM to extract structured knowledge from abstract"""
    prompt = f"""You are a Basidiomycota (担子菌门) fungal biology expert.
Extract structured knowledge about {species_name} from this research paper abstract.
Return ONLY valid JSON. Extract all gene names, protein functions, pathways, phenotypes,
interactions, and metabolites mentioned.

Title: {title}
Abstract: {abstract[:1500]}

Return JSON:
{{
  "genes_mentioned": [{{"gene": "GENE_NAME", "function": "what it does", "evidence": "direct quote from abstract"}}],
  "pathways": [{{"name": "pathway name", "genes": ["gene1","gene2"]}}],
  "phenotypes": [{{"description": "phenotype", "associated_gene": "gene"}}],
  "interactions": [{{"protein_a": "name", "protein_b": "name", "type": "physical/genetic/regulatory"}}],
  "metabolites": [{{"name": "compound name", "biosynthesis_gene": "gene"}}],
  "developmental_processes": [{{"process": "e.g. fruiting body formation", "genes": ["gene"]}}],
  "new_findings": "one sentence summary of key finding"
}}"""

    try:
        import requests
        resp = requests.post(OLLAMA_URL, json={
            "model": OLLAMA_MODEL, "prompt": prompt, "stream": False,
            "options": {"temperature": 0.1, "num_predict": 800}
        }, timeout=60)
        result = resp.json().get("response", "{}")
        m = re.search(r'\{.*\}', result, re.DOTALL)
        return json.loads(m.group(0)) if m else {}
    except Exception as e:
        return {}


def normalize_for_match(s):
    """Lowercase and collapse non-alphanumerics for substring checks."""
    return re.sub(r'[^a-z0-9]+', ' ', (s or '').lower()).strip()


def claim_in_source(claim, source_norm, min_len=2):
    """True when the claim text can be located in the normalized source."""
    c = normalize_for_match(claim)
    if len(c) < min_len:
        return False
    return c in source_norm

# ═══════════════════════════════════════════════════════════════
# 3. KNOWLEDGE GRAPH BUILDER
# ═══════════════════════════════════════════════════════════════
class BasidioKG:
    def __init__(self, db_path=f"{DC_DIR}/basidiomycota_kg.db"):
        if os.path.exists(db_path): os.remove(db_path)
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA journal_mode=WAL")
        self.conn.execute("PRAGMA synchronous=OFF")
        self.conn.execute("""CREATE TABLE nodes (node_id TEXT PRIMARY KEY, node_type TEXT,
            label TEXT, species TEXT, category TEXT, properties TEXT)""")
        self.conn.execute("""CREATE TABLE edges (id INTEGER PRIMARY KEY AUTOINCREMENT,
            source_id TEXT, target_id TEXT, rel_type TEXT, properties TEXT)""")
        self.conn.execute("CREATE INDEX IF NOT EXISTS idx_nt ON nodes(node_type)")
        self.conn.execute("CREATE INDEX IF NOT EXISTS idx_rt ON edges(rel_type)")
        self.stats = Counter()

    def add_node(self, nid, ntype, label, species="Basidiomycota", category="", props=None):
        try:
            self.conn.execute("INSERT OR REPLACE INTO nodes VALUES(?,?,?,?,?,?)",
                (nid, ntype, str(label)[:500], str(species)[:200], category,
                 json.dumps(props or {}, ensure_ascii=False)))
            self.stats[ntype] += 1
        except: pass

    def add_edge(self, src, tgt, rtype, props=None):
        try:
            self.conn.execute("INSERT INTO edges(source_id,target_id,rel_type,properties) VALUES(?,?,?,?)",
                (src, tgt, rtype, json.dumps(props or {}, ensure_ascii=False)))
            self.stats[rtype] += 1
        except: pass

    def commit(self): self.conn.commit()

    def get_stats(self):
        c = self.conn.cursor()
        n = dict(c.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        e = dict(c.execute("SELECT rel_type, COUNT(*) FROM edges GROUP BY rel_type").fetchall())
        return {"nodes": sum(n.values()), "edges": sum(e.values()),
                "node_types": len(n), "edge_types": len(e), "node_dist": n, "edge_dist": e}

    def close(self): self.conn.commit(); self.conn.close()

# ═══════════════════════════════════════════════════════════════
# MAIN PIPELINE
# ═══════════════════════════════════════════════════════════════
def main():
    kg = BasidioKG()
    print("=" * 60)
    print("  🍄 BASIDIOMYCOTA DIGITAL CELL")
    print("  UniProt + EuropePMC + LLM Literature Mining")
    print("=" * 60)
    t0 = time.time()

    # ── Phase 1: Harvest Basidiomycota proteins ──
    print("\n[Phase 1] Harvesting Basidiomycota proteins...")
    total_proteins = 0

    for sp_name, sp_info in BASIDIO_SPECIES.items():
        tax_id = sp_info['tax_id']
        query = f'(taxonomy_id:{tax_id}) AND reviewed:true'
        entries = fetch_uniprot(query, max_results=100)

        # Species node
        sp_id = f"SPECIES_{tax_id}"
        kg.add_node(sp_id, "Species", sp_name, species=sp_name,
                    category=sp_info['category'],
                    props={"tax_id": tax_id, "common": sp_info['common']})

        for entry in entries:
            info = extract_protein_info(entry)
            if not info['acc']: continue
            total_proteins += 1

            # Protein node
            pid = f"PROT_{info['acc']}"
            kg.add_node(pid, "Protein", info['gene'] or info['acc'],
                        species=info['organism'], category=sp_info['category'],
                        props={"uniprot": info['acc'], "name": info['name'],
                               "function": info['function'], "length": info['length'],
                               "ec": info['ec']})

            # Species link
            kg.add_edge(pid, sp_id, "BELONGS_TO_SPECIES")

            # Gene
            if info['gene']:
                gid = f"GENE_{info['acc']}"
                kg.add_node(gid, "Gene", info['gene'], species=info['organism'],
                            category=sp_info['category'])
                kg.add_edge(gid, pid, "ENCODES")

            # GO terms
            for go in info['go'][:10]:
                go_id = f"GO_{go}"
                kg.add_node(go_id, "GO_Term", go, species="Basidiomycota",
                            category="Gene Ontology")
                kg.add_edge(pid, go_id, "HAS_GO")

            # Pfam domains
            for pf in info['pfam'][:5]:
                pf_id = f"DOM_{pf}"
                kg.add_node(pf_id, "Domain", pf, species="Basidiomycota",
                            category="Protein domain")
                kg.add_edge(pid, pf_id, "HAS_DOMAIN")

            # EC numbers
            for ec in info['ec'][:5]:
                ec_id = f"EC_{ec}"
                kg.add_node(ec_id, "EC_Number", ec, species="Basidiomycota",
                            category="Enzyme classification")
                kg.add_edge(pid, ec_id, "HAS_EC")

            # Subcellular
            for loc in info['subcell'][:3]:
                loc_id = f"LOC_{hashlib.md5(loc.encode()).hexdigest()[:10]}"
                kg.add_node(loc_id, "Cellular_Component", loc, species="Basidiomycota",
                            category="Subcellular location")
                kg.add_edge(pid, loc_id, "LOCATED_IN")

        kg.commit()
        sp_count = len(entries)
        print(f"  {sp_name}: {sp_count} proteins | {sp_info['common']}")

    print(f"\n  Phase 1 complete: {total_proteins:,} Basidiomycota proteins")

    # ── Phase 2: Literature Mining with LLM ──
    print(f"\n[Phase 2] LLM Literature Mining (EuropePMC + Ollama)...")
    lit_total = 0
    mined_genes = set()
    mined_pathways = set()
    created_gene_ids = set()   # tracks Gene nodes already created (dangling-edge fix)

    # Search for key Basidiomycota topics
    lit_queries = [
        ("Basidiomycota development fruiting body mushroom formation", "Fruiting body development"),
        ("Basidiomycota mating type locus sexual reproduction", "Mating type & sexual reproduction"),
        ("Basidiomycota secondary metabolite biosynthesis gene cluster", "Secondary metabolism"),
        ("Basidiomycota wood decay lignin degradation cellulose", "Wood decay & lignocellulose"),
        ("Basidiomycota hyphal growth polarity cytoskeleton", "Hyphal growth & polarity"),
        ("Basidiomycota light sensing circadian rhythm photoreceptor", "Light sensing & circadian"),
        ("Basidiomycota pathogenesis virulence Cryptococcus Ustilago", "Pathogenesis & virulence"),
        ("Agaricus bisporus Ganoderma lucidum cultivation enzyme", "Cultivated mushroom biology"),
    ]

    for query, category in lit_queries:
        print(f"\n  [{category}]")
        papers = search_literature(query, max_results=10)
        print(f"    Found {len(papers)} papers")

        for paper in papers[:5]:  # Mine top 5 per category
            info = extract_paper_info(paper)
            if not info['abstract'] or len(info['abstract']) < 100: continue

            # Publication node
            pub_id = f"PUB_{info.get('pmid', hashlib.md5(info['title'].encode()).hexdigest()[:10])}"
            kg.add_node(pub_id, "Publication", info['title'],
                        species="Basidiomycota", category=category,
                        props={"pmid": info['pmid'], "journal": info['journal'],
                               "year": info['year'], "doi": info['doi']})
            lit_total += 1

            # Process node for this research topic
            proc_id = f"PROCESS_{hashlib.md5(category.encode()).hexdigest()[:10]}"
            kg.add_node(proc_id, "Developmental_Process", category,
                        species="Basidiomycota", category=category)
            kg.add_edge(pub_id, proc_id, "PROVIDES_EVIDENCE_FOR")

            # LLM mining of abstract
            mined = llm_mine_abstract(info['abstract'], info['title'], "Basidiomycota")
            if not mined: continue

            # Normalized source for back-verification (title + abstract)
            src_norm = normalize_for_match(info['title'] + " " + info['abstract'])

            # Add mined genes — symbols not found in the source are dropped
            for g in mined.get('genes_mentioned', [])[:5]:
                gene_name = g.get('gene', '')
                if not gene_name or gene_name in mined_genes: continue
                if not claim_in_source(gene_name, src_norm):
                    kg.stats['LLM_gene_dropped_unverified'] += 1
                    continue
                mined_genes.add(gene_name)

                # Evidence quotes are only kept when found in the source text
                evidence = (g.get('evidence') or '')[:200]
                evidence_ok = bool(evidence) and claim_in_source(evidence, src_norm)

                gene_id = f"LITGENE_{hashlib.md5(gene_name.encode()).hexdigest()[:10]}"
                created_gene_ids.add(gene_id)
                kg.add_node(gene_id, "Gene", gene_name,
                            species="Basidiomycota", category=f"Literature: {category}",
                            props={"function": g.get('function', ''),
                                   "evidence": evidence if evidence_ok else "",
                                   "evidence_verified": evidence_ok,
                                   "verified_in_source": True,
                                   "method": "ollama_llm"})
                kg.add_edge(pub_id, gene_id, "MENTIONS_GENE",
                            props={"method": "ollama_llm",
                                   "evidence_verified": evidence_ok})

            # Add mined pathways (flagged when not locatable in the source)
            for pw in mined.get('pathways', [])[:3]:
                pw_name = pw.get('name', '')
                if not pw_name or pw_name in mined_pathways: continue
                mined_pathways.add(pw_name)
                pw_verified = claim_in_source(pw_name, src_norm)

                pw_id = f"PATH_{hashlib.md5(pw_name.encode()).hexdigest()[:10]}"
                kg.add_node(pw_id, "Pathway", pw_name,
                            species="Basidiomycota", category=f"Literature: {category}",
                            props={"method": "ollama_llm",
                                   "verified_in_source": pw_verified,
                                   "unverified_llm": (not pw_verified)})
                kg.add_edge(pub_id, pw_id, "DESCRIBES_PATHWAY",
                            props={"method": "ollama_llm",
                                   "verified_in_source": pw_verified})

                for gene in pw.get('genes', [])[:5]:
                    if not gene: continue
                    gid = f"LITGENE_{hashlib.md5(gene.encode()).hexdigest()[:10]}"
                    # Dangling-edge fix: create the participant node first if
                    # this gene was not emitted as a verified mined gene.
                    if gid not in created_gene_ids:
                        gene_verified = claim_in_source(gene, src_norm)
                        kg.add_node(gid, "Gene", gene,
                                    species="Basidiomycota",
                                    category=f"Literature: {category}",
                                    props={"method": "ollama_llm",
                                           "verified_in_source": gene_verified,
                                           "unverified_llm": (not gene_verified)})
                        created_gene_ids.add(gid)
                    kg.add_edge(gid, pw_id, "PARTICIPATES_IN",
                                props={"method": "ollama_llm"})

            # Add mined phenotypes (flagged when not locatable in the source)
            for ph in mined.get('phenotypes', [])[:3]:
                desc = ph.get('description', '')
                if not desc: continue
                ph_verified = claim_in_source(desc, src_norm)
                ph_id = f"PHENO_{hashlib.md5(desc.encode()).hexdigest()[:10]}"
                kg.add_node(ph_id, "Phenotype", desc[:200],
                            species="Basidiomycota", category=category,
                            props={"method": "ollama_llm",
                                   "verified_in_source": ph_verified,
                                   "unverified_llm": (not ph_verified)})
                kg.add_edge(pub_id, ph_id, "REPORTS_PHENOTYPE",
                            props={"method": "ollama_llm",
                                   "verified_in_source": ph_verified})

            # Add developmental processes (flagged when not locatable)
            for dp in mined.get('developmental_processes', [])[:3]:
                process = dp.get('process', '')
                if not process: continue
                dp_verified = claim_in_source(process, src_norm)
                dp_id = f"DEVPROC_{hashlib.md5(process.encode()).hexdigest()[:10]}"
                kg.add_node(dp_id, "Developmental_Process", process,
                            species="Basidiomycota", category=category,
                            props={"method": "ollama_llm",
                                   "verified_in_source": dp_verified,
                                   "unverified_llm": (not dp_verified)})
                kg.add_edge(pub_id, dp_id, "STUDIES_PROCESS",
                            props={"method": "ollama_llm",
                                   "verified_in_source": dp_verified})

        # Commit after each category
        kg.commit()

    kg.commit()
    s = kg.get_stats()
    elapsed = time.time() - t0

    print(f"\n{'='*60}")
    print(f"  🍄 BASIDIOMYCOTA DIGITAL CELL — COMPLETE")
    print(f"{'='*60}")
    print(f"  Proteins:         {total_proteins:,}")
    print(f"  Literature papers: {lit_total}")
    print(f"  Mined genes:      {len(mined_genes)}")
    print(f"  LLM genes dropped (not found in source text): {kg.stats['LLM_gene_dropped_unverified']}")
    print(f"  Mined pathways:   {len(mined_pathways)}")
    print(f"  Total nodes:      {s['nodes']:,}")
    print(f"  Total edges:      {s['edges']:,}")
    print(f"  Node types:       {s['node_types']}")
    print(f"  Edge types:       {s['edge_types']}")
    print(f"\n  Node distribution:")
    for nt, cnt in sorted(s['node_dist'].items(), key=lambda x: -x[1]):
        print(f"    {nt:<25}: {cnt:>8,}")
    print(f"\n  Edge distribution:")
    for rt, cnt in sorted(s['edge_dist'].items(), key=lambda x: -x[1]):
        print(f"    {rt:<25}: {cnt:>8,}")
    print(f"\n  Time: {elapsed:.0f}s ({elapsed/60:.1f} min)")
    print(f"  Database: {DC_DIR}/basidiomycota_kg.db")

    kg.close()
    return s

if __name__ == '__main__':
    main()

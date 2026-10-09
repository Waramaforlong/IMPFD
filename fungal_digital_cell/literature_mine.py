#!/usr/bin/env python3
"""
大规模文献挖掘 — 担子菌文献 LLM 知识抽取
============================================
EuropePMC 批量检索 → 关键词预筛选 → Ollama LLM 深度抽取 → KG 构建
Target: hundreds of thousands of Basidiomycota papers

LLM BACK-VERIFICATION
---------------------
Every LLM-extracted item is checked against the source abstract/title:
  * gene symbols that cannot be located in the source text are DISCARDED
    (hallucinated gene names never enter the graph);
  * pathways/compounds/phenotypes/key findings that cannot be located are
    stored with "unverified_llm": true (and "verified_in_source": false)
    so downstream users can filter them out.
"""
import os, sys, json, sqlite3, time, re, hashlib, gzip, io
import urllib.request, urllib.parse, requests
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import threading

DC_DIR = os.environ.get("IMPFD_DC_DIR", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
os.makedirs(DC_DIR, exist_ok=True)

EPMC_API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
OLLAMA_URL = "http://localhost:11434/api/generate"
OLLAMA_MODEL = "qwen2.5:3b"
BATCH_SAVE = 500

# ═══════════════════════════════════════════════════════════════
# KEYWORD PRE-FILTER — Fast gene/function detection without LLM
# ═══════════════════════════════════════════════════════════════
BASIDIO_GENE_PATTERNS = [
    # Development
    r'\b(brlA|abaA|wetA|fluG|flb[A-E]|stuA|medA|rodA|dewA)\b',
    # Mating
    r'\b(MAT[AB]?[12]?[.-]?[12]?|ste[23]|ste[17]|ste11|fus3|kss1|far1|hom[12]|clp1)\b',
    # Morphogenesis
    r'\b(cdc[0-9]+|rac1|rho[12]|bem1|spa2|bud6|tea[14]|sep[1-9])\b',
    # Chitin/cell wall
    r'\b(chs[A-E]|chs[1-8]|fks1|gls|crh|gas|bgl)\b',
    # Secondary metabolism
    r'\b(laeA|veA|velB|vosA|pks|nrps|terpene|synthase|cyclase|aflR|gliZ)\b',
    # Light/circadian
    r'\b(wc-[12]|vvd|frq|frh|fph|phy-[12]|cry)\b',
    # Stress
    r'\b(hsp[0-9]+|hsf1|cat[A-E]|sod[1-5]|hog1|pbs2|sln1|nikA)\b',
    # Signaling
    r'\b(cAMP|PKA|MAPK|ras[12]|gpa[A-E]|cpk[A-C]|sch9|tor[12])\b',
    # Hydrophobin
    r'\b(hydrophobin|sc3|sc4|rodA|dewA|eas|rodlet)\b',
    # Wood decay
    r'\b(laccase|lac[1-9]|mnp|lignin|peroxidase|cellulase|cbh|egl|bgl|xylanase|gh[0-9]+)\b',
    # Pathogenicity
    r'\b( virulence|effector|avirulence|appressorium|haustorium|pathogen)\b',
    # Metabolism
    r'\b(cytochrome P450|CYP[0-9]+|UGT|glutathione|glucuronosyl)\b',
]

def fast_keyword_extract(abstract, title=""):
    """Extract gene mentions and functions using regex (fast, no LLM)"""
    text = (title + " " + abstract).lower()
    genes_found = set()
    for pattern in BASIDIO_GENE_PATTERNS:
        for match in re.finditer(pattern, text, re.IGNORECASE):
            genes_found.add(match.group(0).lower())
    return list(genes_found)

# ═══════════════════════════════════════════════════════════════
# EUROPE PMC HARVESTER
# ═══════════════════════════════════════════════════════════════
def search_epmc(query, max_results=1000, page_size=100):
    """Large-scale EuropePMC search with pagination"""
    headers = {'User-Agent': 'BasidioDC/3.0'}
    all_papers = []
    cursor_mark = '*'

    for page in range(max_results // page_size):
        params = {
            'query': query, 'resultType': 'core', 'pageSize': str(page_size),
            'format': 'json', 'cursorMark': cursor_mark, 'sort': 'CITED desc'
        }
        url = EPMC_API + '?' + urllib.parse.urlencode(params)
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read())
                results = data.get('resultList', {}).get('result', [])
                if not results: break
                all_papers.extend(results)
                cursor_mark = data.get('nextCursorMark', cursor_mark)
                if len(all_papers) >= max_results: break
        except Exception as e:
            print(f"  EPMC error (page {page}): {e}")
            time.sleep(2)

    return all_papers

# ═══════════════════════════════════════════════════════════════
# LLM DEEP EXTRACTOR — For gene-rich abstracts
# ═══════════════════════════════════════════════════════════════
def llm_extract(abstract, title, species="Basidiomycota"):
    """Deep extraction using Ollama LLM"""
    if len(abstract) < 100: return {}

    prompt = f"""Extract structured knowledge from this Basidiomycota fungal biology paper abstract.
Return ONLY valid JSON, no explanation.

Title: {title[:200]}
Abstract: {abstract[:1200]}

Return JSON format:
{{
  "genes": [{{"name": "gene_symbol", "function": "what it does", "process": "biological process"}}],
  "pathways": [{{"name": "pathway", "description": "brief"}}],
  "compounds": [{{"name": "metabolite/compound", "type": "secondary metabolite/toxin/pigment/etc"}}],
  "phenotypes": [{{"description": "what happens when gene is mutated/deleted"}}],
  "interactions": [{{"gene_a": "gene1", "gene_b": "gene2", "type": "regulates/binds/phosphorylates"}}],
  "organism": "species name if mentioned",
  "key_finding": "one sentence summary of main discovery"
}}"""

    try:
        resp = requests.post(OLLAMA_URL, json={
            "model": OLLAMA_MODEL, "prompt": prompt, "stream": False,
            "options": {"temperature": 0.1, "num_predict": 600}
        }, timeout=45)
        result = resp.json().get("response", "{}")
        m = re.search(r'\{.*\}', result, re.DOTALL)
        return json.loads(m.group(0)) if m else {}
    except:
        return {}


# ═══════════════════════════════════════════════════════════════
# LLM OUTPUT BACK-VERIFICATION
# ═══════════════════════════════════════════════════════════════
def normalize_for_match(s):
    """Lowercase and collapse non-alphanumerics for substring checks."""
    return re.sub(r'[^a-z0-9]+', ' ', (s or '').lower()).strip()


def claim_in_source(claim, source_norm, min_len=2):
    """Return True if the claim text can be located in the normalized source.

    Used to validate LLM extractions against the abstract/title they claim to
    come from. Very short strings are rejected to avoid accidental matches.
    """
    c = normalize_for_match(claim)
    if len(c) < min_len:
        return False
    return c in source_norm

# ═══════════════════════════════════════════════════════════════
# KNOWLEDGE GRAPH WRITER
# ═══════════════════════════════════════════════════════════════
class LitKGWriter:
    def __init__(self, db_path=f"{DC_DIR}/literature_mined_kg.db"):
        if os.path.exists(db_path): os.remove(db_path)
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA journal_mode=WAL")
        self.conn.execute("PRAGMA synchronous=OFF")
        self.conn.execute("""CREATE TABLE nodes (node_id TEXT PRIMARY KEY, node_type TEXT,
            label TEXT, species TEXT, category TEXT, properties TEXT, source_pmid TEXT)""")
        self.conn.execute("""CREATE TABLE edges (id INTEGER PRIMARY KEY AUTOINCREMENT,
            source_id TEXT, target_id TEXT, rel_type TEXT, properties TEXT, source_pmid TEXT)""")
        self.lock = threading.Lock()
        self.count = 0

    def add_node(self, nid, ntype, label, species="Basidiomycota", cat="", props=None, pmid=""):
        with self.lock:
            try:
                self.conn.execute("INSERT OR REPLACE INTO nodes VALUES(?,?,?,?,?,?,?)",
                    (nid, ntype, str(label)[:400], species, cat,
                     json.dumps(props or {}, ensure_ascii=False), pmid))
            except: pass

    def add_edge(self, src, tgt, rtype, props=None, pmid=""):
        with self.lock:
            try:
                self.conn.execute("INSERT INTO edges(source_id,target_id,rel_type,properties,source_pmid) VALUES(?,?,?,?,?)",
                    (src, tgt, rtype, json.dumps(props or {}, ensure_ascii=False), pmid))
            except: pass

    def commit(self):
        with self.lock:
            self.count += 1
            if self.count % BATCH_SAVE == 0:
                self.conn.commit()

    def final_commit(self): self.conn.commit()

    def close(self): self.conn.commit(); self.conn.close()

# ═══════════════════════════════════════════════════════════════
# MAIN PIPELINE
# ═══════════════════════════════════════════════════════════════
def main():
    t0 = time.time()
    kg = LitKGWriter()
    stats = Counter()

    # ── Literature queries covering all Basidiomycota biology ──
    lit_queries = [
        # Development & Morphogenesis
        ("(Basidiomycota OR mushroom OR basidiomycete) AND (fruiting body OR mushroom development)", "Fruiting body development"),
        ("(Coprinopsis OR Schizophyllum OR Coprinus) AND (meiosis OR sporulation OR fruiting)", "Meiosis & sporulation"),
        ("(Basidiomycota) AND (conidiation OR asexual sporulation OR spore formation)", "Asexual development"),
        ("(fungi) AND (hyphal growth OR tip growth OR polarity OR Spitzenkorper)", "Hyphal growth"),
        ("(Basidiomycota) AND (septation OR cytokinesis OR septum formation)", "Septation"),

        # Mating & Sexual reproduction
        ("(Basidiomycota) AND (mating type locus OR pheromone receptor OR sexual development)", "Mating type"),
        ("(mushroom) AND (mating type gene OR homeodomain transcription factor)", "Mushroom mating"),
        ("(Ustilago OR Cryptococcus) AND (mating type OR pheromone OR sexual cycle)", "Dimorphic mating"),

        # Secondary metabolism
        ("(Basidiomycota) AND (secondary metabolite OR polyketide OR terpenoid OR alkaloid)", "Secondary metabolism"),
        ("(Ganoderma OR Lentinula OR Pleurotus) AND (bioactive compound OR polysaccharide OR triterpenoid)", "Medicinal compounds"),
        ("(Basidiomycota) AND (P450 OR cytochrome OR oxidation OR hydroxylation)", "Cytochrome P450"),
        ("(fungi) AND (biosynthetic gene cluster OR secondary metabolite cluster)", "Gene clusters"),

        # Wood decay & Enzymes
        ("(Basidiomycota) AND (lignin degradation OR cellulase OR laccase OR peroxidase)", "Wood decay"),
        ("(basidiomycete) AND (CAZyme OR glycoside hydrolase OR carbohydrate esterase)", "CAZymes"),
        ("(Phanerochaete OR Trametes OR Pleurotus) AND (ligninolytic enzyme OR manganese peroxidase)", "Lignin degradation"),

        # Pathogenesis
        ("(Cryptococcus neoformans) AND (virulence factor OR capsule OR melanin)", "Cryptococcus virulence"),
        ("(Ustilago maydis) AND (pathogenicity OR effector OR appressorium OR tumor)", "Smut pathogenicity"),
        ("(Puccinia) AND (rust fungus OR effector OR haustorium OR resistance)", "Rust pathogenicity"),
        ("(Malassezia) AND (skin OR dermatitis OR commensal OR pathogen)", "Skin fungi"),

        # Signaling & Regulation
        ("(Basidiomycota) AND (signal transduction OR MAP kinase OR cAMP OR transcription factor)", "Signaling"),
        ("(Basidiomycota) AND (light regulation OR photoreceptor OR circadian rhythm)", "Light/circadian"),
        ("(Basidiomycota) AND (stress response OR heat shock OR oxidative stress OR osmotic)", "Stress response"),

        # Genomics & Evolution
        ("(Basidiomycota) AND (genome sequence OR comparative genomics OR phylogeny)", "Genomics"),
        ("(mushroom) AND (transcriptome OR RNA-seq OR gene expression)", "Transcriptomics"),

        # Specific genera
        ("(Schizophyllum commune) AND (development OR mating OR hydrophobin)", "Schizophyllum"),
        ("(Agaricus bisporus) AND (cultivation OR development OR browning)", "Agaricus"),
        ("(Pleurotus ostreatus) AND (cultivation OR enzyme OR degradation)", "Pleurotus"),
        ("(Lentinula edodes) AND (shiitake OR cultivation OR polysaccharide)", "Lentinula"),
    ]

    all_papers = {}
    for query, category in lit_queries:
        print(f"\n[{category}] Searching...")
        papers = search_epmc(query, max_results=500)
        for p in papers:
            pmid = p.get('pmid', '')
            if pmid and pmid not in all_papers:
                all_papers[pmid] = {**p, 'categories': [category]}
            elif pmid in all_papers:
                all_papers[pmid]['categories'].append(category)
        print(f"  → {len(papers)} papers (total unique: {len(all_papers):,})")

    print(f"\n{'='*60}")
    print(f"  Total unique papers: {len(all_papers):,}")
    print(f"  Starting analysis...")
    print(f"{'='*60}")

    # ── Two-pass processing ──
    # Pass 1: Fast keyword extraction on ALL abstracts
    # Pass 2: LLM deep extraction on gene-rich papers
    processed = 0; llm_processed = 0
    gene_papers = []  # Papers with gene mentions (deserve LLM)

    for pmid, paper in all_papers.items():
        title = paper.get('title', '') or ''
        abstract = paper.get('abstractText', '') or ''
        if len(abstract) < 50: continue

        categories = paper.get('categories', ['Unknown'])
        cat_str = '; '.join(categories[:3])

        # Publication node
        pub_id = f"PUB_{pmid}"
        kg.add_node(pub_id, "Publication", title[:300], species="Basidiomycota",
                    cat=cat_str,
                    props={"pmid": pmid, "pmcid": paper.get('pmcid', ''),
                           "journal": paper.get('journalTitle', ''),
                           "year": paper.get('pubYear', ''),
                           "authors": (paper.get('authorString', '') or '')[:200]},
                    pmid=pmid)
        stats['Publication'] += 1

        # Link to categories
        for cat in categories[:3]:
            cat_id = f"TOPIC_{hashlib.md5(cat.encode()).hexdigest()[:10]}"
            kg.add_node(cat_id, "Research_Topic", cat, species="Basidiomycota",
                        cat=cat, pmid=pmid)
            kg.add_edge(pub_id, cat_id, "HAS_TOPIC", pmid=pmid)
            stats['Research_Topic'] += 1
            stats['HAS_TOPIC'] += 1

        # Fast keyword extraction
        genes = fast_keyword_extract(abstract, title)
        for gene in genes:
            gene_id = f"GENE_KW_{hashlib.md5(gene.encode()).hexdigest()[:12]}"
            kg.add_node(gene_id, "Gene", gene, species="Basidiomycota",
                        cat=f"Fast extraction: {cat_str}",
                        props={"extraction_method": "keyword_regex"},
                        pmid=pmid)
            kg.add_edge(pub_id, gene_id, "MENTIONS_GENE",
                        props={"method": "keyword"}, pmid=pmid)
            stats['Gene'] += 1
            stats['MENTIONS_GENE'] += 1

        # Collect gene-rich papers for LLM pass
        if len(genes) >= 3:
            gene_papers.append((pmid, paper, genes))

        processed += 1
        if processed % 2000 == 0:
            kg.commit()
            elapsed = time.time() - t0
            rate = processed / elapsed
            print(f"  [Pass 1] {processed:,}/{len(all_papers):,} ({rate:.0f} papers/s) | "
                  f"Genes: {stats['Gene']:,} | Gene-rich: {len(gene_papers):,}")

    kg.commit()
    print(f"\n  Pass 1 complete: {processed:,} papers, {stats['Gene']:,} gene mentions, {len(gene_papers):,} gene-rich papers")

    # ── Pass 2: LLM deep extraction on gene-rich papers ──
    print(f"\n  [Pass 2] LLM deep extraction on {min(len(gene_papers), 500)} gene-rich papers...")

    for pmid, paper, genes in gene_papers[:500]:  # Limit to 500 for time
        title = paper.get('title', '')[:200]
        abstract = paper.get('abstractText', '') or ''

        mined = llm_extract(abstract, title)
        if not mined: continue
        llm_processed += 1

        pub_id = f"PUB_{pmid}"

        # Normalized source text for back-verification of LLM output
        src_norm = normalize_for_match(title + " " + abstract)

        # Add LLM-mined genes — hallucinated symbols (not present in the
        # source abstract/title) are dropped, never written to the graph.
        for g in mined.get('genes', [])[:5]:
            gname = g.get('name', '') or g.get('gene', '')
            if not gname: continue
            if not claim_in_source(gname, src_norm):
                stats['LLM_gene_dropped_unverified'] += 1
                continue
            gid = f"GENE_LLM_{hashlib.md5(gname.encode()).hexdigest()[:12]}"
            kg.add_node(gid, "Gene", gname, species="Basidiomycota",
                        cat=f"LLM extraction",
                        props={"function": g.get('function', ''),
                               "process": g.get('process', ''),
                               "verified_in_source": True,
                               "method": "ollama_llm"},
                        pmid=pmid)
            kg.add_edge(pub_id, gid, "MENTIONS_GENE",
                        props={"method": "llm", "function": g.get('function', ''),
                               "verified_in_source": True},
                        pmid=pmid)
            stats['Gene'] += 1
            stats['MENTIONS_GENE'] += 1

        # Add pathways — kept but flagged when not locatable in the source
        for pw in mined.get('pathways', [])[:3]:
            pwname = pw.get('name', '')
            if not pwname: continue
            verified = claim_in_source(pwname, src_norm)
            pwid = f"PATH_{hashlib.md5(pwname.encode()).hexdigest()[:12]}"
            kg.add_node(pwid, "Pathway", pwname, species="Basidiomycota",
                        cat="LLM extraction",
                        props={"description": pw.get('description', ''),
                               "verified_in_source": verified,
                               "unverified_llm": (not verified),
                               "method": "ollama_llm"},
                        pmid=pmid)
            kg.add_edge(pub_id, pwid, "DESCRIBES_PATHWAY",
                        props={"verified_in_source": verified}, pmid=pmid)
            stats['Pathway'] += 1
            stats['DESCRIBES_PATHWAY'] += 1

        # Add compounds — kept but flagged when not locatable in the source
        for comp in mined.get('compounds', [])[:3]:
            cname = comp.get('name', '')
            if not cname: continue
            verified = claim_in_source(cname, src_norm)
            cid = f"COMP_{hashlib.md5(cname.encode()).hexdigest()[:12]}"
            kg.add_node(cid, "Compound", cname, species="Basidiomycota",
                        cat="LLM extraction",
                        props={"type": comp.get('type', ''), "method": "ollama_llm",
                               "verified_in_source": verified,
                               "unverified_llm": (not verified)},
                        pmid=pmid)
            kg.add_edge(pub_id, cid, "MENTIONS_COMPOUND",
                        props={"verified_in_source": verified}, pmid=pmid)
            stats['Compound'] += 1
            stats['MENTIONS_COMPOUND'] += 1

        # Add phenotypes — kept but flagged when not locatable in the source
        for ph in mined.get('phenotypes', [])[:3]:
            desc = ph.get('description', '')
            if not desc: continue
            verified = claim_in_source(desc, src_norm)
            phid = f"PHENO_{hashlib.md5(desc.encode()).hexdigest()[:12]}"
            kg.add_node(phid, "Phenotype", desc[:300], species="Basidiomycota",
                        cat="LLM extraction",
                        props={"method": "ollama_llm",
                               "verified_in_source": verified,
                               "unverified_llm": (not verified)},
                        pmid=pmid)
            kg.add_edge(pub_id, phid, "REPORTS_PHENOTYPE",
                        props={"verified_in_source": verified}, pmid=pmid)
            stats['Phenotype'] += 1
            stats['REPORTS_PHENOTYPE'] += 1

        # Key finding — kept but flagged when not locatable in the source
        kf = mined.get('key_finding', '')
        if kf:
            verified = claim_in_source(kf, src_norm)
            kfid = f"FINDING_{hashlib.md5(kf.encode()).hexdigest()[:12]}"
            kg.add_node(kfid, "Key_Finding", kf[:400], species="Basidiomycota",
                        cat="LLM extraction",
                        props={"method": "ollama_llm",
                               "verified_in_source": verified,
                               "unverified_llm": (not verified)},
                        pmid=pmid)
            kg.add_edge(pub_id, kfid, "HAS_FINDING",
                        props={"verified_in_source": verified}, pmid=pmid)
            stats['Key_Finding'] += 1
            stats['HAS_FINDING'] += 1

        if llm_processed % 50 == 0:
            elapsed = time.time() - t0
            print(f"  [Pass 2] {llm_processed} papers LLM-mined ({elapsed:.0f}s) | "
                  f"Genes: {stats['Gene']:,} | Pathways: {stats['Pathway']} | "
                  f"Compounds: {stats['Compound']} | Phenotypes: {stats['Phenotype']}")

    kg.final_commit()
    elapsed = time.time() - t0

    # ── Final Stats ──
    node_count = kg.conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    edge_count = kg.conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]

    print(f"\n{'='*60}")
    print(f"  🍄 LITERATURE MINING COMPLETE")
    print(f"{'='*60}")
    print(f"  Papers analyzed:    {processed:,}")
    print(f"  LLM deep-mined:     {llm_processed}")
    print(f"  Total nodes:        {node_count:,}")
    print(f"  Total edges:        {edge_count:,}")
    print(f"  Genes extracted:    {stats['Gene']:,}")
    print(f"  Pathways mined:     {stats['Pathway']}")
    print(f"  Compounds found:    {stats['Compound']}")
    print(f"  Phenotypes:         {stats['Phenotype']}")
    print(f"  Key findings:       {stats['Key_Finding']}")
    print(f"  LLM genes dropped (not found in source text): {stats['LLM_gene_dropped_unverified']}")
    print(f"  Time:               {elapsed:.0f}s ({elapsed/60:.1f} min)")
    print(f"  Database:           {DC_DIR}/literature_mined_kg.db")

    kg.close()

if __name__ == '__main__':
    main()

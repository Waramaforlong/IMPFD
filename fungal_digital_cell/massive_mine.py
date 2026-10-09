#!/usr/bin/env python3
"""
MASSIVE Literature Mining → Unified Basidiomycota Virtual Cell
==============================================================
Phase 1: Mine hundreds of thousands of papers (streaming, no memory limit)
Phase 2: Integrate ALL data sources into unified KG
"""
import os, sys, json, sqlite3, time, re, hashlib, urllib.request, urllib.parse
from collections import Counter

DC_DIR = os.environ.get("IMPFD_DC_DIR", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
os.makedirs(DC_DIR, exist_ok=True)
EPMC_API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

# ── Generic gene-symbol pattern ──
# Matched CASE-SENSITIVELY against the original (non-lowercased) text.
# The previous pattern `[a-z]{3}[A-Z0-9][a-zA-Z0-9]?` combined with
# re.IGNORECASE on lowercased text matched every 4-5 letter English word
# (bona, fide, with, fig1, ...), polluting the graph. The two alternatives
# below require either a leading capital (Bona-style symbol) or an internal
# capital/digit (laeA/abc1-style symbol).
GENE_SYMBOL_PATTERNS = [
    # Bona-style (capitalised), laeA/abc1-style (internal capital/digit),
    # and ALLCAPS-with-digit symbols (TPS1, CDC28, ERG9)
    (r'\b[A-Z][a-z]{2,4}[0-9]?\b'
     r'|\b[a-z]{3}[A-Z0-9][A-Za-z0-9]{0,4}\b'
     r'|\b[A-Z]{2,5}[0-9]{1,3}\b', 'Named_gene'),
]

# Tokens that look like gene symbols but are ordinary words / document
# artefacts. Compared case-insensitively against the matched token.
GENE_STOPWORDS = {
    # document structure / common abbreviations
    "data", "gene", "genes", "table", "tables", "figure", "figures", "fig",
    "fig1", "fig2", "fig3", "fig4", "fig5", "suppl", "supp", "et al",
    # frequent English words that can appear capitalised at sentence start
    "shows", "show", "shown", "that", "with", "were", "was", "this", "these",
    "those", "such", "used", "use", "uses", "more", "most", "have", "has",
    "had", "also", "from", "been", "than", "then", "grew", "grow", "grown",
    "able", "acid", "acids", "the", "and", "for", "are", "not", "but", "can",
    "may", "its", "our", "their", "them", "they", "which", "when", "while",
    "where", "study", "studies", "results", "result", "both", "each", "after",
    "during", "between", "within", "using", "based", "however", "thus",
    "therefore", "here", "there", "other", "others", "first", "second",
    "third", "new", "two", "one", "three", "four", "five", "six", "seven",
    "eight", "nine", "ten", "all", "any", "some", "many", "few", "well",
    "high", "low", "large", "small", "found", "identify", "identified",
    "reported", "analysis", "analyses", "method", "methods", "protein",
    "proteins", "species", "strain", "strains", "fungi", "fungal",
    "mushroom", "mushrooms", "cell", "cells", "type", "types", "role",
    "roles", "level", "levels", "time", "year", "years", "also", "into",
    "over", "under", "about", "more", "less", "very", "much", "only",
    "same", "different", "total", "number", "part", "form", "forms",
    "case", "cases", "group", "groups", "line", "lines", "point", "points",
    "note", "notes", "value", "values", "name", "names", "order", "site",
    "sites", "site1", "site2", "table1", "table2", "data1", "data2",
    # Latin / sentence-starter words that slip through the capitalised branch
    "bona", "fide", "using", "here", "among", "these", "after", "based",
    "since", "despite", "although", "because", "during", "finally",
    "furthermore", "moreover", "overall", "together", "notably",
    "specifically", "recently", "currently", "importantly", "similarly",
    "interestingly", "however", "therefore", "thus", "then", "therefore",
    # common non-gene abbreviations / markers that look like ALLCAPS symbols
    "its1", "its2", "co2", "no3", "nh4", "so4", "po4", "dna", "rna",
    "pcr", "atp", "adp", "nad", "fad", "hplc", "lcms", "nmr", "sds",
    "page", "elisa", "spss", "sem", "tem", "gcms",
    # software / database names frequently capitalised in abstracts
    "pfam", "kegg", "blast", "uniprot", "genbank", "trinity", "spades",
    "megahit", "iqtree", "raxml", "mafft", "hmmer", "samtools", "bowtie",
    "hisat", "stringtie", "deseq", "edger", "limma", "cytoscape", "cluego",
}

def extract_gene_mentions(text, title=""):
    """
    Extract (gene_name, category) mentions from raw (original-case) text.

    Generic symbol patterns are matched case-sensitively and filtered through
    GENE_STOPWORDS; curated category patterns (development, mating, ...) are
    matched case-insensitively. Returns a set of (name, category) tuples,
    deduplicated on the lowercased name.
    """
    found = {}

    def _add(token, gene_cat):
        token = token.strip()
        if len(token) < 3 or len(token) > 20:
            return
        key = token.lower()
        if key in GENE_STOPWORDS:
            return
        found.setdefault(key, (token, gene_cat))

    for pattern, gene_cat in GENE_SYMBOL_PATTERNS:
        for match in re.finditer(pattern, text):
            _add(match.group(0), gene_cat)

    for pattern, gene_cat in GENE_PATTERNS:
        for match in re.finditer(pattern, text, re.IGNORECASE):
            _add(match.group(0), gene_cat)

    return set(found.values())


# ── EXPANDED curated gene patterns ──
GENE_PATTERNS = [
    # Development
    (r'\b(brlA|abaA|wetA|fluG|flb[A-E]|stuA|medA|rodA|dewA|con-[0-9]+|nsd[CD]|nosA|ganB|sfaD)\b', 'Development'),
    # Mating/Sexual
    (r'\b(MAT[AB]?[12]?[.-]?[12]?|ste[236789]|ste11|ste12|ste20|fus3|kss1|far1|hom[12]|clp1|pre[12]|mfa[12]|mfa)\b', 'Mating'),
    # Polarity/Cytoskeleton
    (r'\b(cdc[0-9]+|rac1|rho[1-5]|bem1|spa2|bud6|tea[14]|sep[1-9]|for3|myo[125]|arp[23]|cap[12]|cof1|pfy1|tpm[12])\b', 'Polarity'),
    # Cell wall/Chitin
    (r'\b(chs[A-E1-8]|chs[AB][12]?|fks[123]|gls[123]|crh[12]|gas[1-5]|agl|bgl[12]|chs|chitin synthase|glucan synthase)\b', 'Cell_wall'),
    # Secondary metabolism
    (r'\b(laeA|veA|velB|velC|vosA|pks|polyketide|nrps|nonribosomal|terpene synthase|cyclase|aflR|gliZ|tri[0-9]+|lov|eas|terpene cyclase)\b', '2nd_metabolism'),
    # Light/Circadian
    (r'\b(wc-[12]|wc1|wc2|vvd|frq|frh|fph|phy-[12]|cry[0-9]*|nop-1|sub-1|lov|pas|gata)\b', 'Light'),
    # Stress
    (r'\b(hsp[0-9]+|hsf1|hse1|cat[A-E1-9]|catalase|sod[1-5]|hog1|pbs2|sln1|nikA|skn7|ap1|atf1|pacC|pal[ABFHI])\b', 'Stress'),
    # MAPK/Signaling
    (r'\b(MAPK|MAP kinase|erk[12]|mkk[12]|mkkk|ste11|ste7|mpk[ABC1]|pmk1|cmk[12]|slt2|hog1|pbs2|ssk[12]|sho1|opa1|ras[12]|rasGAP|cdc25|sod[1-5]|yak1|sch9|tor[12]|pka[CR]|tpk[123]|bcy1)\b', 'Signaling'),
    # Hydrophobin
    (r'\b(hydrophobin|sc[34]|eas|rodlet|rodA|dewA|vmh|hyd[12]|hfb|HFB[I]+)\b', 'Hydrophobin'),
    # Wood decay
    (r'\b(laccase|lac[1-9]|mnp|LiP|MnP|lignin peroxidase|versatile peroxidase|dye-decolorizing|cellulase|cbh[12]|egl[1-9]|bgl[1-9]|xylanase|gh[0-9]+|AA[0-9]+|LPMO|CDH|cellobiose dehydrogenase|hemicellulase|endoglucanase)\b', 'Wood_decay'),
    # Cytochrome P450
    (r'\b(CYP[0-9]+|cytochrome P450|P450 monooxygenase|UGT[0-9]*|UDP-glucuronosyl|glutathione S-transferase|GST[0-9]*|sulfotransferase|SULT)\b', 'P450'),
    # Transporters
    (r'\b(ABC transporter|MFS transporter|MDR[0-9]*|PDR[0-9]*|CDR[0-9]*|SNQ2|YCF1|BPT1|YBT1|VMR1|NFT1|apt1|ptr2|gap1|mep[123]|amt[123]|aquaporin|AQY[12])\b', 'Transport'),
    # Virulence
    (r'\b(capsule|melanin|laccase|phospholipase[BC]|PLB1|urease|URE1|superoxide dismutase|SOD[12]|catalase|CAT[1-9]|cAMP|PKA|calcineurin|cna1|cnb1|crz1|HOG|RIM101|PAC|rim101|pacC)\b', 'Virulence'),
    # Autophagy/Proteostasis
    (r'\b(autophagy|atg[1-9][0-9]?|proteasome|ubiquitin|pre[1-9]|pup[123]|rpn[0-9]+|rpt[0-9]+|apoptosis|metacaspase|mca[12]|nuc1|aif1|ndi1)\b', 'Proteostasis'),
    # Epigenetics
    (r'\b(histone acetyltransferase|histone deacetylase|HDAC|GCN5|SAS[23]|ESA1|SIR2|HST[1-4]|RPD3|HOS[1-4]|HDA[1-9]|methyltransferase|SET[1-9]|COMPASS|PRC2|heterochromatin|HP1|swi6|clr4|dim-5|kmt[1-9])\b', 'Epigenetics'),
    # Metabolism
    (r'\b(HMG-CoA reductase|HMGR|HMG1|HMG2|squalene synthase|ERG9|squalene epoxidase|ERG1|lanosterol synthase|ERG7|CYP51|ERG11|FDFT1|FDPS|IDI1|MVD1|PMK|MVD|ergosterol)\b', 'Sterol_pathway'),
    # Transcription factors
    (r'\b(Zn[2]Cys[6]|zinc finger|bZIP|bHLH|Myb|GATA|HMG|homeodomain|C2H2|forkhead|HSF|MADS-box|APSES|RFX|CBF|NF-Y|ste12|tec1|dig1|dig2|mcm1|mat[alpha]1|matA1|phd1|efg1|cpkA|stuA|medA)\b', 'Transcription_factor'),
    # Kinases
    (r'\b(kinase|CDK|cyclin|cdc2|cdc28|nimA|nimX|plk1|polo kinase|Aurora|ipl1|ark1|NEK|nim-1|fin1|pom1|cdr1|cdr2|wee1|mik1|chk[12]|rad3|rad53|dun1|cds1)\b', 'Kinase_cycle'),
]

# ── EXPANDED queries — broader scope ──
QUERIES = [
    # Broad by phylum
    ("(Basidiomycota) AND (gene OR protein OR enzyme)", "Basidiomycota_general", 20),
    ("(Agaricomycetes) AND (genome OR sequence OR molecular)", "Agaricomycetes", 15),
    ("(Ustilaginomycotina OR Pucciniomycotina) AND (molecular OR genetic)", "Other_Basidio", 10),
    # Development & Morphology
    ("(fungi) AND (fruiting body development OR mushroom formation)", "Fruiting_body", 10),
    ("(Basidiomycota) AND (hyphal growth OR mycelial growth OR morphogenesis)", "Morphogenesis", 10),
    ("(fungi) AND (sporulation OR spore germination OR conidia)", "Sporulation", 10),
    # Mating & Sex
    ("(Basidiomycota) AND (mating type gene OR sexual development OR meiosis)", "Mating", 15),
    # Secondary metabolism
    ("(fungi) AND (secondary metabolite biosynthesis OR gene cluster)", "2nd_metabolism", 15),
    ("(Basidiomycota) AND (terpenoid OR polyketide OR alkaloid OR NRPS)", "Natural_products", 10),
    # Wood decay
    ("(Basidiomycota) AND (lignocellulose degradation OR CAZyme OR wood rot)", "Wood_decay", 15),
    ("(white rot OR brown rot) AND (fungi) AND (enzyme OR gene)", "Wood_rot_enzymes", 10),
    # Pathogenesis
    ("(Cryptococcus neoformans) AND (virulence OR pathogenesis OR host)", "Cryptococcus", 15),
    ("(Ustilago maydis) AND (pathogenicity OR tumor formation OR effector)", "Ustilago", 10),
    ("(Puccinia OR Melampsora) AND (rust fungus OR avirulence OR resistance)", "Rust", 10),
    ("(Malassezia) AND (skin OR dermatitis OR genome)", "Malassezia", 5),
    # Edible/Medicinal
    ("(mushroom cultivation) AND (Agaricus OR Pleurotus OR Lentinula OR Flammulina)", "Edible_mushrooms", 10),
    ("(Ganoderma OR Cordyceps OR Hericium OR Trametes) AND (bioactive OR medicinal)", "Medicinal_fungi", 10),
    # Signaling & Regulation
    ("(Basidiomycota) AND (signal transduction pathway)", "Signaling", 10),
    ("(fungal) AND (transcription factor OR gene regulation)", "Gene_regulation", 10),
    ("(Basidiomycota) AND (epigenetic OR chromatin OR histone modification)", "Epigenetics", 5),
    # Stress & Metabolism
    ("(fungi) AND (oxidative stress response OR antioxidant enzyme)", "Stress", 10),
    ("(Basidiomycota) AND (primary metabolism OR glycolysis OR respiration)", "Metabolism", 5),
    # Transport
    ("(fungal) AND (membrane transporter OR ABC transporter OR MFS)", "Transport", 10),
    # Omics/Tech
    ("(Basidiomycota) AND (transcriptome OR RNA-seq OR proteomics)", "Omics", 10),
    ("(Basidiomycota) AND (CRISPR OR gene knockout OR transformation)", "Methods", 5),
    # Symbiosis
    ("(mycorrhizal OR ectomycorrhizal) AND (fungi) AND (gene OR protein)", "Mycorrhiza", 10),
    # Biotechnology
    ("(Basidiomycota) AND (biotechnology OR enzyme production OR bioremediation)", "Biotech", 5),
]

# ── Streaming miner ──
def mine_papers(max_per_query=2000, db_path=f"{DC_DIR}/massive_literature_kg.db"):
    if os.path.exists(db_path): os.remove(db_path)
    db = sqlite3.connect(db_path)
    db.execute("PRAGMA journal_mode=WAL")
    db.execute("PRAGMA synchronous=OFF")
    db.execute("PRAGMA cache_size=-64000")  # 64MB cache
    db.execute("""CREATE TABLE nodes (node_id TEXT PRIMARY KEY, node_type TEXT,
        label TEXT, species TEXT, category TEXT, properties TEXT, source_pmid TEXT)""")
    db.execute("""CREATE TABLE edges (id INTEGER PRIMARY KEY AUTOINCREMENT,
        source_id TEXT, target_id TEXT, rel_type TEXT, properties TEXT, source_pmid TEXT)""")

    all_pmids = set()
    stats = Counter()
    t0 = time.time()
    total_papers = 0

    for query, category, pages in QUERIES:
        cursor_mark = '*'; papers_found = 0
        print(f"[{category}] ", end='', flush=True)

        for page in range(pages):
            try:
                params = {'query': query, 'resultType': 'core', 'pageSize': '200',
                          'format': 'json', 'cursorMark': cursor_mark}
                url = EPMC_API + '?' + urllib.parse.urlencode(params)
                req = urllib.request.Request(url, headers={'User-Agent': 'BasidioDC/4.0'})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    data = json.loads(resp.read())
                    papers = data.get('resultList', {}).get('result', [])
                    if not papers: break

                    for paper in papers:
                        pmid = paper.get('pmid', '')
                        if not pmid or pmid in all_pmids: continue
                        all_pmids.add(pmid)
                        papers_found += 1

                        title = (paper.get('title', '') or '')[:300]
                        abstract = (paper.get('abstractText', '') or '')[:2000]
                        if len(abstract) < 80: continue

                        # Publication node
                        pub_id = f"PUB_{pmid}"
                        db.execute("INSERT INTO nodes VALUES(?,?,?,?,?,?,?)",
                                   (pub_id, 'Publication', title, 'Basidiomycota', category,
                                    json.dumps({'pmcid': paper.get('pmcid', ''),
                                                'journal': paper.get('journalTitle', ''),
                                                'year': paper.get('pubYear', ''),
                                                'authors': (paper.get('authorString', '') or '')[:200]},
                                               ensure_ascii=False), pmid))
                        stats['Publication'] += 1

                        # Gene extraction (original case preserved for matching:
                        # the generic symbol pattern is case-sensitive and
                        # stopword-filtered; curated patterns match case-insensitively)
                        text = title + " " + abstract
                        genes_found = extract_gene_mentions(text, title)

                        for gname, gene_cat in genes_found:
                            gname_key = gname.lower()
                            gid = f"GENE_{hashlib.md5(gname_key.encode()).hexdigest()[:12]}"
                            db.execute("INSERT OR IGNORE INTO nodes VALUES(?,?,?,?,?,?,?)",
                                       (gid, 'Gene', gname, 'Basidiomycota', gene_cat,
                                        '{"extraction":"regex"}', pmid))
                            db.execute("INSERT INTO edges(source_id,target_id,rel_type,properties,source_pmid) VALUES(?,?,?,?,?)",
                                       (pub_id, gid, 'MENTIONS_GENE', f'{{"category":"{gene_cat}"}}', pmid))
                            stats['Gene'] += 1; stats['MENTIONS_GENE'] += 1

                        total_papers += 1

                    cursor_mark = data.get('nextCursorMark', cursor_mark)
            except Exception as e:
                if page == 0: print(f"ERR:{e}", end=' ')
                break

        db.commit()
        elapsed = time.time() - t0
        print(f"{papers_found} papers (total: {total_papers:,} in {elapsed:.0f}s)")

    db.commit()
    elapsed = time.time() - t0
    nc = db.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    ec = db.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
    nt = dict(db.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type ORDER BY COUNT(*) DESC").fetchall())
    gc = len(set(db.execute("SELECT label FROM nodes WHERE node_type='Gene'").fetchall()))

    print(f"\n{'='*60}")
    print(f"  MASSIVE LITERATURE MINING COMPLETE")
    print(f"{'='*60}")
    print(f"  Papers:        {total_papers:,}")
    print(f"  Unique genes:  {gc:,}")
    print(f"  Total nodes:   {nc:,}")
    print(f"  Total edges:   {ec:,}")
    for t, c in list(nt.items()):
        print(f"    {t:<20}: {c:>12,}")
    print(f"  Time:          {elapsed:.0f}s ({elapsed/60:.1f} min)")
    print(f"  Rate:          {total_papers/elapsed:.0f} papers/s")

    db.close()
    return total_papers, gc, nc, ec

if __name__ == '__main__':
    mine_papers(max_per_query=2000)

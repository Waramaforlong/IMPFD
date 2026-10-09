#!/usr/bin/env python3
"""Integrate ALL data sources → Unified Basidiomycota Virtual Cell"""
import os, sqlite3, json, time, hashlib
from collections import Counter

DC_DIR = os.environ.get("IMPFD_DC_DIR", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
os.makedirs(DC_DIR, exist_ok=True)

def get_db_stats(db_path):
    try:
        db = sqlite3.connect(db_path)
        n = db.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
        e = db.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
        nt = dict(db.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        db.close()
        return n, e, nt
    except: return 0, 0, {}

print("=" * 60)
print("  🍄 UNIFIED BASIDIOMYCOTA VIRTUAL CELL")
print("=" * 60)
t0 = time.time()

# ── Source databases ──
sources = {
    "UniProt_all_fungi": f"{DC_DIR}/fungal_full_kg.db",
    "Basidiomycota_proteins": f"{DC_DIR}/basidiomycota_expanded.db",
    "Literature_mined": f"{DC_DIR}/massive_literature_kg.db",
    "Development_genes": f"{DC_DIR}/fungal_development_kg.db",
    "Terpene_TPS": f"{DC_DIR}/fungal_knowledge_graph.db",
}

# Report sources
print("\nSource databases:")
total_src_nodes = 0; total_src_edges = 0
for name, path in sources.items():
    n, e, nt = get_db_stats(path)
    if n > 0:
        total_src_nodes += n; total_src_edges += e
        print(f"  {name}: {n:,} nodes, {e:,} edges")

print(f"  Total source: {total_src_nodes:,} nodes, {total_src_edges:,} edges")

# ── Create unified database ──
unified_path = f"{DC_DIR}/basidiomycota_virtual_cell.db"
if os.path.exists(unified_path): os.remove(unified_path)
udb = sqlite3.connect(unified_path)
udb.execute("PRAGMA journal_mode=WAL")
udb.execute("PRAGMA synchronous=OFF")
udb.execute("PRAGMA cache_size=-256000")
udb.execute("""CREATE TABLE nodes (
    node_id TEXT PRIMARY KEY, node_type TEXT, label TEXT,
    species TEXT, category TEXT, properties TEXT, source TEXT)""")
udb.execute("""CREATE TABLE edges (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    source_id TEXT, target_id TEXT, rel_type TEXT,
    properties TEXT, source TEXT)""")

# ── Merge all databases ──
node_sources = Counter(); edge_sources = Counter()
total_nodes = 0; total_edges = 0

for src_name, src_path in sources.items():
    print(f"\nMerging: {src_name}...")
    try:
        sdb = sqlite3.connect(src_path)

        # Check if this DB has 'properties' and 'source' columns
        cols = [c[1] for c in sdb.execute("PRAGMA table_info(nodes)").fetchall()]
        has_source = 'source' in str(cols)
        has_props = 'properties' in str(cols)
        has_category = 'category' in str(cols)
        has_species = 'species' in str(cols)

        # Copy nodes
        node_count = 0
        for row in sdb.execute("SELECT * FROM nodes"):
            nid, ntype, label = row[0], row[1], row[2]
            species = row[3] if has_species and len(row) > 3 and row[3] else "Basidiomycota"
            category = row[4] if has_category and len(row) > 4 and row[4] else ""
            props = row[5] if has_props and len(row) > 5 and row[5] else "{}"

            try:
                cur = udb.execute("INSERT OR IGNORE INTO nodes VALUES(?,?,?,?,?,?,?)",
                            (nid, ntype, str(label)[:400], str(species)[:200],
                             str(category)[:200], str(props)[:1000], src_name))
                # Count only rows actually inserted: INSERT OR IGNORE silently
                # skips duplicates (e.g. the same node id from several source
                # DBs), and those must not be reported as added rows.
                if cur.rowcount and cur.rowcount > 0:
                    node_count += cur.rowcount
            except:
                pass
        total_nodes += node_count

        # Copy edges
        edge_count = 0
        edge_cols = [c[1] for c in sdb.execute("PRAGMA table_info(edges)").fetchall()]
        for row in sdb.execute("SELECT * FROM edges"):
            if len(row) < 3: continue
            src_id = row[1]; tgt_id = row[2]; rel = row[3]
            props = row[4] if len(row) > 4 and row[4] else "{}"

            try:
                cur = udb.execute("INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) VALUES(?,?,?,?,?)",
                            (src_id, tgt_id, rel, str(props)[:500], src_name))
                if cur.rowcount and cur.rowcount > 0:
                    edge_count += cur.rowcount
            except:
                pass
        total_edges += edge_count

        sdb.close()
        print(f"  → Added {node_count:,} nodes, {edge_count:,} edges")
        node_sources[src_name] = node_count
        edge_sources[src_name] = edge_count

    except Exception as e:
        print(f"  → Error: {e}")

udb.commit()

# ── Add cross-references: link literature genes to UniProt proteins ──
print(f"\nLinking literature genes → UniProt proteins...")
linked = 0
lit_genes = udb.execute("SELECT node_id, label FROM nodes WHERE node_type='Gene' AND source='Literature_mined'").fetchall()
prot_genes = {}
for row in udb.execute("SELECT node_id, label, properties FROM nodes WHERE node_type='Protein' AND source='UniProt_all_fungi'"):
    try:
        props = json.loads(row[2] or '{}')
        gene_name = props.get('gene', '') or row[1]
        if gene_name:
            prot_genes[gene_name.lower()] = row[0]
    except: pass

for gid, gname in lit_genes:
    gname_lower = gname.lower()
    if gname_lower in prot_genes:
        pid = prot_genes[gname_lower]
        try:
            cur = udb.execute("INSERT OR IGNORE INTO edges(source_id,target_id,rel_type,properties,source) VALUES(?,?,?,?,?)",
                        (gid, pid, 'MATCHES_PROTEIN', '{"method":"gene_name_match"}', 'Integration'))
            if cur.rowcount and cur.rowcount > 0:
                linked += cur.rowcount
        except: pass

udb.commit()

# ── Build indexes ──
print(f"\nBuilding indexes...")
for idx in ["node_type", "species", "source"]:
    udb.execute(f"CREATE INDEX IF NOT EXISTS idx_{idx} ON nodes({idx})")
udb.execute("CREATE INDEX IF NOT EXISTS idx_edge_src ON edges(source_id)")
udb.execute("CREATE INDEX IF NOT EXISTS idx_edge_rel ON edges(rel_type)")

# ── Final Stats ──
final_n = udb.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
final_e = udb.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
nt = dict(udb.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type ORDER BY COUNT(*) DESC").fetchall())
et = dict(udb.execute("SELECT rel_type, COUNT(*) FROM edges GROUP BY rel_type ORDER BY COUNT(*) DESC").fetchall())
species_n = udb.execute("SELECT COUNT(DISTINCT species) FROM nodes WHERE species != ''").fetchone()[0]

print(f"\n{'='*60}")
print(f"  🍄 UNIFIED BASIDIOMYCOTA VIRTUAL CELL")
print(f"{'='*60}")
print(f"  Total nodes:    {final_n:,}")
print(f"  Total edges:    {final_e:,}")
print(f"  Node types:     {len(nt)}")
print(f"  Edge types:     {len(et)}")
print(f"  Species:        {species_n}")
print(f"  Cross-links:    {linked:,}")
print(f"  Time:           {time.time()-t0:.0f}s")
print(f"\n  Node types:")
for t, c in list(nt.items()):
    print(f"    {t:<25}: {c:>12,}")
print(f"\n  Top edge types:")
for t, c in list(et.items())[:10]:
    print(f"    {t:<25}: {c:>12,}")
print(f"\n  Database: {unified_path}")
print(f"  Size: {os.path.getsize(unified_path)/1e6:.0f} MB")

udb.close()

#!/usr/bin/env python3
"""
AI-Powered Query Interface for Fungal Digital Cell
Uses local Ollama LLM + Knowledge Graph for natural language Q&A
"""
import os, sys, json, sqlite3, requests, time
from collections import defaultdict

ROOT = os.environ.get("IMPFD_ROOT", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml")
DC_DIR = f"{ROOT}/fungal_digital_cell"

# Database path is configurable (env var IMPFD_AI_DB_PATH or the db_path
# constructor argument). No fallback data is invented when the DB is absent.
DB_PATH = os.environ.get("IMPFD_AI_DB_PATH", f"{DC_DIR}/fungal_knowledge_graph.db")

OLLAMA_URL = "http://localhost:11434/api/generate"
OLLAMA_MODEL = "qwen2.5:7b"  # Fast, capable, Chinese+English

class FungalDigitalCell:
    """AI-powered query interface for the fungal digital cell knowledge graph"""

    def __init__(self, db_path=None):
        self.db_path = db_path or DB_PATH
        if not os.path.exists(self.db_path):
            raise SystemExit(
                f"Knowledge graph database not found: {self.db_path}\n"
                f"Set IMPFD_AI_DB_PATH to the correct path, or pass db_path=... "
                f"when constructing FungalDigitalCell. Refusing to answer from an "
                f"empty database."
            )
        self.conn = sqlite3.connect(self.db_path)
        self.conn.row_factory = sqlite3.Row

        # Verify the database really contains the expected schema instead of
        # silently answering from an empty or wrong file.
        names = {row[0] for row in self.conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        if not {"nodes", "relationships"} <= names:
            raise SystemExit(
                f"Knowledge graph database {self.db_path} is empty or lacks the "
                f"expected 'nodes'/'relationships' tables (found: {sorted(names)}).\n"
                f"Set IMPFD_AI_DB_PATH to a populated database (or pass db_path=...)."
            )

        self.schema_info = self._get_schema_summary()

    def _get_schema_summary(self):
        c = self.conn.cursor()
        nodes = dict(c.execute("SELECT node_type, COUNT(*) FROM nodes GROUP BY node_type").fetchall())
        rels = dict(c.execute("SELECT rel_type, COUNT(*) FROM relationships GROUP BY rel_type").fetchall())
        return {"nodes": nodes, "relationships": rels,
                "total_nodes": sum(nodes.values()),
                "total_rels": sum(rels.values())}

    def _execute_sql(self, sql):
        """Execute SQL safely"""
        try:
            c = self.conn.cursor()
            rows = c.execute(sql).fetchall()
            return [dict(r) for r in rows]
        except Exception as e:
            return {"error": str(e)}

    def ask(self, question):
        """Natural language query using Ollama + KG"""
        schema_str = json.dumps(self.schema_info, indent=2)

        prompt = f"""You are a fungal biology knowledge graph assistant.
The knowledge graph has these node types and relationship types:

{schema_str}

NODE TYPES: Protein (with uniprot_id, sequence), Product (with smiles), Reaction (with enzyme info),
Domain (Pfam), Pathway (KEGG), Substrate, Enzyme_Class, Compound_Class, Taxonomy, GO_Term.

RELATIONSHIPS: PRODUCES (enzyme→product), CATALYZES (protein→reaction), CONSUMES (protein→substrate),
CLASSIFIED_AS (protein→enzyme_class), HAS_DOMAIN, IN_PATHWAY, IS_A, PARENT_TAXON, HAS_FUNCTION.
All nodes are tagged with species='Fungi'.

User question: {question}

Convert this question into a SQL query against the 'nodes' and 'relationships' tables.
The schema is:
  nodes(node_id TEXT, node_type TEXT, label TEXT, species TEXT, properties JSON)
  relationships(source_id TEXT, target_id TEXT, rel_type TEXT)

Return ONLY valid SQLite SQL. No explanation, no markdown, just the SQL query ending with semicolon.
If you cannot convert to SQL, return: NOSQL"""

        # Try Ollama
        try:
            resp = requests.post(OLLAMA_URL, json={
                "model": OLLAMA_MODEL,
                "prompt": prompt,
                "stream": False,
                "options": {"temperature": 0.1, "num_predict": 300}
            }, timeout=30)
            sql = resp.json().get("response", "").strip()
        except:
            sql = "NOSQL"

        if sql and sql != "NOSQL" and "SELECT" in sql.upper():
            # Clean SQL
            sql = sql.replace("```sql", "").replace("```", "").strip()
            if not sql.endswith(";"): sql += ";"
            try:
                results = self._execute_sql(sql)
                if isinstance(results, list) and len(results) > 0:
                    # Format results
                    return self._format_results(question, results, sql)
            except: pass

        # Fallback: pattern-based search
        return self._pattern_search(question)

    def _format_results(self, question, results, sql):
        """Format KG results into readable response"""
        n = len(results)
        if n == 0:
            return "No results found."

        # Summarize
        summary = f"Found {n} result(s).\n"

        if n <= 20:
            for i, row in enumerate(results[:20]):
                vals = ", ".join(f"{k}={v}" for k, v in list(row.items())[:5] if v)
                summary += f"  {i+1}. {vals}\n"
        else:
            # Aggregate
            keys = list(results[0].keys())
            for k in keys[:5]:
                vals = set()
                for r in results:
                    v = r.get(k)
                    if v: vals.add(str(v)[:50])
                if len(vals) <= 10:
                    summary += f"  {k}: {vals}\n"
                else:
                    summary += f"  {k}: {len(vals)} unique values\n"
            summary += f"  ... ({n} total rows)\n"
        return summary

    def _pattern_search(self, question):
        """Pattern-based fallback query"""
        q = question.lower()
        c = self.conn.cursor()

        if "count" in q and "protein" in q:
            n = c.execute("SELECT COUNT(*) FROM nodes WHERE node_type='Protein'").fetchone()[0]
            return f"The fungal digital cell contains {n:,} annotated proteins."

        if "product" in q or "metabolite" in q:
            rows = c.execute("""SELECT n2.label as product, COUNT(*) as enzymes
                FROM relationships r JOIN nodes n2 ON r.target_id = n2.node_id
                WHERE n2.node_type = 'Product' AND r.rel_type = 'PRODUCES'
                GROUP BY n2.label ORDER BY enzymes DESC LIMIT 10""").fetchall()
            return "Top products by enzyme count:\n" + "\n".join(
                f"  {r['product'][:50]}: {r['enzymes']} enzymes" for r in rows)

        if "triterpene" in q or "triterpenoid" in q:
            rows = c.execute("""SELECT n2.label as product, COUNT(*) as cnt
                FROM relationships r1 JOIN relationships r2 ON r1.source_id = r2.source_id
                JOIN nodes n1 ON r1.target_id = n1.node_id
                JOIN nodes n2 ON r2.target_id = n2.node_id
                WHERE n1.label = 'Triterpene Synthase' AND r1.rel_type='CLASSIFIED_AS'
                AND r2.rel_type='PRODUCES' AND n2.node_type='Product'
                GROUP BY n2.label ORDER BY cnt DESC LIMIT 10""").fetchall()
            if rows:
                return "Triterpene products:\n" + "\n".join(
                    f"  {r['product'][:50]}: {r['cnt']}" for r in rows)
            return (
                "No triterpene synthase records found in the knowledge graph "
                f"({self.db_path}).\n"
                "The requested data is unavailable — verify that the database "
                "path is correct and that the KG was populated with triterpene "
                "synthase annotations. No summary statistics are provided "
                "because none exist in this database."
            )

        if "pathway" in q:
            rows = c.execute("SELECT label, properties FROM nodes WHERE node_type='Pathway'").fetchall()
            return "Terpene biosynthesis pathways:\n" + "\n".join(
                f"  {r['label']}" for r in rows)

        if "domain" in q or "pfam" in q:
            rows = c.execute("SELECT label, properties FROM nodes WHERE node_type='Domain'").fetchall()
            return "Protein domains:\n" + "\n".join(
                f"  {r['label']}" for r in rows)

        if "stat" in q or "summary" in q:
            s = self.schema_info
            return (f"Fungal Digital Cell: {s['total_nodes']:,} nodes, {s['total_rels']:,} relationships\n"
                    f"Node types: {len(s['nodes'])} | Relationship types: {len(s['relationships'])}")

        # General search
        words = q.split()[:5]
        results = []
        for word in words:
            rows = c.execute("SELECT node_type, label FROM nodes WHERE label LIKE ? LIMIT 5",
                             (f"%{word}%",)).fetchall()
            results.extend(rows)
        if results:
            return "Matching entities:\n" + "\n".join(
                f"  [{r['node_type']}] {r['label'][:60]}" for r in results[:15])

        s = self.schema_info
        return (f"I found {s['total_nodes']:,} nodes across {len(s['nodes'])} entity types.\n"
                f"Try asking about: triterpene products, protein domains, pathways, or specific enzymes.")

    def close(self):
        self.conn.close()


# ═══════════════════════════════════════════════════════════════
# CLI Interface
# ═══════════════════════════════════════════════════════════════
def main():
    print("=" * 60)
    print("  🍄 FUNGAL DIGITAL CELL — AI Query Interface")
    print("=" * 60)
    print()

    fdc = FungalDigitalCell()
    stats = fdc.schema_info
    print(f"Knowledge Graph: {stats['total_nodes']:,} nodes | {stats['total_rels']:,} relationships | {len(stats['nodes'])} node types")
    print(f"Try commands: 'ask <question>' | 'stats' | 'help' | 'quit'")
    print()

    while True:
        try:
            cmd = input("🍄 > ").strip()
            if not cmd: continue
            if cmd == "quit" or cmd == "exit":
                break
            elif cmd == "stats":
                s = fdc.schema_info
                print(f"\nNodes: {s['total_nodes']:,}")
                for nt, cnt in sorted(s['nodes'].items(), key=lambda x: -x[1]):
                    print(f"  {nt}: {cnt:,}")
                print(f"\nRelationships: {s['total_rels']:,}")
                for rt, cnt in sorted(s['relationships'].items(), key=lambda x: -x[1]):
                    print(f"  {rt}: {cnt:,}")
            elif cmd == "help":
                print("Commands:")
                print("  ask <question>  — Natural language query (e.g., 'ask what triterpene products exist?')")
                print("  stats           — Show KG statistics")
                print("  quit            — Exit")
            elif cmd.startswith("ask "):
                question = cmd[4:]
                print(f"\n🔍 Querying: {question}")
                answer = fdc.ask(question)
                print(f"\n{answer}")
            else:
                # Try as direct question
                answer = fdc.ask(cmd)
                print(f"\n{answer}")
        except KeyboardInterrupt:
            break
        except Exception as e:
            print(f"Error: {e}")

    fdc.close()
    print("\nGoodbye!")

if __name__ == '__main__':
    main()

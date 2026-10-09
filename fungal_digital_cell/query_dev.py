#!/usr/bin/env python3
"""AI Query Interface for Fungal Development Knowledge Graph"""
import os
import sqlite3, json

DB_PATH = os.environ.get(
    "IMPFD_DEV_KG_DB",
    "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell/fungal_development_kg.db")

class DevQuery:
    def __init__(self):
        self.conn = sqlite3.connect(DB_PATH)
        self.conn.row_factory = sqlite3.Row

    def ask(self, q):
        ql = q.lower(); c = self.conn.cursor()

        if "gene" in ql and ("list" in ql or "all" in ql or "show" in ql):
            rows = c.execute("SELECT label, species, json_extract(properties,'$.function') as func FROM nodes WHERE node_type='Gene'").fetchall()
            return "\n".join(f"  {r['label']:<12} [{r['species'][:30]}] {r['func'][:80]}" for r in rows[:30])

        if "process" in ql or "developmental" in ql:
            rows = c.execute("SELECT label, species FROM nodes WHERE node_type='Developmental_Process'").fetchall()
            return "Developmental Processes:\n" + "\n".join(f"  • {r['label']}" for r in rows)

        if "pathway" in ql:
            rows = c.execute("""SELECT n.label as pathway, n2.label as process, COUNT(r2.target_id) as genes
                FROM nodes n LEFT JOIN relationships r ON n.node_id = r.target_id
                LEFT JOIN nodes n2 ON r.source_id = n2.node_id
                LEFT JOIN relationships r2 ON n.node_id = r2.target_id
                WHERE n.node_type='Pathway' GROUP BY n.node_id""").fetchall()
            return "Pathways:\n" + "\n".join(f"  • {r['pathway'][:50]} ({r['genes']} genes)" for r in rows)

        if "species" in ql or "model" in ql:
            rows = c.execute("SELECT label, json_extract(properties,'$.features') as features FROM nodes WHERE node_type='Species'").fetchall()
            return "Model Species:\n" + "\n".join(f"  • {r['label'][:40]}: {r['features'][:80]}" for r in rows)

        if "conidiation" in ql or "sporulation" in ql:
            rows = c.execute("""SELECT n.label as gene, n.species, json_extract(n.properties,'$.function') as func
                FROM relationships r JOIN nodes n ON r.source_id = n.node_id
                JOIN nodes p ON r.target_id = p.node_id
                WHERE p.label LIKE '%condiation%' AND r.rel_type='PARTICIPATES_IN'""").fetchall()
            return "Conidiation Genes:\n" + "\n".join(f"  {r['gene']:<12} [{r['species'][:25]}] {r['func'][:60]}" for r in rows)

        if "mating" in ql or "pheromone" in ql or "sexual" in ql:
            rows = c.execute("""SELECT n.label as gene, n.species, json_extract(n.properties,'$.function') as func
                FROM relationships r JOIN nodes n ON r.source_id = n.node_id
                JOIN nodes p ON r.target_id = p.node_id
                WHERE (p.label LIKE '%mating%' OR p.label LIKE '%sexual%') AND r.rel_type='PARTICIPATES_IN'""").fetchall()
            return "Mating/Sexual Development Genes:\n" + "\n".join(f"  {r['gene']:<12} [{r['species'][:20]}] {r['func'][:60]}" for r in rows)

        s = self._stats()
        return f"Fungal Development KG: {s['total_nodes']} nodes, {s['total_rels']} relationships.\nTry: 'list genes', 'show processes', 'conidiation', 'mating', 'pathways', 'species'"

    def _stats(self):
        c = self.conn.cursor()
        return {"total_nodes": c.execute("SELECT COUNT(*) FROM nodes").fetchone()[0],
                "total_rels": c.execute("SELECT COUNT(*) FROM relationships").fetchone()[0]}

if __name__ == '__main__':
    dq = DevQuery()
    for q in ["list genes", "show processes", "pathways", "species", "conidiation", "mating"]:
        print(f"\n{'='*50}\nQ: {q}\n{'='*50}")
        print(dq.ask(q))

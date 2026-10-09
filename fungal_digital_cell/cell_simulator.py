#!/usr/bin/env python3
"""
Basidiomycota Virtual Cell — Gene Interaction Network & Knockout Simulator
==========================================================================
1. Computes gene-gene associations from literature CO-OCCURRENCE in abstracts
   (genes mentioned in the same paper). These are text co-mention links, NOT
   experimentally determined genetic or physical interactions.
2. Builds a weighted co-occurrence network
3. Simulates gene knockout → predicts metabolic/pathway impact with simple
   rule-based heuristics (not flux balance analysis, not validated)
4. Uses local Ollama LLM for natural language queries about the simulation

HONESTY NOTES
-------------
* Severity scores are HEURISTIC: the weights are experience-set and are not
  calibrated against any experimental knockout dataset. Output field:
  heuristic_severity.
* Prediction confidence labels are "heuristic" throughout — no calibrated
  probabilities are produced.
"""
import os, sys, json, sqlite3, time, math, hashlib
from collections import defaultdict, Counter
import itertools

DC_DIR = os.environ.get("IMPFD_DC_DIR", "/home/genome2/workspace/Jiazy/claw/terpene_synthase_ml/fungal_digital_cell")
DB_PATH = f"{DC_DIR}/basidiomycota_virtual_cell.db"
SIM_DIR = f"{DC_DIR}/simulation"
os.makedirs(SIM_DIR, exist_ok=True)

# ═══════════════════════════════════════════════════════════════
# 1. GENE INTERACTION NETWORK BUILDER
# ═══════════════════════════════════════════════════════════════
class GeneInteractionNetwork:
    """Gene-gene association network from literature co-occurrence.

    Two genes are linked when they are mentioned in the same abstracts. This
    is a text co-mention (co-occurrence) signal and must not be interpreted as
    experimental evidence of a genetic or physical interaction.
    """

    def __init__(self, db_path=DB_PATH):
        self.db = sqlite3.connect(db_path)
        self.db.row_factory = sqlite3.Row
        self.interactions = defaultdict(lambda: defaultdict(float))
        self.gene_info = {}

    def compute_cooccurrence(self, min_co_papers=3, max_genes=5000):
        """Compute gene-gene co-occurrence from shared papers.
        Two genes mentioned in the same paper → potential functional relationship.
        Uses Jaccard similarity: |papers_both| / |papers_either|
        """
        print("Computing gene co-occurrence network...")
        t0 = time.time()

        # Get top genes by paper count
        top_genes = self.db.execute("""
            SELECT n.node_id, n.label, COUNT(e.source_id) as paper_count
            FROM nodes n JOIN edges e ON n.node_id = e.target_id
            WHERE n.node_type = 'Gene' AND e.rel_type = 'MENTIONS_GENE'
            GROUP BY n.node_id ORDER BY paper_count DESC
            LIMIT ?
        """, (max_genes,)).fetchall()

        gene_ids = [g['node_id'] for g in top_genes]
        gene_names = {g['node_id']: g['label'] for g in top_genes}
        gene_paper_count = {g['node_id']: g['paper_count'] for g in top_genes}
        print(f"  Top {len(gene_ids)} genes selected")

        # Get paper→gene edges for these genes
        paper_genes = defaultdict(set)
        batch_size = 100
        for i in range(0, len(gene_ids), batch_size):
            batch = gene_ids[i:i+batch_size]
            placeholders = ','.join(['?'] * len(batch))
            rows = self.db.execute(f"""
                SELECT e.source_id as paper, e.target_id as gene
                FROM edges e WHERE e.target_id IN ({placeholders})
                AND e.rel_type = 'MENTIONS_GENE'
            """, batch).fetchall()
            for row in rows:
                paper_genes[row['paper']].add(row['gene'])

            if i % 500 == 0:
                print(f"  Loading paper-gene index: {min(i+batch_size, len(gene_ids))}/{len(gene_ids)}")

        # Compute pairwise co-occurrence (only for pairs sharing papers)
        print(f"  Computing pairwise interactions...")
        pair_counts = Counter()
        gene_paper_sets = {}
        for gid in gene_ids:
            gene_paper_sets[gid] = set()

        for paper, genes in paper_genes.items():
            gene_list = list(genes & set(gene_ids))
            for g1, g2 in itertools.combinations(sorted(gene_list), 2):
                pair_counts[(g1, g2)] += 1
                gene_paper_sets[g1].add(paper)
                gene_paper_sets[g2].add(paper)

        # Compute Jaccard for significant pairs
        interactions = []
        for (g1, g2), co_count in pair_counts.items():
            if co_count >= min_co_papers:
                # Jaccard = intersection / union
                union = len(gene_paper_sets[g1] | gene_paper_sets[g2])
                jaccard = co_count / max(union, 1)
                interactions.append({
                    'gene_a': g1, 'gene_b': g2,
                    'co_papers': co_count,
                    'jaccard': round(jaccard, 4),
                    'gene_a_name': gene_names.get(g1, g1),
                    'gene_b_name': gene_names.get(g2, g2),
                    'gene_a_papers': len(gene_paper_sets[g1]),
                    'gene_b_papers': len(gene_paper_sets[g2]),
                })

        interactions.sort(key=lambda x: -x['jaccard'])
        elapsed = time.time() - t0

        # Store
        self.interaction_list = interactions
        self.gene_paper_sets = gene_paper_sets
        print(f"  Found {len(interactions):,} interactions (≥{min_co_papers} co-papers)")
        print(f"  Top interactions:")
        for ix in interactions[:10]:
            print(f"    {ix['gene_a_name'][:20]} ↔ {ix['gene_b_name'][:20]}: "
                  f"J={ix['jaccard']:.3f} ({ix['co_papers']} co-papers)")
        print(f"  Time: {elapsed:.0f}s")
        return interactions

    def get_neighbors(self, gene_id, min_jaccard=0.01):
        """Get interacting genes for a given gene"""
        neighbors = []
        for ix in self.interaction_list:
            if ix['jaccard'] < min_jaccard: continue
            if ix['gene_a'] == gene_id:
                neighbors.append((ix['gene_b'], ix['gene_b_name'], ix['jaccard'], ix['co_papers']))
            elif ix['gene_b'] == gene_id:
                neighbors.append((ix['gene_a'], ix['gene_a_name'], ix['jaccard'], ix['co_papers']))
        return sorted(neighbors, key=lambda x: -x[2])

    def save(self, path=f"{SIM_DIR}/gene_interactions.json"):
        with open(path, 'w') as f:
            json.dump(self.interaction_list[:50000], f, indent=2, ensure_ascii=False)
        print(f"  Saved {min(len(self.interaction_list), 50000)} interactions to {path}")


# ═══════════════════════════════════════════════════════════════
# 2. METABOLIC KNOCKOUT SIMULATOR
# ═══════════════════════════════════════════════════════════════
class KnockoutSimulator:
    """Simulate gene knockout and predict metabolic/network impact.

    All predictions are heuristic: they combine co-occurrence neighbourhoods,
    KG annotations and hand-set weights. No flux-balance or kinetic model is
    solved, and no prediction is experimentally validated.
    """

    def __init__(self, db_path=DB_PATH, interaction_net=None):
        self.db = sqlite3.connect(db_path)
        self.db.row_factory = sqlite3.Row
        self.net = interaction_net

        # Build gene→EC→reaction index
        self._build_indices()

    def _build_indices(self):
        """Build lookup indices from KG"""
        print("Building metabolic indices...")

        # Gene name → node_id
        self.gene_name_to_id = {}
        for row in self.db.execute("SELECT node_id, label FROM nodes WHERE node_type='Gene'"):
            self.gene_name_to_id[row['label'].lower()] = row['node_id']

        # EC → reactions (from MARTS-DB or literature)
        self.ec_to_reactions = defaultdict(list)
        for row in self.db.execute("""
            SELECT e.source_id as ec_node, n.label as reaction_label
            FROM edges e JOIN nodes n ON e.target_id = n.node_id
            WHERE n.node_type = 'Reaction' AND e.rel_type = 'CATALYZES'
        """):
            self.ec_to_reactions[row['ec_node']].append(row['reaction_label'])

        # Protein → EC numbers
        self.protein_to_ec = defaultdict(list)
        for row in self.db.execute("""
            SELECT e.source_id as protein, n.label as ec_label
            FROM edges e JOIN nodes n ON e.target_id = n.node_id
            WHERE n.node_type = 'EC_Number' AND e.rel_type = 'HAS_EC'
        """):
            self.protein_to_ec[row['protein']].append(row['ec_label'])

        # Gene → GO processes
        self.gene_to_go = defaultdict(list)
        for row in self.db.execute("""
            SELECT e.source_id as protein, n.label as go_label
            FROM edges e JOIN nodes n ON e.target_id = n.node_id
            WHERE n.node_type = 'GO_Term' AND e.rel_type = 'HAS_GO'
        """):
            self.gene_to_go[row['protein']].append(row['go_label'])

        # Pathway genes
        self.pathway_genes = defaultdict(list)
        for row in self.db.execute("""
            SELECT e.target_id as pathway, e.source_id as gene
            FROM edges e WHERE e.rel_type = 'PARTICIPATES_IN'
        """):
            self.pathway_genes[row['pathway']].append(row['gene'])

        # Gene→paper count (for impact estimation)
        self.gene_paper_count = {}
        for row in self.db.execute("""
            SELECT e.target_id as gene, COUNT(*) as cnt
            FROM edges e WHERE e.rel_type = 'MENTIONS_GENE' AND e.target_id LIKE 'GENE_%'
            GROUP BY e.target_id
        """):
            self.gene_paper_count[row['gene']] = row['cnt']

        print(f"  EC→Reactions: {len(self.ec_to_reactions)}")
        print(f"  Protein→EC: {len(self.protein_to_ec)}")
        print(f"  Gene→GO: {len(self.gene_to_go)}")

    def find_gene(self, gene_query):
        """Find gene by name or partial match"""
        matches = []
        q = gene_query.lower()
        for name, nid in self.gene_name_to_id.items():
            if q in name:
                matches.append((nid, name))
        return matches[:20]

    def knockout(self, gene_query, propagation_depth=2):
        """Simulate knockout of a gene and predict effects"""
        matches = self.find_gene(gene_query)
        if not matches:
            return {"error": f"Gene '{gene_query}' not found", "suggestions": []}

        target_gene_id, target_gene_name = matches[0]

        result = {
            "knocked_out": target_gene_name,
            "gene_id": target_gene_id,
            "timestamp": time.strftime('%F %T'),
            "direct_effects": {},
            "propagated_effects": [],
            "metabolic_impact": [],
            "pathway_impact": [],
            "affected_genes": [],
            "heuristic_severity": {},
        }

        # ── Direct effects (what this gene does) ──
        # Find EC numbers
        ec_list = self.protein_to_ec.get(target_gene_id, [])
        result["direct_effects"]["ec_numbers_lost"] = ec_list[:10]

        # Find reactions catalyzed
        reactions_affected = []
        for ec in ec_list:
            ec_node = f"EC_{ec}"
            reactions_affected.extend(self.ec_to_reactions.get(ec_node, []))
        result["direct_effects"]["reactions_lost"] = reactions_affected[:10]

        # Find GO processes
        go_list = self.gene_to_go.get(target_gene_id, [])
        result["direct_effects"]["go_processes_affected"] = go_list[:10]

        # ── Network propagation ──
        if self.net and hasattr(self.net, 'interaction_list'):
            affected = set()
            current_layer = {target_gene_id}

            for depth in range(propagation_depth):
                next_layer = set()
                for gid in current_layer:
                    neighbors = self.net.get_neighbors(gid, min_jaccard=0.02)
                    for ngid, nname, jaccard, co_papers in neighbors[:10]:  # Top 10 per gene
                        if ngid not in affected:
                            affected.add(ngid)
                            next_layer.add(ngid)
                            result["propagated_effects"].append({
                                "gene": nname,
                                "gene_id": ngid,
                                "distance": depth + 1,
                                "jaccard": round(jaccard, 4),
                                "co_papers": co_papers,
                            })
                current_layer = next_layer
                if not current_layer: break

            # Deduplicate and sort
            seen = set()
            unique = []
            for e in result["propagated_effects"]:
                if e['gene_id'] not in seen:
                    seen.add(e['gene_id'])
                    unique.append(e)
            result["propagated_effects"] = sorted(unique, key=lambda x: -x['jaccard'])[:30]

        # ── Metabolic pathway impact ──
        for pathway, genes in self.pathway_genes.items():
            if target_gene_id in genes:
                result["pathway_impact"].append({
                    "pathway_id": pathway,
                    "role": "direct participant",
                    "other_genes_in_pathway": len(genes) - 1,
                })

        # ── Affected genes (from interaction network) ──
        affected_ids = [e['gene_id'] for e in result['propagated_effects']]
        for gid in affected_ids:
            ecs = self.protein_to_ec.get(gid, [])
            gos = self.gene_to_go.get(gid, [])
            papers = self.gene_paper_count.get(gid, 0)
            if ecs or gos:
                result["affected_genes"].append({
                    "gene_id": gid,
                    "ec_lost": ecs[:3],
                    "go_affected": gos[:3],
                    "literature_evidence": papers,
                })

        # ── Heuristic severity score ──
        # Based on: number of EC lost + number of affected genes + pathway impact.
        # The weights below are experience-set heuristics (EC=3, propagated
        # gene=1, pathway=5, affected gene=2, paper count x0.1); they are not
        # calibrated against experimental knockout data.
        severity = len(ec_list) * 3
        severity += len(result['propagated_effects']) * 1
        severity += len(result['pathway_impact']) * 5
        severity += len(result['affected_genes']) * 2
        severity += self.gene_paper_count.get(target_gene_id, 0) * 0.1

        # Heuristic interpretation bands (model score only)
        if severity > 100:
            label = "HEURISTIC_HIGH"
            desc = "high heuristic score: many EC/annotations and co-occurrence neighbours"
        elif severity > 50:
            label = "HEURISTIC_MODERATE_HIGH"
            desc = "moderately high heuristic score: several pathways affected in the model"
        elif severity > 20:
            label = "HEURISTIC_MODERATE"
            desc = "moderate heuristic score: localized changes in the model"
        else:
            label = "HEURISTIC_LOW"
            desc = "low heuristic score: limited model impact"

        result["heuristic_severity"] = {
            "score": round(severity, 1),
            "label": label,
            "description": desc,
            "heuristic": True,
            "weights_note": ("Weights (EC=3, propagated gene=1, pathway=5, "
                             "affected gene=2, paper count x0.1) are experience-set "
                             "and not calibrated against experiments."),
        }

        return result

    def predict_metabolic_flux(self, knockout_result):
        """Predict how metabolic flux changes after knockout"""
        predictions = []
        ko = knockout_result

        # All confidence values are "heuristic": no calibrated probabilities
        # exist for these rule-based guesses.

        # 1. Substrate accumulation (reactions can't proceed)
        for rxn in ko.get("direct_effects", {}).get("reactions_lost", [])[:5]:
            predictions.append({
                "type": "SUBSTRATE_ACCUMULATION",
                "detail": f"Heuristic: substrates of '{rxn[:80]}' may accumulate",
                "confidence": "heuristic",
            })

        # 2. Product depletion
        for ec in ko.get("direct_effects", {}).get("ec_numbers_lost", [])[:5]:
            predictions.append({
                "type": "PRODUCT_DEPLETION",
                "detail": f"Heuristic: products of EC:{ec} may decrease",
                "confidence": "heuristic",
            })

        # 3. Pathway bottlenecks
        for pw in ko.get("pathway_impact", []):
            predictions.append({
                "type": "PATHWAY_BLOCK",
                "detail": f"Heuristic: pathway {pw['pathway_id'][:60]} may be blocked ({pw['other_genes_in_pathway']} other genes)",
                "confidence": "heuristic",
            })

        # 4. Compensatory upregulation (speculative)
        for aff in ko.get("affected_genes", [])[:5]:
            gos = aff.get("go_affected", [])
            if gos:
                predictions.append({
                    "type": "COMPENSATORY_RESPONSE",
                    "detail": f"Heuristic: gene {aff['gene_id'][:40]} may upregulate to compensate (GO: {gos[0]})",
                    "confidence": "heuristic",
                })

        return predictions


# ═══════════════════════════════════════════════════════════════
# 3. INTERACTIVE SIMULATOR
# ═══════════════════════════════════════════════════════════════
class CellSimulator:
    """Interactive virtual cell with heuristic knockout simulation.

    The underlying network is built from literature co-occurrence (text
    co-mention), not from experimental interaction data.
    """

    def __init__(self):
        print("Loading Basidiomycota Virtual Cell...")
        t0 = time.time()

        # Build or load interaction network
        net_path = f"{SIM_DIR}/gene_interactions.json"
        self.net = GeneInteractionNetwork()

        if os.path.exists(net_path):
            print("Loading cached interaction network...")
            with open(net_path) as f:
                self.net.interaction_list = json.load(f)
            print(f"  Loaded {len(self.net.interaction_list):,} interactions")
        else:
            print("Computing interaction network (first time, ~2-3 min)...")
            self.net.compute_cooccurrence(min_co_papers=3, max_genes=3000)
            self.net.save()

        self.sim = KnockoutSimulator(interaction_net=self.net)
        print(f"  Loaded in {time.time()-t0:.0f}s")

    def knockout(self, gene_name):
        """Simulate gene knockout"""
        print(f"\n{'='*60}")
        print(f"  🧬 KNOCKOUT SIMULATION: {gene_name}")
        print(f"{'='*60}")

        result = self.sim.knockout(gene_name)
        if "error" in result:
            print(f"  ❌ {result['error']}")
            if result.get('suggestions'):
                print(f"  Suggestions: {result['suggestions'][:5]}")
            return result

        hs = result.get('heuristic_severity', {})
        print(f"  Gene: {result['knocked_out']}")
        print(f"  Heuristic severity: {hs.get('label', 'N/A')} (score: {hs.get('score', 'N/A')})")

        # Direct effects
        de = result.get('direct_effects', {})
        print(f"\n  📍 DIRECT EFFECTS:")
        print(f"    EC numbers lost: {len(de.get('ec_numbers_lost', []))}")
        for ec in de.get('ec_numbers_lost', [])[:5]:
            print(f"      - EC:{ec}")
        print(f"    Reactions stopped: {len(de.get('reactions_lost', []))}")
        for rxn in de.get('reactions_lost', [])[:3]:
            print(f"      - {rxn[:100]}")
        print(f"    GO processes affected: {len(de.get('go_processes_affected', []))}")

        # Propagated effects
        pe = result.get('propagated_effects', [])
        print(f"\n  🔗 NETWORK PROPAGATION ({len(pe)} affected genes):")
        for e in pe[:10]:
            print(f"    {e['gene'][:30]} (distance={e['distance']}, J={e['jaccard']:.3f})")

        # Pathway impact
        pi = result.get('pathway_impact', [])
        print(f"\n  🛤️ PATHWAY IMPACT:")
        for p in pi[:5]:
            print(f"    {p['pathway_id'][:60]}: {p['role']}")

        # Metabolic predictions
        predictions = self.sim.predict_metabolic_flux(result)
        print(f"\n  🔮 PREDICTED METABOLIC CHANGES:")
        for pred in predictions[:10]:
            conf_icon = {'heuristic': '🟡'}.get(pred['confidence'], '⚪')
            print(f"    {conf_icon} [{pred['type']}] {pred['detail'][:120]}")

        return result

    def search_and_knockout(self, query):
        """Search for genes matching query, knockout the best match"""
        matches = self.sim.find_gene(query)
        if not matches:
            print(f"No genes found matching '{query}'")
            return None
        print(f"\nFound {len(matches)} matching genes:")
        for i, (gid, name) in enumerate(matches[:10]):
            ecs = self.sim.protein_to_ec.get(gid, [])
            papers = self.sim.gene_paper_count.get(gid, 0)
            print(f"  [{i}] {name} (EC:{len(ecs)}, papers:{papers})")

        if matches:
            return self.knockout(matches[0][1])
        return None


# ═══════════════════════════════════════════════════════════════
# CLI INTERFACE
# ═══════════════════════════════════════════════════════════════
def main():
    print("=" * 60)
    print("  🍄 BASIDIOMYCOTA VIRTUAL CELL — Knockout Simulator")
    print("=" * 60)

    cell = CellSimulator()

    # Demo knockouts
    demo_genes = ["brlA", "laeA", "wc-1", "MAT1-1-1", "cdc42", "pks"]
    for gene in demo_genes:
        try:
            cell.knockout(gene)
        except Exception as e:
            print(f"  {gene}: {e}")

    print(f"\n{'='*60}")
    print(f"  Interactive mode — type gene name to simulate knockout")
    print(f"  Commands: 'search <query>' | 'ko <gene>' | 'quit'")
    print(f"{'='*60}")

    while True:
        try:
            cmd = input("\n🧬 > ").strip()
            if not cmd: continue
            if cmd == 'quit' or cmd == 'exit': break
            elif cmd.startswith('ko '):
                cell.knockout(cmd[3:])
            elif cmd.startswith('search '):
                cell.search_and_knockout(cmd[7:])
            else:
                cell.search_and_knockout(cmd)
        except (KeyboardInterrupt, EOFError):
            break
        except Exception as e:
            print(f"Error: {e}")

    print("\nGoodbye!")

if __name__ == '__main__':
    main()

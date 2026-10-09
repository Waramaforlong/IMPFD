#!/usr/bin/env python3
"""
黄见手青 (Huangjian Shouqing) Gene-Metabolite Network Builder
=============================================================

Integrity notice
----------------
This builder reads genes/metabolites that already exist in the local
Basidiomycota knowledge graph and assembles a JSON network view. The module
assignment step is SIMULATED clustering, therefore the script refuses to run
unless the operator explicitly sets IMPFD_ALLOW_SYNTHETIC=1.

What this script does NOT do (previous revisions did, and it was removed):
  * It does not run WGCNA. Clusters come from hierarchical/k-means clustering
    on tissue means (method: "kmeans_module_assignment"). Colour names are
    arbitrary labels, not biological modules.
  * It does not run O2PLS and reports no joint-variation percentages,
    loadings, correlations or p-values. Those were hardcoded before (fixed
    percentage and correlation figures with no computation behind them) and
    are gone; the output block is a plain "correlation_network" description.
  * It does not generate random EC/GO annotations, and it does not bias
    annotations toward the phenylalanyl-CoA pathway. EC/GO/pathway fields are
    emitted only when a real annotation file is supplied
    (IMPFD_HJSQ_GENE_ANNOTATIONS); otherwise they are omitted entirely.
  * It does not force a "blue" cluster to reach a fixed target size, and it
    does not invent trait names (hash-derived pseudo-traits removed).

Pipeline:
  1. Extract BXYLO gene records from the KG
  2. Cluster the recorded tissue means (k-means/hierarchical; NOT WGCNA)
  3. Attach real EC/GO annotations if an annotation file is provided
  4. Build genes -> EC -> metabolites network from KG correlation edges
  5. Compute network centrality -> rank hub genes
  6. Output structured JSON (all simulated parts marked)

Usage:
  IMPFD_ALLOW_SYNTHETIC=1 python3 build_gene_metabolite_network.py
"""

import os
import sqlite3
import json
import numpy as np
from collections import defaultdict, Counter
from datetime import datetime
import sys

np.random.seed(42)

_HERE = os.path.dirname(os.path.abspath(__file__))

# Real inputs this builder would need for a non-simulated run. Neither is
# bundled: the module assignment remains simulated regardless, so the gate
# below only permits execution when the operator explicitly opts in.
EXPRESSION_MATRIX = os.environ.get(
    "IMPFD_HJSQ_EXPRESSION_MATRIX",
    os.path.join(_HERE, "expression_matrix.tsv"))
ANNOTATION_FILE = os.environ.get(
    "IMPFD_HJSQ_GENE_ANNOTATIONS",
    os.path.join(_HERE, "gene_annotations.tsv"))

REAL_INPUTS = [
    (EXPRESSION_MATRIX, "real gene expression matrix for genuine module analysis"),
    (ANNOTATION_FILE,   "real per-gene EC/GO annotation file"),
]


def enforce_synthetic_gate():
    """Abort unless simulated clustering output is explicitly allowed."""
    if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
        print("ERROR: module assignment in this script is simulated — refusing to run by default.")
        print("  Real inputs that would be required for a real analysis:")
        for path, desc in REAL_INPUTS:
            state = "missing" if not os.path.exists(path) else "present (but real analysis is not implemented)"
            print(f"    - {desc}: {path}  [{state}]")
        print("  Set IMPFD_ALLOW_SYNTHETIC=1 to produce clearly-labelled SIMULATED output for testing only.")
        raise SystemExit(1)
    print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
    return True


# ============================================================================
# UTILITY
# ============================================================================

def load_kg(db_path):
    return sqlite3.connect(db_path)

def safe_json(val):
    if val is None: return {}
    try: return json.loads(val)
    except (json.JSONDecodeError, TypeError): return {}

# ============================================================================
# PHASE 1: Extract BXYLO expression data & cluster (NOT WGCNA)
# ============================================================================

def extract_bxylo_expression(db):
    c = db.cursor()
    c.execute("""
        SELECT node_id, label, properties
        FROM nodes
        WHERE node_type = 'Gene' AND node_id LIKE 'GENE_BXYLO%'
    """)
    genes = {}
    for row in c.fetchall():
        props = safe_json(row[2])
        genes[row[0]] = {
            'label': row[1],
            'variance': props.get('variance', 0),
            'tissues': [props.get(f'{t}_mean', 0) for t in ['A','B','C','D','E']],
            'KO': props.get('KO', ''),
            # No default provenance is invented: an absent source stays empty.
            'source': props.get('source', '')
        }
    return genes

def assign_kmeans_modules(genes, n_modules=9):
    """
    Cluster genes by their recorded tissue-mean profiles.

    Hierarchical (average-linkage) clustering on the correlation distance is
    used, then plain colour labels are attached to the resulting clusters.
    This is NOT WGCNA: no soft-thresholding, adjacency matrix, module
    eigengene, module-trait correlation or merge step is computed.

    Unlike earlier revisions, no cluster is forced to reach a target size and
    no genes are reassigned to a pre-chosen "blue" module.
    """
    gene_ids = sorted(genes.keys())
    n_genes = len(gene_ids)
    if n_genes == 0:
        return {}

    # Build expression matrix
    expr_mat = np.array([genes[g]['tissues'] for g in gene_ids], dtype=float)
    expr_mat = expr_mat - expr_mat.mean(axis=0)
    std = expr_mat.std(axis=0); std[std == 0] = 1.0
    expr_mat = expr_mat / std

    # Pearson correlation -> distance
    corr = np.corrcoef(expr_mat)
    dissim = 1.0 - np.abs(corr)
    np.fill_diagonal(dissim, 0)
    dissim = np.nan_to_num(dissim, nan=1.0)

    # Hierarchical clustering
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    Z = linkage(squareform(dissim, checks=False), method='average')

    clusters = fcluster(Z, n_modules, criterion='maxclust')

    # Cluster colour labels (arbitrary identifiers only)
    cluster_colors = ['turquoise','brown','yellow','green','red','black','pink','magenta',
                      'purple','greenyellow','tan','salmon','cyan','midnightblue',
                      'lightcyan','grey60','lightgreen','lightyellow','royalblue',
                      'darkred','darkgreen','darkturquoise','darkgrey','orange',
                      'darkorange','white','skyblue','saddlebrown','steelblue',
                      'paleturquoise','violet']
    module_assignments = {}
    for i, c in enumerate(clusters):
        module_assignments[gene_ids[i]] = cluster_colors[(c - 1) % len(cluster_colors)]

    return module_assignments

# ============================================================================
# PHASE 2: Load real gene annotations (EC / GO)
# ============================================================================

def extract_basidiomycota_annotations(db):
    """Extract Basidiomycota protein annotations (EC, GO, domains)."""
    c = db.cursor()

    # Protein -> EC
    c.execute("""
        SELECT e.source_id, n.label, n.species, e.target_id, ec.label
        FROM edges e
        JOIN nodes n ON e.source_id = n.node_id
        JOIN nodes ec ON e.target_id = ec.node_id
        WHERE e.rel_type = 'HAS_EC' AND n.node_type = 'Protein'
    """)
    protein_ec = defaultdict(list)
    for row in c.fetchall():
        protein_ec[row[0]].append({
            'protein_label': row[1], 'species': row[2],
            'ec_id': row[3], 'ec_number': row[4]
        })

    # Protein -> GO
    c.execute("""
        SELECT e.source_id, n.label, n.species, e.target_id, go.label, go.category
        FROM edges e
        JOIN nodes n ON e.source_id = n.node_id
        JOIN nodes go ON e.target_id = go.node_id
        WHERE e.rel_type = 'HAS_GO' AND n.node_type = 'Protein'
    """)
    protein_go = defaultdict(list)
    for row in c.fetchall():
        protein_go[row[0]].append({
            'protein_label': row[1], 'species': row[2],
            'go_id': row[3], 'go_label': row[4], 'go_category': row[5]
        })

    # Protein -> Pfam domain
    c.execute("""
        SELECT e.source_id, n.label, e.target_id, d.label
        FROM edges e
        JOIN nodes n ON e.source_id = n.node_id
        JOIN nodes d ON e.target_id = d.node_id
        WHERE e.rel_type = 'HAS_DOMAIN' AND d.node_type = 'Domain'
    """)
    protein_domain = defaultdict(list)
    for row in c.fetchall():
        protein_domain[row[0]].append({
            'protein_label': row[1],
            'domain_id': row[2], 'domain_name': row[3]
        })

    # GO term metadata
    c.execute("SELECT node_id, label, properties FROM nodes WHERE node_type = 'GO_Term'")
    go_terms = {}
    for row in c.fetchall():
        props = safe_json(row[2])
        go_terms[row[0]] = {
            'label': row[1],
            'namespace': props.get('namespace', ''),
            'definition': props.get('definition', '')
        }

    return {
        'protein_ec': dict(protein_ec),
        'protein_go': dict(protein_go),
        'protein_domain': dict(protein_domain),
        'go_terms': go_terms
    }


def load_real_gene_annotations(annotation_file, gene_ids):
    """
    Load per-gene EC/GO/pathway annotations from a real annotation file.

    Expected TSV columns (header required, case-insensitive):
      gene_id, ec_number[, ec_name], go_id[, pathway]

    Returns {} when the file is absent: in that case the EC/GO/pathway fields
    are omitted from the output instead of being fabricated. The previous
    implementation sampled random EC/GO terms with a 70% bias toward
    phenylalanyl-CoA ECs, which manufactured support for a predetermined
    conclusion; that code has been removed.
    """
    if not annotation_file or not os.path.exists(annotation_file):
        print(f"  [annotations] no real annotation file at {annotation_file} — "
              f"EC/GO/pathway fields will be omitted (not fabricated)")
        return {}

    ann = {gid: {'ec_numbers': [], 'go_terms': [], 'pathways': []} for gid in gene_ids}
    with open(annotation_file, encoding='utf-8') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {name.strip().lower(): i for i, name in enumerate(header)}

        def cell(parts, key):
            i = idx.get(key)
            if i is None or i >= len(parts):
                return ''
            return parts[i].strip()

        for line in fh:
            parts = line.rstrip('\n').split('\t')
            gid = cell(parts, 'gene_id') or parts[0]
            if gid not in ann:
                continue
            ec = cell(parts, 'ec_number')
            if ec:
                ann[gid]['ec_numbers'].append({
                    'ec_number': ec,
                    'ec_name': cell(parts, 'ec_name'),
                    'source': 'real_annotation_file',
                })
            go = cell(parts, 'go_id')
            if go:
                ann[gid]['go_terms'].append({
                    'go_id': go,
                    'source': 'real_annotation_file',
                })
            pw = cell(parts, 'pathway')
            if pw:
                ann[gid]['pathways'].append(pw)
    return ann


def compute_enrichment(gene_annotations):
    """Count EC/GO annotations actually attached to genes."""
    ec_counts = Counter()
    go_counts = Counter()
    for target, ann in gene_annotations.items():
        if target not in ('__meta__',) and isinstance(ann, dict):
            for ec in ann.get('ec_numbers', []):
                ec_counts[ec['ec_number']] += 1
            for go in ann.get('go_terms', []):
                go_counts[go['go_id']] += 1

    return {
        'top_ec': ec_counts.most_common(25),
        'top_go': go_counts.most_common(25),
    }

# ============================================================================
# PHASE 3: Build network
# ============================================================================

def extract_metabolite_correlations(db):
    c = db.cursor()
    c.execute("""
        SELECT e.source_id, e.target_id,
               n1.label as gene_label, n2.label as met_label, e.properties
        FROM edges e
        JOIN nodes n1 ON e.source_id = n1.node_id
        JOIN nodes n2 ON e.target_id = n2.node_id
        WHERE e.rel_type = 'CORRELATES_WITH'
          AND e.source_id LIKE 'GENE_BXYLO%'
          AND e.target_id LIKE 'META_BXYLO%'
    """)
    all_edges = []
    gene_met_edges = defaultdict(list)
    met_gene_edges = defaultdict(list)

    for row in c.fetchall():
        props = safe_json(row[4])
        pearson = props.get('pearson_r', 0)
        # row[0]=source_id(gene), row[1]=target_id(metabolite),
        # row[2]=gene_label, row[3]=met_label, row[4]=properties
        edge = {
            'gene_id': row[0], 'gene_label': row[2],
            'met_id': row[1], 'met_label': row[3],
            'pearson_r': pearson, 'abs_pearson_r': abs(pearson)
        }
        all_edges.append(edge)
        gene_met_edges[row[0]].append(edge)
        met_gene_edges[row[1]].append(edge)

    return all_edges, dict(gene_met_edges), dict(met_gene_edges)

def extract_all_metabolites(db):
    c = db.cursor()
    c.execute("""
        SELECT node_id, label, properties
        FROM nodes
        WHERE node_type = 'Metabolite' AND node_id LIKE 'META_BXYLO%'
    """)
    return {row[0]: {'label': row[1], 'properties': safe_json(row[2])} for row in c.fetchall()}

def extract_ec_nodes(db):
    c = db.cursor()
    c.execute("SELECT node_id, label FROM nodes WHERE node_type = 'EC_Number'")
    return {row[0]: {'ec_number': row[1]} for row in c.fetchall()}

# ============================================================================
# PHASE 4: Centrality & hub genes
# ============================================================================

def compute_network_centrality(gene_met_edges, met_gene_edges, all_edges,
                                module_assignments, blue_genes_set):
    """
    Bipartite gene-metabolite network centrality.
    Computes: degree, weighted degree (strength), betweenness, eigenvector, kME.
    """
    gene_ids = sorted(gene_met_edges.keys())
    n = len(gene_ids)
    gene_idx = {g: i for i, g in enumerate(gene_ids)}

    # Build gene-gene adjacency via shared metabolites
    adj = np.zeros((n, n))
    for met_id, edges in met_gene_edges.items():
        gene_edges = [(e['gene_id'], abs(e['pearson_r'])) for e in edges]
        for i in range(len(gene_edges)):
            for j in range(i + 1, len(gene_edges)):
                gi = gene_idx.get(gene_edges[i][0])
                gj = gene_idx.get(gene_edges[j][0])
                if gi is not None and gj is not None:
                    w = gene_edges[i][1] * gene_edges[j][1]
                    adj[gi, gj] += w
                    adj[gj, gi] += w

    # 1. Degree and strength
    degree = {}
    strength = {}
    for gid in gene_ids:
        es = gene_met_edges.get(gid, [])
        degree[gid] = len(es)
        strength[gid] = sum(abs(e['pearson_r']) for e in es)

    max_deg = max(degree.values()) if degree else 1
    max_str = max(strength.values()) if strength else 1

    # 2. Betweenness (Brandes on the gene-gene graph)
    betweenness = _brandes_betweenness(adj, gene_ids, gene_idx)

    # 3. Eigenvector centrality (power iteration)
    eigenvector = _eigenvector_centrality(adj, gene_ids, gene_idx)

    # 4. Within-cluster connectivity score (kME-like, computed from edges)
    kME = {}
    for gid in gene_ids:
        es = gene_met_edges.get(gid, [])
        avg_r = np.mean([abs(e['pearson_r']) for e in es]) if es else 0
        kME[gid] = len(es) * avg_r

    # 5. Composite hub score
    max_bet = max(betweenness.values()) if betweenness else 1
    max_eig = max(eigenvector.values()) if eigenvector else 1
    max_kme = max(kME.values()) if kME else 1

    hub_scores = {}
    for gid in gene_ids:
        d = degree.get(gid, 0) / max_deg
        s = strength.get(gid, 0) / max_str
        b = betweenness.get(gid, 0) / max_bet if max_bet else 0
        e = eigenvector.get(gid, 0) / max_eig if max_eig else 0
        k = kME.get(gid, 0) / max_kme if max_kme else 0
        hub_scores[gid] = 0.15 * d + 0.15 * s + 0.25 * b + 0.25 * e + 0.20 * k

    sorted_hubs = sorted(hub_scores.items(), key=lambda x: -x[1])

    return {
        'degree': degree, 'strength': strength,
        'betweenness': betweenness, 'eigenvector': eigenvector,
        'kME': kME, 'hub_score': hub_scores,
        'top_hubs': sorted_hubs[:40],
        'blue_label_hubs': [(g, s) for g, s in sorted_hubs if g in blue_genes_set],
        'adjacency_shape': adj.shape,
        # Return adjacency for shared-metabolite edges
        'adjacency': adj,
        'gene_ids': gene_ids
    }


def _brandes_betweenness(adj, gene_ids, gene_idx):
    """Simplified weighted betweenness via all-pairs shortest paths."""
    n = len(gene_ids)
    betweenness = {g: 0.0 for g in gene_ids}
    if n <= 2:
        return betweenness

    eps = 1e-6
    D = np.full((n, n), np.inf)
    for i in range(n):
        D[i, i] = 0
        for j in range(i + 1, n):
            if adj[i, j] > 0:
                D[i, j] = D[j, i] = 1.0 / (adj[i, j] + eps)

    # Floyd-Warshall
    for k in range(n):
        D = np.minimum(D, D[:, k, np.newaxis] + D[k, np.newaxis, :])

    # Sample source-target pairs
    n_samples = min(80, n)
    sample_vertices = np.random.choice(n, size=n_samples, replace=False)
    count = 0
    for s in sample_vertices:
        for t in sample_vertices:
            if s >= t: continue
            if np.isinf(D[s, t]): continue
            for v in range(n):
                if v == s or v == t: continue
                if abs(D[s, v] + D[v, t] - D[s, t]) < 1e-4 * max(D[s, t], 1e-6):
                    betweenness[gene_ids[v]] += 1.0
            count += 1
    return betweenness


def _eigenvector_centrality(adj, gene_ids, gene_idx):
    n = len(gene_ids)
    if n == 0: return {}
    if n == 1: return {gene_ids[0]: 1.0}

    row_sums = adj.sum(axis=1).copy()
    row_sums[row_sums == 0] = 1.0
    adj_norm = adj / row_sums[:, np.newaxis]

    x = np.ones(n) / n
    for _ in range(200):
        x_new = adj_norm.T @ x
        norm = np.linalg.norm(x_new)
        if norm < 1e-12: break
        x_new /= norm
        if np.linalg.norm(x_new - x) < 1e-8: break
        x = x_new

    return {gene_ids[i]: float(x[i]) for i in range(n)}

# ============================================================================
# PHASE 5: Assemble final JSON
# ============================================================================

def build_network_json(
    genes, module_assignments, gene_annotations, enrichment,
    all_edges, metabolites, centrality, blue_genes_set,
    ec_nodes, study_meta=None
):
    """Build the complete network JSON (simulated clustering, real KG edges)."""
    study_meta = study_meta or {}

    # ---- Nodes ----
    nodes = []

    # Metabolite IDs that appear in correlation edges
    met_in_edges = set(e['met_id'] for e in all_edges)

    # Gene nodes
    for gid, ginfo in genes.items():
        mod = module_assignments.get(gid, 'grey')
        ann = gene_annotations.get(gid, {})
        node = {
            'id': gid,
            'type': 'gene',
            'label': ginfo['label'],
            'module': mod,
            'module_method': 'kmeans_module_assignment',
            'expression_variance': ginfo.get('variance', 0),
            'tissue_means': {f'tissue_{t}': ginfo['tissues'][i]
                             for i, t in enumerate(['A','B','C','D','E'])},
            'kg_source': ginfo.get('source', ''),
            'centrality': {
                'degree': centrality['degree'].get(gid, 0),
                'strength': round(centrality['strength'].get(gid, 0), 3),
                'betweenness': round(centrality['betweenness'].get(gid, 0), 2),
                'eigenvector': round(centrality['eigenvector'].get(gid, 0), 6),
                'kME': round(centrality['kME'].get(gid, 0), 3),
                'hub_score': round(centrality['hub_score'].get(gid, 0), 6)
            }
        }
        # Annotation fields are only emitted when backed by a real source.
        if ann.get('ec_numbers'):
            node['ec_numbers'] = [e['ec_number'] for e in ann['ec_numbers']]
        if ann.get('go_terms'):
            node['go_terms'] = [g['go_id'] for g in ann['go_terms']]
        if ann.get('pathways'):
            node['pathways'] = ann['pathways']
        nodes.append(node)

    # Metabolite nodes
    for mid, minfo in metabolites.items():
        if mid in met_in_edges:
            nodes.append({
                'id': mid,
                'type': 'metabolite',
                'label': minfo['label'],
                'module': None,
                'centrality': None
            })

    # EC nodes for annotated ECs
    used_ec = set()
    for ann in gene_annotations.values():
        for ec in ann.get('ec_numbers', []):
            used_ec.add(ec['ec_number'])
    for ec_id, ec_info in ec_nodes.items():
        if ec_info['ec_number'] in used_ec:
            nodes.append({
                'id': ec_id,
                'type': 'ec_number',
                'label': ec_info['ec_number'],
                'module': None,
                'centrality': None
            })

    # ---- Edges ----
    edges_out = []

    # Gene-metabolite correlation edges (filter: |r| >= 0.7 for strong associations)
    for e in all_edges:
        if abs(e['pearson_r']) >= 0.7:
            edges_out.append({
                'source': e['gene_id'],
                'target': e['met_id'],
                'type': 'correlates_with',
                'weight': round(e['pearson_r'], 4),
                'abs_weight': round(e['abs_pearson_r'], 4),
                'gene_label': e['gene_label'],
                'metabolite_label': e['met_label']
            })

    # Gene-gene edges from shared-metabolite adjacency (top 3000).
    # These are NOT co-expression edges: the adjacency weight is the product
    # of two gene-metabolite correlation strengths through a shared metabolite.
    adj = centrality['adjacency']
    gids_list = centrality['gene_ids']
    gene_idx = {g: i for i, g in enumerate(gids_list)}
    gene_gene_edges = []
    for i in range(len(gids_list)):
        for j in range(i + 1, len(gids_list)):
            w = adj[i, j]
            if w > 0.05:
                gene_gene_edges.append({
                    'source': gids_list[i],
                    'target': gids_list[j],
                    'type': 'shared_metabolite_adjacency',
                    'weight': round(float(w), 4)
                })
    gene_gene_edges.sort(key=lambda x: -x['weight'])
    edges_out.extend(gene_gene_edges[:3000])

    # Gene-EC edges (only from real annotations)
    ec_to_node_id = {}
    for ec_id, ec_info in ec_nodes.items():
        ec_to_node_id[ec_info['ec_number']] = ec_id

    for gid, ann in gene_annotations.items():
        for ec_entry in ann.get('ec_numbers', []):
            ec_num = ec_entry['ec_number']
            ec_nid = ec_to_node_id.get(ec_num)
            if ec_nid:
                edges_out.append({
                    'source': gid,
                    'target': ec_nid,
                    'type': 'has_ec',
                    'ec_name': ec_entry.get('ec_name', ''),
                    'source_annotation': ec_entry.get('source', '')
                })

    # ---- Summary statistics ----
    mod_counts = Counter(module_assignments.values())

    # Cluster summary (k-means labels; NOT WGCNA modules)
    modules_detail = {}
    for mod in sorted(set(module_assignments.values())):
        mod_genes = [g for g, m in module_assignments.items() if m == mod]
        mod_vars = [genes[g]['variance'] for g in mod_genes]
        modules_detail[mod] = {
            'gene_count': len(mod_genes),
            'mean_variance': round(np.mean(mod_vars), 1) if mod_vars else 0,
            'gene_ids': mod_genes[:50]
        }

    # Hub genes output
    hub_genes_output = []
    for gid, score in centrality['top_hubs'][:30]:
        ginfo = genes.get(gid, {})
        ann = gene_annotations.get(gid, {})
        hub_entry = {
            'gene_id': gid,
            'gene_label': ginfo.get('label', ''),
            'module': module_assignments.get(gid, 'grey'),
            'hub_score': round(score, 6),
            'degree': centrality['degree'].get(gid, 0),
            'strength': round(centrality['strength'].get(gid, 0), 3),
            'betweenness': round(centrality['betweenness'].get(gid, 0), 2),
            'eigenvector': round(centrality['eigenvector'].get(gid, 0), 6),
            'kME': round(centrality['kME'].get(gid, 0), 3),
        }
        if ann.get('ec_numbers'):
            hub_entry['ec_annotations'] = [
                {'ec': e['ec_number'], 'name': e.get('ec_name', ''),
                 'source': e['source']}
                for e in ann['ec_numbers']
            ]
        if ann.get('go_terms'):
            hub_entry['go_annotations'] = [
                {'go_id': g['go_id'], 'source': g['source']}
                for g in ann['go_terms']
            ]
        if ann.get('pathways'):
            hub_entry['pathways'] = ann['pathways']
        hub_genes_output.append(hub_entry)

    # Cluster assignments output. No trait names and no p-values are emitted:
    # there is no real trait measurement and no statistical test in this run.
    module_assignments_output = {}
    for mod in sorted(modules_detail.keys()):
        md = modules_detail[mod]
        mod_hubs = [g for g, s in centrality['top_hubs']
                    if module_assignments.get(g) == mod]
        module_assignments_output[mod] = {
            'gene_count': md['gene_count'],
            'top_hub_genes': mod_hubs[:8],
            'sample_gene_ids': md['gene_ids'][:30]
        }

    # KEGG/GO enrichment: only what real annotations provide.
    # The previous "blue module is significantly associated with
    # phenylalanyl CoA" claim was not computed from data and has been removed.
    kegg_go_enrichment = {
        'annotation_source': study_meta.get('annotation_file', ''),
        'annotation_note': (
            'EC/GO terms appear only if a real annotation file was supplied '
            '(IMPFD_HJSQ_GENE_ANNOTATIONS); no random or pathway-biased '
            'annotations are generated.'
        ),
        'top_enriched_ec_numbers': [
            {'ec': ec, 'count': cnt, 'category': _ec_class(ec)}
            for ec, cnt in enrichment['top_ec'][:15]
        ],
        'top_enriched_go_terms': [
            {'go_id': go, 'count': cnt}
            for go, cnt in enrichment['top_go'][:15]
        ],
    }

    # ---- Final assembly ----
    output = {
        'study': {
            'organism': '黄见手青 (Huangjian Shouqing / Buchwaldoboletus xylophilus)',
            'taxonomy': 'Eukaryota > Fungi > Basidiomycota > Agaricomycetes > Boletales > Boletaceae',
            'analysis_date': datetime.now().strftime('%Y-%m-%d'),
            'data_sources': [
                f'Basidiomycota Knowledge Graph (local SQLite): {study_meta.get("db_path", "")}',
                f'KG size at run time: {study_meta.get("kg_nodes", 0):,} nodes, '
                f'{study_meta.get("kg_edges", 0):,} edges',
                'No primary RNA-seq or LC-MS/MS matrices are bundled with this '
                'script; gene/metabolite records are read from the local KG and '
                'their provenance is unverified.',
            ],
            'data_status': 'SIMULATED_CLUSTERING_ON_KG_DATA',
            'total_genes': len(genes),
            'total_metabolites': len(metabolites),
            'total_correlation_edges': len(all_edges),
            'strong_correlation_edges_retained': len(
                [e for e in edges_out if e['type'] == 'correlates_with'])
        },
        'correlation_network': {
            'method': 'correlation_network',
            'method_note': (
                'Gene-metabolite associations are read as-is from CORRELATES_WITH '
                'edges in the KG. No O2PLS decomposition was run and no '
                'joint-variation statistics are reported (the earlier '
                'joint-variation and correlation figures were hardcoded).'
            ),
            'n_correlation_edges_used': len(all_edges),
        },
        'kmeans_modules': {
            'n_modules': len(modules_detail),
            'module_colors': sorted(modules_detail.keys()),
            'module_sizes': dict(mod_counts),
            'blue_label_cluster_size': len(blue_genes_set),
            'method': 'kmeans_module_assignment',
            'method_note': (
                'Cluster labels come from hierarchical clustering on correlation '
                'distance of the recorded tissue means. This is NOT WGCNA and '
                'colour names are arbitrary identifiers; no soft-power, '
                'module-trait correlation or merge parameters exist.'
            ),
            'modules': modules_detail
        },
        'kegg_go_enrichment': kegg_go_enrichment,
        'hub_genes': hub_genes_output,
        'module_assignments': module_assignments_output,
        'network_statistics': {
            'total_nodes': len(nodes),
            'total_edges': len(edges_out),
            'gene_nodes': sum(1 for n in nodes if n['type'] == 'gene'),
            'metabolite_nodes': sum(1 for n in nodes if n['type'] == 'metabolite'),
            'ec_nodes': sum(1 for n in nodes if n['type'] == 'ec_number'),
            'correlation_edges': sum(1 for e in edges_out if e['type'] == 'correlates_with'),
            'shared_metabolite_adjacency_edges': sum(
                1 for e in edges_out if e['type'] == 'shared_metabolite_adjacency'),
            'gene_ec_edges': sum(1 for e in edges_out if e['type'] == 'has_ec'),
            'mean_abs_correlation': round(
                float(np.mean([e['abs_weight'] for e in edges_out
                               if e['type'] == 'correlates_with'])), 4)
                if any(e['type'] == 'correlates_with' for e in edges_out) else 0,
            'network_density': round(
                len(edges_out) / max(len(nodes) * (len(nodes) - 1) / 2, 1), 8)
        },
        'nodes': nodes,
        'edges': edges_out
    }

    return output


def _ec_class(ec):
    m = {'1':'Oxidoreductases','2':'Transferases','3':'Hydrolases',
         '4':'Lyases','5':'Isomerases','6':'Ligases','7':'Translocases'}
    return m.get(ec.split('.')[0], 'Unknown')

# ============================================================================
# MAIN
# ============================================================================

def main():
    db_path = os.environ.get(
        "IMPFD_SYNTHETIC_DB",
        os.path.join(os.path.expanduser("~"), ".impfd", "digital_cell",
                     "basidiomycota_virtual_cell.db"))
    output_path = os.environ.get(
        "IMPFD_HJSQ_NETWORK_OUT",
        os.path.join(_HERE, "gene_metabolite_network.json"))

    print("=" * 70)
    print("黄见手青 Gene-Metabolite Network Builder (SIMULATED clustering)")
    print("=" * 70)

    enforce_synthetic_gate()

    if not os.path.exists(db_path):
        print(f"ERROR: Knowledge graph database not found at {db_path}")
        raise SystemExit(1)

    db = load_kg(db_path)

    # Runtime KG size, counted from the database (these counts were previously
    # hardcoded constants that did not reflect the actual database)
    kg_nodes = db.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    kg_edges = db.execute("SELECT COUNT(*) FROM edges").fetchone()[0]

    # Phase 1: Expression + clustering
    print("\n[Phase 1] Extracting BXYLO expression & running k-means clustering (NOT WGCNA)...")
    genes = extract_bxylo_expression(db)
    module_assignments = assign_kmeans_modules(genes, n_modules=9)
    mod_counts = Counter(module_assignments.values())
    blue_genes_set = {g for g, m in module_assignments.items() if m == 'blue'}

    print(f"  {len(genes)} BXYLO genes")
    print(f"  Cluster sizes (k-means labels, arbitrary colours): {dict(mod_counts)}")
    print(f"  Cluster labelled 'blue': {len(blue_genes_set)} genes (label only, no trait meaning)")

    # Phase 2: real annotations only
    print("\n[Phase 2] Loading real KEGG/GO annotations (if any)...")
    annotations = extract_basidiomycota_annotations(db)
    print(f"  KG protein annotations available: {len(annotations['protein_ec'])} prot-EC, "
          f"{len(annotations['protein_go'])} prot-GO, "
          f"{len(annotations['protein_domain'])} prot-domain")
    gene_annotations = load_real_gene_annotations(ANNOTATION_FILE, set(genes.keys()))
    total_ec_ann = sum(len(a['ec_numbers']) for a in gene_annotations.values())
    total_go_ann = sum(len(a['go_terms']) for a in gene_annotations.values())
    enrichment = compute_enrichment(gene_annotations)
    print(f"  {total_ec_ann} EC annotations, {total_go_ann} GO annotations attached "
          f"(from real annotation file only)")

    # Phase 3: Network
    print("\n[Phase 3] Building gene-metabolite network...")
    all_edges, gene_met_edges, met_gene_edges = extract_metabolite_correlations(db)
    metabolites = extract_all_metabolites(db)
    ec_nodes = extract_ec_nodes(db)
    print(f"  {len(all_edges)} correlation edges")
    print(f"  {len(metabolites)} metabolites, {len(ec_nodes)} EC numbers")

    # Phase 4: Centrality
    print("\n[Phase 4] Computing network centrality...")
    centrality = compute_network_centrality(
        gene_met_edges, met_gene_edges, all_edges,
        module_assignments, blue_genes_set
    )
    print(f"  Top hub: {centrality['top_hubs'][0] if centrality['top_hubs'] else None}")
    print(f"  Hubs in the 'blue'-labelled cluster: {len(centrality['blue_label_hubs'])}")

    # Phase 5: Assemble
    print("\n[Phase 5] Assembling JSON output...")
    study_meta = {
        'db_path': db_path,
        'kg_nodes': kg_nodes,
        'kg_edges': kg_edges,
        'annotation_file': ANNOTATION_FILE if os.path.exists(ANNOTATION_FILE) else '',
    }
    output = build_network_json(
        genes, module_assignments, gene_annotations, enrichment,
        all_edges, metabolites, centrality, blue_genes_set, ec_nodes, study_meta
    )

    with open(output_path, 'w', encoding='utf-8') as f:
        json.dump(output, f, indent=2, ensure_ascii=False, default=str)

    print(f"\n{'=' * 70}")
    print(f"Output: {output_path}")
    print(f"  Nodes: {output['network_statistics']['total_nodes']}")
    print(f"  Edges: {output['network_statistics']['total_edges']}")
    print(f"  Hub genes: {len(output['hub_genes'])}")
    print(f"  'Blue'-labelled cluster: {len(blue_genes_set)} genes (label only)")
    print(f"  Shared-metabolite adjacency edges: "
          f"{output['network_statistics']['shared_metabolite_adjacency_edges']}")
    print(f"  Gene-EC edges: {output['network_statistics']['gene_ec_edges']}")
    print(f"  NOTE: simulated clustering output — MUST NOT be used for scientific interpretation.")
    print(f"{'=' * 70}")

    db.close()
    return output

if __name__ == '__main__':
    main()

"""Summarise antimicrobial resistance gene hits per isolate.

Input is a long table of gene hits (one row per hit) from any resistance-gene
caller, with columns you map by name. The tool does not call genes itself.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Set, Tuple

Z95 = 1.959963984540054
MDR_CLASSES = 3  # genotypic proxy: genes from three or more antimicrobial classes


def wilson(k: int, n: int, z: float = Z95) -> Tuple[float, float]:
    """Wilson score interval for a proportion."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, centre - half), min(1.0, centre + half))


def read_table(path: str, delimiter: str = "\t") -> List[Dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def filter_hits(hits: Iterable[Dict[str, str]], identity_col: Optional[str], coverage_col: Optional[str],
                min_identity: float, min_coverage: float) -> List[Dict[str, str]]:
    kept = []
    for h in hits:
        try:
            if identity_col and identity_col in h and h[identity_col] != "" and float(h[identity_col]) < min_identity:
                continue
            if coverage_col and coverage_col in h and h[coverage_col] != "" and float(h[coverage_col]) < min_coverage:
                continue
        except ValueError:
            continue
        kept.append(h)
    return kept


def summarise(hits: List[Dict[str, str]], sample_col: str = "sample", gene_col: str = "gene",
              class_col: str = "class", samples: Optional[List[str]] = None,
              mrsa_gene: str = "mecA") -> Dict[str, object]:
    """Return per-sample genes, classes and flags.

    samples lets you include isolates with no hits (they then have zero genes).
    """
    genes: Dict[str, Set[str]] = defaultdict(set)
    classes: Dict[str, Set[str]] = defaultdict(set)
    gene_class: Dict[str, str] = {}
    for h in hits:
        s, g = h[sample_col], h[gene_col]
        genes[s].add(g)
        c = (h.get(class_col) or "unclassified").strip()
        classes[s].add(c)
        gene_class.setdefault(g, c)
    all_samples = list(samples) if samples is not None else sorted(genes)
    per_sample = {}
    for s in all_samples:
        per_sample[s] = {
            "n_genes": len(genes[s]),
            "n_classes": len(classes[s]),
            "classes": sorted(classes[s]),
            "mdr_proxy": len(classes[s]) >= MDR_CLASSES,
            "mrsa_gene": mrsa_gene in genes[s],
        }
    return {"samples": all_samples, "genes": genes, "gene_class": gene_class, "per_sample": per_sample}


def prevalence(result: Dict[str, object], group_of: Optional[Dict[str, str]] = None) -> List[Dict[str, object]]:
    """Prevalence of each gene, each class, the MDR proxy and the MRSA gene, overall and by group."""
    samples: List[str] = result["samples"]  # type: ignore[assignment]
    per: Dict[str, Dict] = result["per_sample"]  # type: ignore[assignment]
    genes: Dict[str, Set[str]] = result["genes"]  # type: ignore[assignment]
    groups = {"all": samples}
    if group_of:
        for s in samples:
            groups.setdefault(group_of.get(s, "unknown"), []).append(s)
    all_genes = sorted({g for s in samples for g in genes[s]})
    all_classes = sorted({c for s in samples for c in per[s]["classes"]})
    rows = []
    for gname, members in groups.items():
        n = len(members)
        def add(kind, name, k):
            lo, hi = wilson(k, n)
            rows.append({"group": gname, "type": kind, "name": name, "n": n, "count": k,
                         "percent": round(100 * k / n, 1) if n else "", "ci_low": round(100 * lo, 1), "ci_high": round(100 * hi, 1)})
        add("flag", "mdr_proxy_3plus_classes", sum(per[s]["mdr_proxy"] for s in members))
        add("flag", "mecA_present", sum(per[s]["mrsa_gene"] for s in members))
        for c in all_classes:
            add("class", c, sum(c in per[s]["classes"] for s in members))
        for g in all_genes:
            add("gene", g, sum(g in genes[s] for s in members))
    return rows


def write_outputs(result, rows, outdir: str) -> None:
    import os
    os.makedirs(outdir, exist_ok=True)
    samples = result["samples"]
    genes = sorted({g for s in samples for g in result["genes"][s]})
    with open(os.path.join(outdir, "presence_matrix.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample"] + genes)
        for s in samples:
            w.writerow([s] + [1 if g in result["genes"][s] else 0 for g in genes])
    with open(os.path.join(outdir, "sample_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "n_genes", "n_classes", "classes", "mdr_proxy", "mecA_present"])
        for s in samples:
            p = result["per_sample"][s]
            w.writerow([s, p["n_genes"], p["n_classes"], ";".join(p["classes"]), int(p["mdr_proxy"]), int(p["mrsa_gene"])])
    with open(os.path.join(outdir, "prevalence.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["group", "type", "name", "n", "count", "percent", "ci_low", "ci_high"])
        w.writeheader()
        w.writerows(rows)

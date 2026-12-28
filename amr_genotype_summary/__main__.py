"""python -m amr_genotype_summary hits.tsv --metadata meta.tsv --outdir out --group-col group"""
import argparse
import sys

from .core import filter_hits, prevalence, read_table, summarise, write_outputs


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="Summarise resistance gene hits per isolate (genotypic proxies only).")
    p.add_argument("hits", help="tab-separated table of gene hits, one row per hit")
    p.add_argument("--metadata", help="tab-separated isolate table; lists all isolates so that zero-hit isolates count")
    p.add_argument("--outdir", default="amr_summary_out")
    p.add_argument("--sample-col", default="sample")
    p.add_argument("--gene-col", default="gene")
    p.add_argument("--class-col", default="class")
    p.add_argument("--identity-col", default="identity")
    p.add_argument("--coverage-col", default="coverage")
    p.add_argument("--min-identity", type=float, default=90.0)
    p.add_argument("--min-coverage", type=float, default=60.0)
    p.add_argument("--group-col", help="metadata column for stratified prevalence")
    p.add_argument("--delimiter", default="\t")
    args = p.parse_args(argv)

    hits = read_table(args.hits, args.delimiter)
    hits = filter_hits(hits, args.identity_col, args.coverage_col, args.min_identity, args.min_coverage)
    samples, group_of = None, None
    if args.metadata:
        meta = read_table(args.metadata, args.delimiter)
        samples = [m[args.sample_col] for m in meta]
        if args.group_col:
            group_of = {m[args.sample_col]: m.get(args.group_col, "unknown") for m in meta}
    result = summarise(hits, args.sample_col, args.gene_col, args.class_col, samples)
    rows = prevalence(result, group_of)
    write_outputs(result, rows, args.outdir)
    n = len(result["samples"])
    mdr = sum(v["mdr_proxy"] for v in result["per_sample"].values())
    print(f"{n} isolates, {mdr} with genes from 3 or more classes (genotypic MDR proxy). Output in {args.outdir}/")
    print("Genotype is not phenotype: confirm resistance by susceptibility testing.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

# amr-genotype-summary
[![tests](https://github.com/Dagona01/amr-genotype-summary/actions/workflows/tests.yml/badge.svg)](https://github.com/Dagona01/amr-genotype-summary/actions/workflows/tests.yml)

Turn a table of antimicrobial resistance (AMR) gene hits into per-isolate and per-group summaries that are ready for a methods section: a gene presence matrix, resistance-class counts, a genotypic multidrug-resistance (MDR) proxy, *mecA* presence, and prevalence with Wilson 95% confidence intervals, overall and by group (for example clinical severity).

It does **not** call genes. Use your preferred caller (for example ResFinder, AMRFinderPlus, ABRicate or CARD-based tools), export the hits as a tab-separated table, and map its column names with the `--*-col` options.

## Quick start

```bash
python -m amr_genotype_summary examples/hits.tsv --metadata examples/metadata.tsv --group-col group --outdir out
```

Required columns in the hits table (names configurable): `sample`, `gene`, `class`. Optional: `identity` and `coverage` (hits below `--min-identity`, default 90, or `--min-coverage`, default 60, are dropped). The metadata file lists every isolate so that isolates with no hits are counted in the denominator.

Outputs in the output folder:

- `presence_matrix.csv` isolates by genes (0/1)
- `sample_summary.csv` gene count, class count, classes, MDR proxy, *mecA* flag
- `prevalence.csv` counts, percentages and Wilson 95% confidence intervals for the MDR proxy, *mecA*, each class and each gene, overall and by group

## Definitions

- **Genotypic MDR proxy:** genes from three or more antimicrobial classes. This is not the phenotypic definition (non-susceptible to at least one agent in three or more categories, Magiorakos et al., 2012). Report it as a proxy.
- ***mecA* present** is a genotypic indicator of methicillin resistance in *Staphylococcus aureus*, not a substitute for cefoxitin testing.

## Tests

```bash
python -m unittest discover -s tests
```

## Limitations

Genotype is not phenotype. Class labels come from your input table. Gene-name spellings differ between databases, so harmonise names before pooling data from different callers.

## Development note

Developed with AI assistance (Claude) and reviewed by the author. Issues and pull requests are welcome.

## Licence

MIT (see `LICENSE`).

## Reference

Magiorakos AP et al. Multidrug-resistant, extensively drug-resistant and pandrug-resistant bacteria: an international expert proposal for interim standard definitions for acquired resistance. Clin Microbiol Infect 2012;18:268-281.

---
name: cau-guide-annotation
description: >-
  Annotate aligned CRISPR guides against genes with crispr-analysis-utils (the
  `cau guide-annotation` command, or `crispr_analysis_utils.guide_annotation`).
  Use after `cau guide-alignment` when a user wants to know where in a gene
  each guide falls: exon or intron, promoter, CDS position, distance to a TSS.
  Also for building the GENCODE annotation store, for choosing a promoter
  file, for a second pass over lncRNAs, and for reading guide_gene_annotation.tsv or the columns file beside
  it.
---

# Gene annotation (`cau guide-annotation`)

Alignment answers where in the genome a guide is. This answers where in a
gene. It reads the alignment table and a store built once from GENCODE.

```bash
cau guide-annotation build-db gencode.v43.annotation.gtf.gz \
    --out gencode.v43.protein_coding.parquet

cau guide-annotation run \
    --alignment results/alignments/guide_genome_annotation.tsv \
    --store gencode.v43.protein_coding.parquet \
    --promoters gencode.v43.protein_coding.TSS1bp.bed6 \
    --outdir results/
```

Build the store once per release and reuse it: building reads the whole GTF
and takes about a minute, while a run loads the store in about a second and
annotates a 43,000-site library in another.

## Ask before running

Settle all four with the user, then run. A store or table built on the
wrong answer has to be rebuilt.

- **Which GENCODE release?** These examples use v43. Ask which release the
  rest of the analysis uses: a guide's gene and exon call changes between
  releases, so mixing them silently disagrees.
- **Is the GTF a full annotation?** The store needs `transcript` and `exon`
  rows. `build-db` refuses a genes-only GTF, which cannot say exon, intron or
  transcript.
- **Which promoter file?** Ask whether to pass the lab's TSS BED or leave
  `--promoters` out. Without it, the store supplies the start of every
  transcript, and `promoter_enst` names each one. A BED fills
  `promoter_enst` only from an eighth column, so a six-column file like the
  one above leaves it empty, and a file with one site per gene misses
  alternative promoters. The lab's file is the one that agrees with the rest
  of the lab's analysis.
- **Is a non-coding annotation wanted too?** `--gene-types` defaults to
  `protein_coding`, the primary annotation, so a guide in a lncRNA comes
  back `intergenic`. If the user wants the lncRNAs annotated, that is a
  second pass ([Non-coding genes](#non-coding-genes)), not a wider
  `--gene-types` on the first.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `--gene-types` | `protein_coding` | Which genes go in the store |
| `--promoters` | the store's TSS | A TSS BED, one row per site. A seventh column is the gene id, an eighth the transcript id, which is what fills `promoter_enst` |
| `--promoter-window` | `1000` | How far either side of a TSS is its promoter |
| `--distance-from` | `midpoint` | Where distances are measured from: the protospacer midpoint, or `target_site` 3 bases 5' of the PAM |

## Reading the result

`--outdir` gets `annotations/`, `run_metadata/` and `logs/`. The results are
one table, `guide_gene_annotation.tsv`, and the
`guide_gene_annotation_columns.yaml` that describes it. Before joining the
table to the alignment or explaining a column, read
[`references/outputs.md`](references/outputs.md): it holds every column and
the join.

Check each of these before reporting a result:

- **Rows are sites times genes, not guides.** A site in two overlapping genes
  gets two rows, and a multi-mapper appears once per site its class counts.
  A `no_site` guide has no such site and is absent from the table.
- **`location`, `feature` and `promoter` are three axes, not one.**
  `location` is `genic` or `intergenic`, `feature` is `exon` or `intron`
  inside the reference transcript, and `promoter` is independent of both: a
  cut 300 bp into exon 1 is genic, exonic and in a promoter at once.
- **`intergenic` means "in no gene of the store's types".** With
  `--gene-types` at its default, a protospacer inside a lncRNA is
  `intergenic`, with `other_gene_types` naming the type and `other_genes` its
  id. For an enhancer-targeting library, mostly `intergenic` is the expected
  answer: a tiling screen puts its guides between genes on purpose.
- **Distances are measured from the protospacer midpoint**, not from
  `target_site`. A dCas9 occupies the whole protospacer rather than acting at
  one base, so its centre is the honest reference; `--distance-from
  target_site` restores the nuclease convention. `cds_position` always uses
  `target_site`, because it asks where along the coding sequence Cas9 acts.
- **`distance_to_gene_start` tells a canonical promoter from an alternative
  one.** Both are flagged `promoter` and both name their transcripts, so the
  flag alone cannot separate them; the distance from the gene's annotated 5'
  end can.
- **`promoter_*` columns are plural, `nearest_tss_*` singular.** A gene has
  as many promoters as transcript starts, so `promoter_enst`,
  `promoter_ensg` and `promoter_gene` list every transcript whose window the
  protospacer overlaps; the nearest TSS is one.
- **A `max_polyt_run` of 4 or more is a sequence warning.** A run of four T
  terminates Pol III, so the guide expresses poorly from a U6 promoter
  however good its target is.

## Non-coding genes

Protein-coding genes are the primary annotation. The lncRNAs get a second
pass: a store built with `--gene-types lncRNA`, and a run into its own
folder.

```bash
cau guide-annotation build-db gencode.v43.annotation.gtf.gz \
    --gene-types lncRNA \
    --out gencode.v43.lncRNA.parquet

cau guide-annotation run \
    --alignment results/alignments/guide_genome_annotation.tsv \
    --store gencode.v43.lncRNA.parquet \
    --outdir results/noncoding/
```

Leave `--promoters` out of this run, so the TSS set is the lncRNA
transcript starts rather than a protein-coding TSS file. The table has the
same columns and key, with the roles swapped: `location`, `feature` and the
promoter columns describe lncRNAs, and `other_gene_types` names a
protein-coding overlap. The CDS columns are empty, and `region` reads `UTR`
for every exonic row, since a lncRNA has no CDS.

## The reference transcript

A gene has many transcripts, so one is chosen for `enst`, `exon_number` and
the CDS position: **MANE Select, else Ensembl canonical, else the longest
CDS**. `feature` is called against it, and `exonic_any_transcript` says
whether any other transcript has an exon there, so a row called `intron` that
is someone else's exon is still visible.

## What is not here

**Off-target annotation.** Every site in the table is an exact match the
alignment found. Where else a guide might cut is a different question.

**Screen elements.** Which enhancer or element of a screen a guide tests,
and which guides are controls, is `cau-element-mapping`.

**Calls from other gene types.** Only genes of the `--gene-types` the store
kept decide `location` and `feature`; any other gene type is reported only in
`other_gene_types` and `other_genes`.

**Blacklists.** No column flags a site in a blacklisted region.

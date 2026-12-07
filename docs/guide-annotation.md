# Gene annotation

`cau guide-annotation` places every aligned guide in a gene. Alignment answers
where in the genome a guide is; this answers where in a gene: exon, intron or
intergenic, whether it falls in a promoter, which gene and transcript, how far
it is from the nearest protein-coding TSS, and a few properties of the
protospacer itself.

It reads the table [`cau guide-alignment`](guide-alignment.md) wrote, and a
store built once from GENCODE.

In Claude Code the `cau-guide-annotation` skill teaches Claude to run it and
read the output ([Agents and skills](agents-and-skills.md)).

## Quick start

Build the store once:

```bash
cau guide-annotation build-db gencode.v43.annotation.gtf.gz \
    --out gencode.v43.protein_coding.parquet
```

Then annotate:

```bash
cau guide-annotation run \
    --alignment results/alignments/guide_genome_annotation.tsv \
    --store gencode.v43.protein_coding.parquet \
    --promoters gencode.v43.protein_coding.TSS1bp.bed6 \
    --outdir results/
```

Nothing is written outside `--outdir`, and nothing beside your inputs.

## The store

Reading a full GENCODE takes about a minute, mostly because every `tag` on
every row has to be kept: a GENCODE transcript carries several, and a reader
that keeps only the last finds 4,290 of the 19,077 MANE Select transcripts.
The store is that work done once. It holds the `gene`, `transcript`, `exon`,
`CDS` and `UTR` rows of the gene types `--gene-types` kept, is about 13 MB for
protein-coding v43, and loads in about a second.

The GTF must be a full annotation. A genes-only GTF has no `exon` rows, so it
cannot say exon, intron or transcript, and `build-db` refuses it rather than
call everything intergenic.

## Promoters

`--promoters` takes a BED of transcription start sites, one row per site,
which is usually the file the rest of the lab already uses. The seventh
column, if present, is read as the gene id, and the eighth as the transcript
id.

Without it, the start of every transcript in the store is used. That is a
reasonable default and not the same thing: a TSS file built from a different
release, or from one transcript per gene, will disagree by a few bases or a
few kilobases.

`--promoter-window` (default 1000) is how far either side of a TSS counts as
its promoter.

## The reference transcript

A gene has many transcripts, so one is chosen for `enst`, `exon_number` and
the position along the CDS: **MANE Select, else Ensembl canonical, else the
longest CDS**, and the order is deterministic down to the transcript id, so a
rebuild chooses the same one.

`feature` is called against that transcript. `exonic_any_transcript` records
whether any transcript of the gene has an exon there, so a row called `intron`
that is another transcript's exon is still visible.

## Three axes, not one

A target site 300 bp into exon 1 is in a gene, in an exon and inside a
promoter. One
column would have to pick one and hide the others, so there are three:
`location` is `genic`/`intergenic`, `feature` is `exon`/`intron` within the
reference transcript, and `promoter` is its own TRUE/FALSE.

With `--gene-types` at its default, `intergenic` means "not in a
protein-coding gene", not "in no gene at all". A protospacer inside a lncRNA
is `intergenic`, and `other_gene_types` and `other_genes` name what it
overlaps, so the ambiguity is on the row without it deciding the call.

## Non-coding genes

Protein-coding genes are the primary annotation. The lncRNAs get a second
pass of their own: a store built for them, and a run into its own folder.

```bash
cau guide-annotation build-db gencode.v43.annotation.gtf.gz \
    --gene-types lncRNA \
    --out gencode.v43.lncRNA.parquet

cau guide-annotation run \
    --alignment results/alignments/guide_genome_annotation.tsv \
    --store gencode.v43.lncRNA.parquet \
    --outdir results/noncoding/
```

The second table has the same columns and the same five-column key, with the
roles swapped: `location`, `feature` and the promoter columns describe
lncRNAs, and a protein-coding gene is what `other_gene_types` names. A lncRNA
has no CDS, so the CDS columns are empty and `region` reads `UTR` for every
exonic row. Leave `--promoters` out of this run, so the TSS set is the
lncRNA transcript starts rather than a protein-coding TSS file.

## Every transcript has a promoter

A gene has as many promoters as it has distinct transcript starts, and a
guide at an alternative promoter is invisible to a one-TSS-per-gene file.
Without `--promoters` the store supplies a site for every transcript, and
`promoter_enst`, `promoter_ensg` and `promoter_gene` name the ones whose
window the protospacer overlaps. `nearest_tss_gene` and `nearest_tss_ensg`
stay singular, because the nearest is one.

## What is measured from where

Overlaps are decided on the **protospacer**, so a guide reaching into an exon
counts as exonic. Distances are measured from the protospacer midpoint,
or from `target_site` with `--distance-from target_site`; the CDS position
is always measured from `target_site`, where Cas9 cuts. Every interval test
ignores strand: a guide on one strand targets a gene on either.

## Outputs

--8<-- "src/crispr_analysis_utils/skills/cau-guide-annotation/references/outputs.md:tables"

## Cost

A 43,000-site library against protein-coding v43 annotates in about a second,
once the store is built.

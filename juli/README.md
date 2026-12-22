# JuLI files

## Negative TargetBed (`juli_negative_bed_*.bed`)

TargetBed for JuLI that covers all genes, minus the on-target regions of genes that are not fusion drivers.
JuLI only looks for breaks inside the TargetBed, and its run time grows with the number of candidate breaks,
most of which are in on-target regions of non-driver genes. Driver genes (genes in the COSMIC/Mitelman fusion
export plus 57 core genes) are kept whole with 10 kb padding, so a driver can still be called with any partner gene.

| File | Genome | Design |
|---|---|---|
| `juli_negative_bed_GMS560_hg19_261222.bed` | hg19 | `pool1_pool2.sort.merged.padded20.cnv200.hg19.split_fusion_genes.reannotated.230222.bed` |
| `juli_negative_bed_GMS560_hg38_261222.bed` | hg38 | `pool1_pool2.sort.merged.padded20.cnv200.hg38.split_fusion_genes.reannotated.230222.bed` |
| `juli_negative_bed_GMS-Solid_hg38_261222.bed` | hg38 | `GMS_Solid_target_annotated_hg38.padded.bed` |

Built with `build_juli_negative_bed.py`, from the root of this repo (the `.fai` is the one of the pipeline's reference fasta):

```bash
python3 juli/build_juli_negative_bed.py \
  --refgene juli/refGene_hg19.txt \
  --design design/pool1_pool2.sort.merged.padded20.cnv200.hg19.split_fusion_genes.reannotated.230222.bed \
  --cosmic juli/CosmicFusionExport_V76.GMS560_Mitelman.tsv \
  --fai hg19.with.mt.fasta.fai \
  --out juli/juli_negative_bed_GMS560_hg19_<date>.bed
```

For hg38, use `juli/refGene_hg38.txt`, the hg38 design BED and the hg38 `.fai`.

# SV report: merged caller table (Excel) + igv-reports review HTML

Switch on with `"run_sv_report": true` in `nf-params.json` (needs `protocol: DNA`, `call_variants: true`, `skip_sv: false`).

## What runs

| Step | Module | Tool (container param) | Output (`<outdir>/…`) |
|---|---|---|---|
| unique IDs, plain VCF | `SV_PREPARE_VCF` | python3 (`container_igvreports`) | `sv/<id>.<caller>.prepared.vcf` |
| merge callers (only if >1 caller) | `JASMINE_MERGE` | Jasmine (`container_jasmine`) | `jasmine/<id>.jasmine.vcf` |
| annotate / rank | `ANNOTSV` | AnnotSV (`container_annotsv`) | `annotsv/<id>.annotsv.tsv` |
| table | `SV_TABLE` | python3 stdlib | `sv/<id>.sv_table.xlsx`, `.tsv` |
| review HTML | `IGV_REPORT` | igv-reports | `igv/<id>.sv_review.html` (overall top N) and `<id>.sv_review.top_<DEL|DUP|INS|INV|TRA>.html` (top N per class, `igv_groups`) |

(`publishDir` paths are set in `conf/modules.config`, block `run_sv_report`.)

## Parameters (all optional)

`annotsv_dir` = folder containing `Annotations_Human` (if unset the pipeline tries a one-time install into `annotsv_cache`); `refgene` = UCSC table (if unset it is downloaded from `refgene_url`).

```json
{
  "run_sv_report": true,
  "annotsv_dir": "/nobackup/lab_dworzak/references/annotsv/<version>",
  "annotsv_cache": "/nobackup/lab_dworzak/references/annotsv-annotations",
  "skip_annotsv": false,
  "refgene": "/path/to/hg38.refGene.txt.gz",
  "sv_rank_weights": "callers=3,support=1,acmg=1,target=2,fusion=3",
  "igv_top_n": 10,
  "igv_min_callers": 1,
  "igv_flanking": 1000,
  "sv_pass_only": false
}
```

Containers are pinned in `nextflow.config` (`container_jasmine`, `container_annotsv`, `container_igvreports`) and pulled once into
`singularity.cacheDir` (= `$NXF_SINGULARITY_CACHEDIR`). To pull them before the first run and catch a wrong tag early:
`NXF_SINGULARITY_CACHEDIR=... bin/pull_containers.sh`. Jasmine options: `process { withName: JASMINE_MERGE { ext.args = '...' } }` in `local.config`.

## Excel / TSV columns

`rank, event_id, score, sample, chrom, pos, end, svtype, svlen, chr2, pos2, bnd_orientation, num_callers, callers, max_support_reads`,
then per caller `<caller>_GT / _support_reads / _depth / _VAF / _QUAL / _FILTER / _id`, then refGene annotation of both breakpoints
(`bp1_/bp2_` gene, transcript, exon/intron number, strand, other genes, target name), `gene_fusion_like`, `fusion_description`,
`in_target`, `one_end_off_target`, `annotsv_gene_split`, and all AnnotSV "full" columns (`annotsv|…`). The `README` sheet documents the columns and the run parameters.

## Score

`score = callers*num_callers + support*log2(1+max_support_reads) + acmg*points(AnnotSV ACMG 5/4/3 → 4/3/1) + target*in_target + fusion*gene_fusion_like`
(weights = `sv_rank_weights`). Rows are sorted by score; the top `igv_top_n` (with ≥ `igv_min_callers` callers) go into the HTML. The weights are a starting
point, adjust them after looking at real samples.

In the HTML tracks are ordered: refGene (exons, NM_ IDs) / SV calls of the table (coloured by type: DEL red, INS purple, DUP green, INV orange, TRA black) / coverage + reads.
`num_callers_pass` counts the callers whose own FILTER is PASS.
`repeat_flag` marks INS/DEL whose sequence is a tandem repeat (or dysgu RPOLY covers >=60% of the length); they lose `repeat` points (default 8, `sv_rank_weights` key `repeat=`, `repeat=0` disables).

## Fusion-like view (DNA, no FusionInspector)

FusionInspector/STAR-Fusion need RNA-seq. Here each breakpoint (BND partner, or start/end of DEL/DUP/INV) is mapped to UCSC refGene
(NM_/NR_ only): gene, transcript, exon/intron number (strand aware), 5'/3'UTR. Different genes at the two ends → `gene_fusion_like = yes`
and `fusion_description = GENEA(NM_…, intron 3/10) :: GENEB(NM_…, exon 2/8)`. In the HTML a row opens both breakpoints side by side
(multi-locus view) with the refGene track (gene names + NM_ IDs, exons) and the BAM reads at both breakpoints, also when the partner lies outside the target BED.
The IGV view does not draw split-read links between the two loci. In-frame / orientation prediction is not done.

## Changes to existing code

* `structural_variant_calling.nf`: previously `ch_sv_calls_vcf` was overwritten by each caller, so only the last caller (debreak) was emitted, and
  sniffles/sniffles2 shared the same process aliases. Now every caller has its own aliases and the subworkflow emits `ch_sv_calls = [meta, caller, vcf.gz, tbi]`.
* `conf/modules.config`: dysgu/debreak blocks were gated on `params.variant_caller` (inactive for `structural_variant_caller`) and `ext.args` was a list
  (printed as `[...]`); now gated on `structural_variant_caller`, args are strings, sniffles2 has publishDir; output files are named `<id>.<caller>.vcf.gz`.
  **Behaviour change:** debreak now really runs with `--rescue_large_ins --rescue_dup --poa` (what the module author intended).
* `nextflow.config`: `singularity.cacheDir` uses `$NXF_SINGULARITY_CACHEDIR` if set; new params (see above). `nextflow_schema.json` extended accordingly.
* `workflows/nanoseq.nf`: parameter checks and the `SV_ANNOTATE_REPORT` call.
* `assets/NO_MERGED|NO_ANNOTSV|NO_TARGETS`: empty placeholder files for optional inputs.

## Severus as additional caller

`structural_variant_caller = 'sniffles2,dysgu,debreak,severus'` also runs [Severus](https://github.com/KolmogorovLab/Severus) (module `modules/local/severus.nf`,
tumor-only: `severus --target-bam <bam> --out-dir <id>_severus -t <cpus>`; image `severus:1.7--pyhdfd78af_0` from depot.galaxyproject.org). The VCF
`all_SVs/severus_all.vcf` is sorted/indexed like the other callers, then prepared, merged with Jasmine and appears as `severus` in `callers` and as
`severus_*` columns. Optional: `params.severus_vntr_bed` (VNTR BED recommended by the Severus authors) is passed as `--vntr-bed`; further options via
`ext.args` of `SEVERUS`. Support reads are read from FORMAT `DV`. The exact Severus VCF layout (e.g. BND representation) has not been checked on real
output yet: please look at the first merged table.

## Circos plot

`<id>.sv_circos.svg` / `.html` in `sv_report/`: chromosome ring, a tick for each breakpoint of every event in the merged table (colour = SV class), and links for
translocations and same-chromosome events >= `circos_min_link_span` (default 1 Mb); link width grows with the number of callers, gene-fusion-like events are
blue with the gene names. Hover for details. Parameters: `circos_min_callers` (default 1 = all events), `circos_min_link_span`, `run_sv_circos = false` switches it off.
Pure Python (no Circos/matplotlib needed), run in the igv-reports image.

## Fusion protein figure (ProteinPaint style)

For every gene-fusion-like event among the reviewed events, `sv_fusion_figure.py` draws the 5' partner (top) and the 3' partner (bottom) as protein bars with
UniProt domains, a black line under/over the part kept in the fusion, a dashed line between them, the breakpoint as `exon n / intron n, x AA`, and an
in-frame / frameshift call. It appears below the split-read view when a table row is clicked and is written as `sv_report/fusion_figures/<event>.<5'>-<3'>.fusion.svg`
(+ `<id>.fusion_summary.tsv`).
Which side of each breakpoint is kept comes from the supporting reads (same as the cropped IGV windows); if there are none, the BND ALT notation or the SV type is
used, else head-to-tail is assumed and the figure says so. Frame and amino-acid numbers come from the refGene transcript model and the genomic breakpoint
(not from a fusion transcript) and are for orientation only.
Domains: set `params.protein_domains_bed` to the UCSC UniProt domain track converted once to BED, e.g.
`bigBedToBed https://hgdownload.soe.ucsc.edu/gbdb/hg38/uniprot/unipDomain.bb unipDomain.hg38.bed` (check the path/version on the UCSC download server; the file is bigBed 12+).
Without it the figure shows the protein bars, breakpoints and frame only.

### Notes on the first real Severus VCF (Severus 1.2 output) and the VNTR BED

* Severus writes both mates of every breakend pair (`MATE_ID`): `sv_prepare_vcf.py` now keeps one record per pair, otherwise every translocation would appear twice.
* Severus writes `END = POS` for DUP (and possibly DEL/INV): `END` is now recomputed as `POS + |SVLEN|`.
* INFO `INSIDE_VNTR=TRUE` (set when the call lies in the `--vntr-bed` regions) fills `repeat_flag` for INS/DEL, so the repeat penalty applies.
* `severus_vntr_bed`: use `vntrs/human_GRCh38_no_alt_analysis_set.trf.bed` from the Severus repository (the grcm* files are mouse, chm13 is T2T, hs37d5 is hg19).
  Its chromosome names must match the reference (UCSC style `chr1`): check with `cut -f1 file.bed | sort -u | head`; if they lack `chr`, add it (`sed 's/^/chr/'`, MT -> chrM).

### Fusion figure: exon and intron breakpoints

A breakpoint inside an exon is kept exactly (the exon is cut; amino-acid count and frame follow the real position).
A breakpoint in an intron is placed at the closest exon on the retained side: the last exon before it for the 5' partner,
the first exon after it for the 3' partner (label `intron k`).
UCSC (hg38) uses `chr1`-style names like our reference, so the UniProt domain BED needs no renaming (Ensembl/NCBI would use `1`).

### Circos: chromosome bands, centromeres, gene labels

* The chromosome ring shows the Giemsa bands and the centromere (red, with a red tick outside the ring) from the UCSC `cytoBand.txt.gz`.
  Default: downloaded from `cytoband_url` (hg38); use `--cytoband /path/cytoBand.txt.gz` for a local copy or `--cytoband false` for plain chromosomes
  (UCSC `chr1`-style names, same as the reference). Hover a band for its name.
* Gene names of fusion-like events are placed so that they do not overlap each other or the chromosome names; a thin line connects each name to its breakpoint.

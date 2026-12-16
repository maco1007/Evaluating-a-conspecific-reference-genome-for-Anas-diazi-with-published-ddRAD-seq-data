# Evaluating a conspecific reference genome for *Anas diazi* with published ddRAD-seq data

Code and derived results supporting:

Padilla-Aguilar Patricia, Bravo-Vinaja María Guadalupe, Colón Quezada David, Solano De la Cruz Marco Tulio

This repository contains the scripts and summary tables used to test whether the *Anas diazi* (Mexican duck) genome assembly (`purged`; Padilla-Aguilar et al., *BMC Genomics* 27:879, 2026) performs as a reference genome in a real population-genomic analysis. The analysis re-processes the 387 ddRAD-seq samples of Brown et al. (2022b, *Sci Rep*) against two references with identical methods:

| Label | Reference | Role |
|---|---|---|
| `purged` | *A. diazi* assembly after purge_dups (2,432 scaffolds; 1,195,986,732 bp; scaffold N50 1,068,224 bp) | Assembly under evaluation |
| `mallard_ZJU1` | *A. platyrhynchos* ZJU1.0, GCF_015476345.1 (756 sequences; 1,188,533,289 bp) | Control reference, also used for annotation |
| `prepurga` | `purged` + haplotig set `hap.fa` (2,593 sequences; 397,957,518 bp) | Used only in mapping diagnostics and Merqury |

Raw reads are **not** redistributed here. They are public in ENA (study accessions PRJNA516035, PRJNA591912, PRJNA800412, PRJNA847792 and PRJNA295689/SRP064125); `metadata/muestras_387.tsv` lists the exact run, URL and md5 of each of the 387 samples. The *A. diazi* assembly is available at [accession from Padilla-Aguilar et al. 2026]; ZJU1.0 at NCBI (GCF_015476345.1).

## Repository layout

```
scripts/      all analysis code, numbered in execution order (see "Pipeline")
results/      derived tables, one folder per pipeline step (names match the scripts' output folders)
metadata/     sample table and ENA run tables
figures/      final figures and map [PNG + PDF]
```

`results/` can be used directly as the `base` argument of `21_figuras.py` and `22_mapa.py`. The scripts were run on a SLURM cluster with the layout `$HOME/radseq_pato` (tables) and `/scratch/<user>/radseq_pato` (large intermediates); several `#SBATCH --output` lines and the `SCRATCH`/`BASE` variables contain our user paths and must be edited before re-running. Script comments and output column names are in Spanish (see the glossary at the end).

## Pipeline

Each step writes a `procedencia.txt` (provenance: date, software versions and md5 of inputs and scripts) next to its outputs.

| Step | Script(s) | What it does | Output folder in `results/` |
|---|---|---|---|
| 00 | `00_inventario_radseq.sh`, `hacer_manifiesto.py` | Assembly statistics; downloads ENA run tables; builds the 387-sample manifest from Brown et al. (2022b) Table S1 + ENA | `00_inventario/`, `metadata/` |
| 01 | `01_preparar_referencias.sbatch` | Indexes the three references; assigns `purged` scaffolds to ZJU1.0 chromosomes (autosome / Z / W / ambiguous / unplaced) | `01_referencias/` |
| 02 | `02_descargar_muestras.sbatch` | Downloads reads from ENA, verifies md5, summarises read length and first 6 bases per sample | `02_descarga/` |
| 03–04 | `03_alinear.sbatch`, `04_resumir.sbatch` | fastp trimming to 96 bp, BWA-MEM mapping to each reference, per-sample alignment metrics | `03_metricas/` |
| 05 | `05_analizar_metricas.py` | Summaries of mapping and trimming metrics by group and platform | `05_analisis/` |
| 06–07 | `06_diagnostico.sbatch`, `07_resumir_diagnostico.sbatch` | Per-read comparison of the same reads on `purged` vs ZJU1.0; fate of reads unmapped on `purged` in `prepurga` haplotigs | `06_diag/` |
| 08 | `08_merqury.sbatch` | Merqury QV and completeness (k = 21) of `purged` and `prepurga` with the HiFi reads of the genome individual | `08_merqury/` |
| 09 / 09a–c | `09_variantes.sbatch`, `09a_catalogo.sbatch`, `09b_llamar.sbatch`, `09c_filtrar.sbatch`, `variantes.py` | ddRAD locus catalogue; joint SNP calling with bcftools over all 387 samples (QUAL ≥ 30; genotypes with DP < 6 set to missing; biallelic SNPs) | `09_variantes/` |
| 10 | `10_poblacion.sbatch`, `poblacion.py` | PLINK filters (`--maf 0.005 --geno 0.2`), LD pruning (`--indep-pairwise 2 1 0.5`), relatedness (PI_HAT ≥ 0.40; one individual kept per related group), PCA, ADMIXTURE K = 2–8 (3 seeds, 10-fold CV), pairwise Fst | `10_poblacion/` |
| 11 | `11_llamar_todos.sbatch` | As 09b, but keeping invariant sites (required for π) | (large VCFs, not included) |
| 12 | `12_diversidad.sbatch`, `diversidad.py` | π per group and Weir & Cockerham Fst with 95% CIs by locus bootstrap | `12_diversidad/` |
| 13 | `13_loci.py`, `13_loci.sbatch` | Sequences of ddRAD loci with SNPs (with and without 1-kb flanks); in-silico SbfI/EcoRI digestion check | `13_loci/` |
| 14 | `14_anotar.py`, `14_anotar.sbatch`, `anotlib.py` | Annotation of ZJU1.0 loci and SNPs with the NCBI RefSeq annotation (Annotation Release 104); every base assigned to one category (CDS > UTR > ncRNA > pseudogene > intron > 5′/3′ flank ≤ 5 kb > intergenic); enrichment relative to the genome | `14_anotacion/loci_ZJU1/` |
| 15 | `15_proyectar.py`, `15_proyectar.sbatch` | Projects `purged` loci onto ZJU1.0 (minimap2 `-x asm10`, CIGAR-based) and annotates them | `15_proyeccion/` |
| 16 | `16_div_categoria.py`, `.sbatch` | π and Fst by annotation category, 95% CIs by locus resampling | `16_div_categoria/` |
| 17 | `17_fst_locus_gen.py`, `.sbatch` | Fst per locus and per gene with a permutation null (10,000 permutations of group labels, seed 12345) and Benjamini–Hochberg q-values | `17_fst_locus_gen/` |
| 18 | `18_regiones_pca.py`, `.sbatch` | Region-restricted PCA, heterozygosity, missingness and depth for two high-Fst regions and one control region | `18_regiones_pca/` |
| 19 | `19_ventanas.py`, `.sbatch` | π and Fst in 1-Mb windows | `19_ventanas/` |
| 20 | `20_gff_a_ensembl.py`, `20_csq.sbatch`, `20_csq_resumen.py` | Coding consequence of SNPs with `bcftools csq` (protein-coding genes only), crossed with Fst and allele frequencies | `20_csq/` |
| 21 | `21_figuras.py`, `.sbatch` | Final figures 1–6 from the tables above (`es`/`en`) | `figures/` |
| 22 | `22_mapa.py`, `.sbatch` | Sampling map (Natural Earth 1:10m admin-1 boundaries; GeoPandas) | `figures/` |

Steps 13–20 use ZJU1.0 as the annotation reference for both assemblies, because no annotation of the *A. diazi* assembly is available.

## Contents of `results/`

| Folder / file | Contents |
|---|---|
| `00_inventario/` | `asm_stats.tsv` (assembly size, N50); `*.lengths.tsv` (sequence lengths of `purged`, `hap`, ZJU1.0); `ena/*.tsv` (ENA run tables of the five studies); `inventario.log` |
| `01_referencias/` | `asignacion_contigs.tsv` (each `purged` scaffold → ZJU1.0 chromosome, class, fraction covered); `resumen_asignacion.tsv`; `clases_ZJU1.tsv` (autosome/Z/W per ZJU1.0 chromosome); `*.fa.fai`; `manifiesto.txt` (md5 of the FASTA files) |
| `metadata/muestras_387.tsv` | One row per sample: run, URL, md5, group, sex, state/country, coordinates, study, BioSample, instrument. Group and coordinate fields derive from Brown et al. (2022b) Table S1 |
| `02_descarga/` | `qc_muestras.tsv` (read counts, length distribution, restriction-site start per sample); `estado_muestras.tsv` (download/md5 status) |
| `03_metricas/` | `metricas_alineamiento.tsv`: per sample and reference, reads, mapped, MAPQ ≥ 30, MAPQ 0, trimmed, perfect, loci with ≥ 5 / ≥ 10 reads |
| `05_analisis/`, `06_diag/` | Mapping summaries and per-read diagnostics (step 05–07) |
| `08_merqury/` | QV, completeness, k-mer spectra (`.hist`, `.png`) for `purged` and `prepurga` |
| `09_variantes/{purged,mallard_ZJU1}/` | `catalogo_regiones.tsv` (ddRAD loci/regions), `catalogo_umbrales.tsv`, `resumen_variantes.tsv` (SNPs before and after the published filter), `muestras_variantes.tsv` (per-sample SNP count, missingness, heterozygosity, depth) |
| `10_poblacion/{purged,mallard_ZJU1}/` | `quitar.txt` and `hermanos_*.tsv` (relatives removed); `pca_*.eigenvec/eigenval`; `admixture_s{1,2,3}/adm.K.Q` and logs; `cv_admixture.tsv`; `fst_pares.tsv` (pairwise Fst, PLINK); `filtrado.log`, `aut_poda.log`, `aut_B.fam` |
| `12_diversidad/{purged,mallard_ZJU1}/` | `pi_grupos.tsv` (π per group), `fst_ic.tsv` (Weir & Cockerham Fst with 95% CI), `derivados.tsv` (derived contrasts with CIs) |
| `13_loci/{purged,mallard_ZJU1}/` | `loci_tabla.tsv` (locus coordinates, SNP count, SbfI/EcoRI positions); `loci_con_snp.fa`; `loci_con_snp_flanco1000pb.fa` |
| `14_anotacion/loci_ZJU1/` | `anotacion_loci.tsv`, `anotacion_snps.tsv`, `genes_asociados.tsv`, `composicion*.tsv` (loci vs. genome composition by category, with CIs) |
| `15_proyeccion/` | `purged_loci_en_ZJU.tsv` (projection of each `purged` locus onto ZJU1.0 with identity, MAPQ and annotation); `loci_purged_vs_ZJU1.paf`; `minimap2.log` |
| `16_div_categoria/` | `pi_categoria.tsv`, `fst_categoria.tsv`, `derivados_categoria.tsv` |
| `17_fst_locus_gen/` | `fst_loci.tsv`, `fst_genes.tsv` (Fst, permutation p, BH q) |
| `18_regiones_pca/` | `pca_*.tsv` and `snps_*.tsv` for the two high-Fst regions (R1 NC_051772.1:114–125 Mb; R2 NC_051785.1:3.4–3.8 Mb) and the control (C1 NC_051772.1:150–161 Mb) |
| `19_ventanas/` | `ventanas_1Mb.tsv` (π and Fst per 1-Mb window) |
| `20_csq/` | `resumen_consecuencias.tsv`, `snp_consecuencia.tsv` (consequence class per SNP) |

Not included (too large; regenerated by the scripts): CRAM alignments, the joint VCFs of steps 09 and 11, the `meryl` databases and the per-sample fastp reports.

## Software

bcftools 1.21 (htslib 1.21) · BWA 0.7.17-r1188 · samtools 1.13 · minimap2 2.31-r1302 · fastp 1.3.6 · PLINK v1.9.0-b.7.7 · ADMIXTURE [version] · Merqury [version] · Python 3 (standard library; NumPy 2.5.1; Matplotlib; GeoPandas for the map). Weir & Cockerham Fst, π, bootstrap and permutation procedures are implemented in `diversidad.py` and `16`–`19`.

## Glossary of Spanish terms in the tables

| Term | Meaning |
|---|---|
| `grupo` | Population group. `MEDU_Interior`, `MEDU_CostaOeste`, `MEDU_Norte`: *A. diazi* (Mexican duck) groups; `MEDU_todas`: the three pooled. `MALL_silvestre`: wild mallard; `MALL_domestico_1/2`: domestic mallard; `HIB_silvestre`, `HIB_feral`, `MALL_silvestre_x_feral`: hybrid/feral categories (as in Brown et al. 2022b) |
| `clase` | `autosoma` autosome · `Z` · `W` |
| `categoria` | Annotation category: `CDS`, `UTR`, `ncRNA`, `pseudogen` (pseudogene), `intron`, `flanco_5p`/`flanco_3p` (5′/3′ flank), `intergenico` |
| `muestra`, `hermanos`, `quitar` | sample · relatives (siblings) · samples removed |
| `ic95_inf`, `ic95_sup` | Lower/upper 95% confidence limit |
| `fst_WC` | Weir & Cockerham Fst (ratio of sums over SNPs) |
| `p_perm`, `q_BH` | Permutation p-value; Benjamini–Hochberg q-value |
| `procedencia` | Provenance (software versions and md5 checksums) |
| `perdida_de_funcion`, `no_sinonima`, `sinonima`, `otra_codificante`, `no_codificante` | Loss of function, nonsynonymous, synonymous, other coding, non-coding |

## Citation and licence

If you use these data or code, please cite the manuscript above and, for the underlying reads, Brown et al. (2022b). Code: [licence, e.g. MIT]. Derived tables: [licence, e.g. CC BY 4.0]. Archived release: [Zenodo DOI].

Contact: [name, e-mail].

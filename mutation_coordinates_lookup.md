# Mutation coordinate lookup for unused_mutations.txt

Researched via ClinVar / literature on 2026-09-17. Two categories emerged:

**Update (same day):** cross-referenced every item below against the actual `Oncozoom_panel` data (`vcf_files/Oncozoom_panel/*.vcf`, the matching `QC/coverage/*_coverage.bed` amplicon design, and the VEP-annotated `maf_files/Oncozoom_panel/*.vep.maf`, all hg38/GRCh38, 27 samples). See **"Panel-specific findings"** at the bottom — it changes the practical answer for most rows. Short version: 8 of the 19 genes aren't even on this panel, and **no indel is called anywhere in this dataset** (VCF or MAF, all 27 samples), so every indel-type hotspot below (EGFR ex19del, APC 1309fs, BRCA1 185delAG, BRCA2 6174delT, NPM1 Type A, RNF43 G659fs) cannot currently be found in these files regardless of coordinate accuracy.

- **A. Specific, VCF-searchable coordinates** — a single recurrent variant (or small variant cluster) with known genomic coordinates.
- **B. Gene-wide / no true hotspot** — the literature description is a *class* of mutation (any truncating/splice variant across the gene), not a single locus. These can't be reduced to one VCF line; the best approach is to grep your VCF's annotation (SnpEff/VEP/ANNOVAR) for `GENE=X` + `consequence=frameshift|stop_gained|splice_*`, optionally restricted to the coordinate range given.

All coordinates below are **1-based**. GRCh37/hg19 given first since most clinical VCFs from this era use hg19; GRCh38 given where found. **Caveat on indels:** indel left-alignment/padding can differ between callers (GATK vs. others), so if an exact REF/ALT string doesn't match, search by position ± a few bp and gene name instead of the literal string.

---

## A. Specific coordinates

| # | Mutation | HGVS (cDNA/protein) | hg19 (GRCh37) | hg38 (GRCh38) | VCF-style (hg19) |
|---|----------|----------------------|----------------|----------------|-------------------|
| 1 | EGFR exon 19 deletion (most common variant, E746_A750del) | c.2235_2249del, p.Glu746_Ala750del | chr7:55,242,465-55,242,479 | chr7:55,174,772-55,174,786 | `chr7 55242465 . GGAATTAAGAGAAGC G` | 
| 3 | APC codon 1309 (MCR hotspot) | c.3927_3931delAAAGA, p.Glu1309fs | chr5:112,175,212-112,175,216 | chr5:112,839,515-112,839,519 | `chr5 112175212 . AAAAGAAAAGA AAAAGA` (5bp AAAGA del) |
| 5 | BRCA1 185delAG (AJ founder) | c.68_69delAG, p.Glu23fs | chr17:~41,276,044-41,276,046 | chr17:43,124,027-43,124,029 | `chr17 41276044 . CTCT CT` (approx — confirm exact REF/ALT against your caller's left-alignment) |
| 6 | BRCA2 6174delT (AJ founder) | c.5946delT, p.Ser1982fs | chr13:32,914,438 | — | `chr13 32914437 . GT G` (approx, T deletion at 32914438) |
| 11 | CHEK2 1100delC | c.1100delC, p.Thr367fs | chr22:29,091,857 | chr22:28,695,869 | `chr22 29091856 . TC T` (approx, C deletion at 29091857) |
| 18 | NPM1 type A frameshift (~80% of NPM1-mut AML) | c.860_863dupTCTG, p.Trp288fs | chr5:170,837,543-170,837,544 (dup) | — | `chr5 170837543 . C CTCTG` (TCTG duplication) |
| 19 | STK11 D176N | c.526G>A, p.Asp176Asn | chr19:1,220,433 G>A | chr19:1,220,434 G>A | `chr19 1220433 . G A` |

Sources: ClinVar variation records 163343 (EGFR), 816 (APC), 17662 (BRCA1), 9325 (BRCA2), 128042 (CHEK2), 13998 (NPM1), 182907 (STK11); dbSNP rs386833395, rs80359550, rs555607708, rs730881979.

**Notes on ambiguous/partial items:**
- **EGFR exon 19 del** — dozens of in-frame deletion/indel variants occur across exon 19 (chr7:55,242,415-55,242,525 hg19 is the exon span). The table row is only the single most common variant (E746_A750del, ~60% of exon 19 dels). If you want full coverage, search your VCF for **any indel in chr7:55,242,415-55,242,525** annotated to EGFR exon 19, not just this one line.
- **CDKN2A homozygous deletion** — this is a gene-level copy-number event, not a point mutation, so it won't show up as a normal small-variant VCF line unless your pipeline calls CNVs. Common deletion region (hg19): **chr9:21,970,277-21,975,386**; full CDKN2A locus: chr9:21,967,751-21,995,043 (hg19) / chr9:21,967,752-21,995,043 (hg38). Check your CNV/coverage output rather than the SNV/indel VCF.
- **RNF43 G659fs** (recurrent MSI-H hotspot, part of item 8) — single-base deletion in a 7-guanine homopolymer run in the coding sequence (c.1969-1976, resulting in p.Gly659Valfs*41). Gene is at chr17:56,431,199-56,494,527 (hg19); I could not pin the exact single-bp genomic position from public sources in this pass — if useful, search your VCF for any frameshift indel in RNF43 around that coding position, or I can dig further.
- **ARID1A truncating hotspot** (item 17) — the closest thing to a "hotspot" is slippage in a 7-guanine tract at c.5548 (chr1, reported as ~g.26,978,524 in one source, but that didn't cleanly match either hg19 or hg38 ARID1A gene spans I found — treat that number as unverified). Otherwise ARID1A truncating mutations are scattered gene-wide; best searched by gene + consequence.

---

## B. Gene-wide / class-of-mutation — not reducible to one coordinate

These need to be searched in your VCF as **gene name + variant consequence** (frameshift, stop-gained, splice donor/acceptor, essential-splice), not a single position. I've included gene coordinate ranges (hg19) and the specific region to restrict to, where a region narrows it meaningfully.

| # | Item | What to search for instead |
|---|------|------------------------------|
| 2 | MET exon 14 skipping | Not one mutation — splice donor/acceptor/polypyrimidine-tract variants at the exon 14 boundaries. Region (hg19): chr7:116,411,902-116,412,043 (splice regions), exon core chr7:116,411,694-116,412,154. Search for any splice-site variant (SNV or indel) in this window annotated to MET. |
| 4 | ATM truncating/splice hotspots | No single hotspot; search ATM (chr11:108,093,559-108,239,826, hg19) for frameshift/stop-gained/splice variants. |
| 8 | SMARCB1 / RNF43 | Two unrelated genes lumped together — worth clarifying which was intended. SMARCB1 (rhabdoid tumor suppressor, chr22:24,129,150-24,176,703 hg19): truncating mutations scattered gene-wide, no single hotspot. RNF43: see the poly-G hotspot noted in section A. |
| 9 | PIK3R1 hotspot deletions | Cluster of missense/in-frame-deletion mutations in the inter-SH2 (iSH2) domain, codons ~434-475 (exon 11-14 region), e.g. recurrent N564D/K567E and an exon-14-skipping splice deletion (M582_splice). No single coordinate — search PIK3R1 (chr5:67,511,548-67,597,649 hg19) restricted to that codon range for in-frame indels/missense. |
| 10 | MLH1 / MSH2 recurrent splice/truncating hotspots | Per Lynch-syndrome mutation literature, MMR genes have population-specific **founder** variants but no true mutational hotspot. Examples if useful: MLH1 c.589-2A>G, MLH1 c.2059C>T (Swedish founder), MSH2 c.942+3A>T (exon 5 skipping). Otherwise search MLH1 (chr3:37,034,841-37,092,337) / MSH2 (chr2:47,630,206-47,710,367) (hg19) for frameshift/stop-gained/splice variants. |
| 12 | TSC1/TSC2 truncating hotspots | No single hotspot; search TSC1 (chr9:135,766,735-135,820,020) / TSC2 (chr16:2,097,990-2,138,713) (hg19) for frameshift/stop-gained/splice variants. |
| 13 | NF1 splice/truncating hotspots | NF1 is very large (chr17:29,421,945-29,704,695, hg19) with almost entirely private truncating mutations — no recurrent hotspot to target. |
| 14 | SETD2 truncating hotspot | No established single hotspot; search SETD2 (chr3:47,057,898-47,205,467, hg19) for frameshift/stop-gained/splice variants. |
| 15 | EP300 recurrent missense/truncating hotspots | Recurrent alterations cluster in the HAT (histone acetyltransferase) domain (~codons 1284-1673) but without one canonical single-coordinate hotspot; search EP300 (chr22:41,488,632-41,576,081, hg19) restricted to that domain. |
| 16 | KMT2D (MLL2) recurrent truncating hotspots | Very large gene (chr12:49,412,758-49,449,120, hg19); truncating mutations scattered gene-wide, no hotspot. |

---

## Suggested next step
If your VCF is annotated (SnpEff/VEP), the fastest path for the "gene-wide" rows is something like:
```
bcftools view -R <gene_bed> your.vcf.gz | bcftools filter -i 'INFO/ANN ~ "frameshift|stop_gained|splice"'
```
or the equivalent in whatever annotation field your pipeline uses. Happy to write exact `bcftools`/`grep` commands once I know your VCF's annotation format (VEP CSQ, SnpEff ANN, ANNOVAR columns, etc.) and genome build.

---

## Panel-specific findings (Oncozoom_panel, checked against `19118XD-17-01_S1_L002.vcf` + all 27 samples)

The raw VCFs (`lofreq call --call-indels`) have **no gene/consequence annotation** — just DP/AF/SB/DP4/INDEL/HRUN. But there's a matching VEP-annotated MAF for every sample in `maf_files/Oncozoom_panel/`, which has gene symbol, Variant_Classification, HGVSp, ClinVar `CLIN_SIG`, and COSMIC/dbSNP IDs already — **use the MAF for gene/consequence filtering, not the raw VCF.** Build is GRCh38 throughout (VCF `chr` contigs, MAF `NCBI_Build=GRCh38`).

### 1. Panel coverage — 8 of the 19 genes aren't on this panel at all
The 63-gene Oncozoom panel (from `GENE=` tags in the coverage BED) does **not** include: **RNF43, MSH2, CHEK2, TSC2, SETD2, EP300, KMT2D/MLL2, ARID1A**. Those rows in section B are moot for this dataset regardless of coordinates — nothing at those loci is sequenced. Present: EGFR, MET, APC, ATM, BRCA1, BRCA2, CDKN2A, SMARCB1, PIK3R1, MLH1, TSC1, NF1, NPM1, STK11.

### 2. No indels anywhere in this dataset
Checked all 27 VCFs and all 27 MAFs — **zero indel calls** (`Variant_Type=SNP` for every single row; 0 rows flagged `INDEL` in the VCF INFO field). This is despite the lofreq command explicitly using `--call-indels`, so indels were either filtered out downstream or never survived calling at this depth/panel. **Practical effect:** EGFR exon 19 del, APC codon 1309 (c.3927_3931delAAAGA), BRCA1 185delAG, BRCA2 6174delT, NPM1 Type A (c.860_863dup), and RNF43 G659fs are all indels — none can be found in these files as currently delivered, independent of coordinate accuracy. Worth asking your bioinformatics pipeline whether a separate indel-calling output exists (e.g. an unfiltered lofreq indel VCF) that wasn't included in this folder.

### 3. Amplicon coverage check for the specific hotspots (of genes that ARE on the panel)
| Hotspot | hg38 position | Covered by an amplicon? |
|---|---|---|
| EGFR E746_A750del | chr7:55,174,772-55,174,786 | Yes — GCP_EGFR_12 (chr7:55174716-55174813) |
| APC codon 1309 | chr5:112,839,515-112,839,519 | Yes — GCP_APC_20 (chr5:112839499-112839597) |
| STK11 D176N | chr19:1,220,434 | Yes — GCP_STK11_2 (chr19:1220394-1220475) |
| NPM1 Type A | chr5:171,410,539-171,410,540 | Yes — GCP_NPM1_3 (chr5:171410508-171410589) |
| BRCA1 185delAG | chr17:~43,124,028 | **No** — nearest amplicon (GCP_BRCA1_14) ends at 43,115,849, ~8kb short |
| BRCA2 6174delT | chr13:32,340,301 | **No** — falls in the gap between GCP_BRCA2_19 (ends 32340061) and GCP_BRCA2_20 (starts 32340357) |
| CDKN2A common deletion region | chr9:21,970,277-21,975,386 | Partially — this is a CNV, not a point mutation; won't show in the SNV/indel VCF regardless, check coverage/CNV data |

So even setting the indel problem aside, BRCA1 185delAG and BRCA2 6174delT are outside this panel's amplicon design and would never be captured by it.

### 4. Direct scan of sample `19118XD-17-01_S1_L002` at the specific hotspot coordinates
- **STK11 D176N (chr19:1220433 G>A)** — present, but at AF=0.5% (DP=4559). That AF is indistinguishable from this assay's background noise floor (see below), so treat as unconfirmed, not a call.
- **EGFR exon 19 / APC codon 1309 / NPM1 Type A** — no indel present (expected, see #2); background SNVs nearby but not the actual deletion/duplication event.
- **BRCA1 185delAG target region** — zero coverage (expected, outside amplicons).

### 5. Background noise floor — important before trusting any low-AF hit
This VCF is raw, unfiltered `lofreq` output at very high depth (5,000-8,600x). At that depth, PCR/sequencing error alone clears the quality thresholds in the header (`min_snvqual_65`) — essentially **every genomic position in the panel has a low-AF (0.2-1.5%) SNV call**, whether real or not. I ran a systematic scan for truncating/splice-site variants in the gene-wide genes (ATM, MLH1, TSC1, NF1, SMARCB1, PIK3R1, MET) across all 27 samples/MAFs: **1,768 candidate truncating/splice hits, 1,252 of them at positions ClinVar calls "pathogenic"** (known Lynch/NF1/ATM/TSC1 mutation sites) — but the highest AF among all of them was ~1.5%, i.e. still inside the noise band. This is a known confounder: known pathogenic sites are often recurrent mutation hotspots for the same underlying mechanism (e.g. CpG deamination) that also drives sequencing/library-prep error, so "hits it a known pathogenic position" doesn't by itself distinguish signal from noise at these depths.
**Bottom line: nothing in this dataset currently clears a plausible significance threshold above background** for any of the 19 original driver mutations — the limiting factor isn't mutation-coordinate specificity anymore, it's variant confidence. Worth telling me your assay's validated LOD/AF cutoff (or whether you have matched normal, replicates, or a UMI-deduped/consensus VCF) so I can re-filter with an appropriate threshold, or check whether an indel-inclusive, better-filtered VCF exists upstream of what's in this folder.

### Files generated (for reuse across all your VCF/MAF files, not just sample 1)
- `specific_hotspots.tsv` — the confirmed single-coordinate hotspots (hg38) that ARE on this panel.
- `gene_wide_amplicons.bed` — amplicon coordinates for the 7 "gene-wide" genes present on the panel (ATM, MET, MLH1, NF1, PIK3R1, SMARCB1, TSC1).
- `scan_hotspots.sh` — scans all 27 VCFs against `specific_hotspots.tsv` (→ `hotspot_hits.tsv`) and for indels inside `gene_wide_amplicons.bed` (→ `gene_wide_indel_hits.tsv`, currently empty — see #2).
- `scan_gene_wide.sh` — joins the VEP MAFs (gene/consequence/ClinVar/COSMIC) with the matching VCF (AF/DP/FILTER) for the gene-wide genes, restricted to truncating/splice classes (→ `gene_wide_truncating_hits.tsv`, 1,768 rows across 27 samples).

# Methods

*Computational audit and structural–metatranscriptomic re-evaluation of Anthropic Claude Conjecture #68 ("Some freshwater T4-like phages may supply their own 16S ribosomal RNA to host ribosomes").*  
**Date:** 2026-12-18  
**Scope:** Purely computational re-analysis of primary public genomic, metagenomic, metatranscriptomic, and experimental cryo-EM datasets.

---

## Study design and target claims

We archived the primary text, input accessions, analytical parameters, and statistical claims of Anthropic Claude Conjecture #68 (`https://conjectures.claude.com/genome-gazing/68`, released 2026-12-17; local snapshot `data/conjecture_68_snapshot_2026-12-18.txt`) and partitioned the conjecture into two independently testable hypotheses:

1. **Genomic and transcriptional claim:** Uncultured freshwater T4-like huge phages encode and actively transcribe a full-length, structurally intact, divergent 16S rRNA gene in the absence of 23S and 5S rRNA genes.
2. **Functional hybrid-ribosome claim:** Phage-encoded 16S rRNA undergoes 3′ maturation and assembles with 20 host small-subunit (SSU) ribosomal proteins into translation-competent hybrid 30S subunits during lytic infection, as inferred from reverse-transcriptase (RT) misincorporation signatures of RsmE-catalyzed *N*³-methylation at 16S position `U1498` (`m³U1498`) in freshwater metatranscriptomes.

All local computations were executed on macOS (`macOS 27.2.1`, Apple Silicon `arm64`) using `Python 3.14.10` (standard library only, with automatic `compression.zstd` → `zstandard` → `zstd` CLI fallback for Python `3.10+` compatibility and zero external Python bioinformatics dependencies), `Apple clang 21.0.0` (`clang-2100.1.1.101`, compiled with `-O3` and `-lz`), `zstd 1.5.7`, and `curl 8.7.1` (`libcurl`, `zlib 1.2.12`).

---

## Public datasets and sequence retrieval

Primary sequences, GenBank feature tables, and SRA/ENA run metadata were retrieved programmatically from NCBI GenBank/RefSeq (E-utilities `esearch`/`efetch`/`esummary`, `0.5–0.6 s` inter-request throttling; NCBI Datasets v2 API), the European Nucleotide Archive (ENA Portal API), the RCSB Protein Data Bank (`files.rcsb.org`), and the Logan planetary-scale public de Bruijn assembly archive on AWS S3 (`https://logan-pub.s3.amazonaws.com/`).

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| Target conjecture | `conjectures.claude.com/genome-gazing/68` | Reference claims, inputs, cutoffs, and test counts | `data/conjecture_68_snapshot_2026-12-18.txt` |
| European lake MAGs (`PRJEB75477`) | `GCA_964879565.1` (`CBBGJA010000009.1`, 80,316 bp), `GCA_964981545.1` (`CBBVLC010000032.1`) | Reference phage 16S (0-based `59371..60903`, 1,532 bp) and MEGAHIT chimera breakpoint audit | `data/phage_16S_CBBGJA.fna` |
| Bacterial reference genomes | `NC_000913.3` (*Escherichia coli* K-12 `rrsA` `4035531..4037072`, 1,542 nt); `OZ248351.1` (*Polynucleobacter hahnii* ZE-4, 2,289 CDSs) | Common 1-based 16S coordinate frame, cellular 3D control, host `bS21`, and host RBS baseline | `data/ecoli_16S_rrsA.fna` |
| Empty-site freshwater T4-like phages (`PRJEB35770`) | `LR796341.1` (*Maltschvirus maltsch*, 332 kb, 431 CDSs), `LR797502.1` (340 kb), `LR797099.1`, `LR796776.1`, `LR796758.1` | Empty-site `ClpX–bS21–…–IbpA–COG2127` synteny, empty-site phage `bS21` (`CAB4138180.1`), and phage RBS baseline | Retrieved via NCBI `efetch` |
| Uncultured freshwater 16S Sanger clones (`core_nt`) | `JN656783.1`, `JN656790.1`, `AY947960.1`, `AY948046.1`, `EF520461.1`, `EF520477.1` | Crown vs. basal clade divergence, GC/AT bias, fixed vs. polymorphic and private substitution classes | `data/genbank_clones_16S.fna` |
| Lavaca River TX Nanopore metagenomes (`PRJNA1126728`) | `SRR29492075` (273.6 MB), `SRR29492108` (340.1 MB), `SRR29492104` (451.8 MB) via Logan `c/` contigs | Independent closed-phage `h45`, complete 16S-linked phage `bS21`, σ⁷⁰ promoter, 5′/3′ RNase III stem, `DnaK` junction, and co-occurring empty-site phages | `data/logan_texas_16S_bs21.fna` |
| Elbe estuary & German pond DNA | `ERR14949450` (`PRJEB54081`, 362.7 MB), `ERR14949533` (RNA, 304.6 MB), `SRR33770517` (German pond DNA, 238.0 MB) via Logan `c/` | Independent European 5′ RNase III leader and German pond DNA phage `16S–DnaK` reference (`SRR33770517_860146`) | `data/logan_texas_16S_bs21.fna`, `data/logan_ponds_tiebreaker.fna` |
| Raritan River rRNA operon amplicons (`PRJNA780327`) | 18 raw ENA `.fastq.gz` runs (Sites 1–3) + all 135 runs via Logan `c/` contigs (`646.5 MB`, 0 errors) | Full-length cellular `16S–ITS–23S` operon extraction, consensus polishing, chimera check, and complete 135-run `h45` allele census | `data/PRJNA780327_true_operons.fna` |
| German kettle-hole pond metatranscriptomes (`PRJNA640812`) | 94/98 runs via Logan `c/` contigs (`1,006.6 MB`, `28,291,435` contigs); 12 high-priority runs via Logan `u/` unitigs (`137–267 MB` logged) | `U1498` RT-mismatch × `h45` (`TAGGG` vs. `TAGCC`) linkage audit and 3′ pre-rRNA maturation cliff (`SRR12063611` `9.48M` + `SRR12063583` `9.50M` unitigs) | `data/logan_ponds_tiebreaker.fna`, `data/trailer_maturation_cliff.tsv` |
| Luxembourg stranded surface-water RNA (`PRJNA1418084`) | `SRR37483954` via Logan `c/` (`30.6 MB`) and `u/` (`401.9 MB`) + ENA R1 scout | Independent RNA confirmation of crown-clade phage 16S transcription | Streamed via Logan S3 / ENA |
| Cryo-EM / X-ray ribosome structures (RCSB PDB) | `7K00` (2.0 Å *E. coli* 70S, 3.51 MB); `7O5H` (*E. coli* 30S–KsgA, 0.82 MB); `4E8B` (*E. coli* RsmE, 0.06 MB) | 3D heavy-atom contact mapping (nucleobase vs. sugar–phosphate backbone) | Cached locally from `files.rcsb.org` |
| Cellular `h45`/`bS21` genomic controls | `CP002536.1` (*Deinococcus proteolyticus*), `CP002042.1` (*Meiothermus silvanus*), `NC_065389.1` (*Symbiochloris* chloroplast), `CP003156.1` (*Ca. Tremblaya princeps*), `CP003978.1` (*Ca. Kinetoplastibacterium*), `LC099498.1` | Phylogenetic co-occurrence test of `C1525–C1526` `h45` stems with `rpsU` (`bS21`) loss | Retrieved via NCBI `efetch` |

---

## Locus integrity and empty-site synteny

To audit assembly integrity and flanking gene order in the GenBank metagenome-assembled genomes (MAGs) cited by the conjecture, `GCA_964879565.1` (`CBBGJA010000009.1`, 80,316 bp) and `GCA_964981545.1` (`CBBVLC010000032.1`) were aligned and compared against *P. hahnii* ZE-4 (`OZ248351.1`) and five published freshwater T4-like huge phages (`LR796341.1`, `LR797502.1`, `LR797099.1`, `LR796776.1`, `LR796758.1`) using `scripts/audit_16s.py` and `scripts/audit_its_and_virion_rbs.py`.

- **Chimera breakpoint profiling:** Sliding-interval GC% and pairwise identity against `OZ248351.1` and `LR796341.1` localized an exact short-read MEGAHIT assembly chimera in `CBBGJA010000009.1`: coordinates `0–59,371 bp` (`44.7%` GC, `100%` identity to *P. hahnii* ZE-4) transition across the universally conserved 5′ end of 16S (`59,371–60,903 bp`, `1,532 bp`, `49.28%` GC) directly onto a `Maltschvirus`-like T4 phage backbone (`60,903–80,316 bp`, `39.02%` GC; translated ORFs matching `IbpA` [HSP20], `COG2127`, and `UFOVP328_379` at `~75%` amino acid identity to `LR796341.1`). The same chimeric junction pattern was confirmed at the 5′ 16S end of `CBBVLC010000032.1` (*Legionellaceae* MAG).
- **Empty-site synteny and 3′ trailer retention:** Comparing `CBBGJA010000009.1` against `LR796341.1` (`ClpX–bS21–hyp–GroES–GroEL–IbpA–COG2127`, lacking 16S) and `LR797502.1` established `bS21–IbpA` as a hypervariable auxiliary-gene insertion hotspot. Immediately downstream of the 16S anti-Shine–Dalgarno (anti-SD) end (`ATCACCTCCTTT`), `CBBGJA010000009.1` retains `~45 bp` of bacterial 3′ RNase III trailer sequence (`CTAGAAAATGATGCTTACTAAAGTGTCCACACTTATTGATTG` vs. *P. hahnii* `CTAGAGAATGATGCTGGAACTTTAGTGCCCACACTTATCGATTG`, `13/14` identity `40 bp` downstream) followed by a `157-bp` intergenic spacer ahead of `IbpA` without a canonical Rho-independent terminator hairpin.

---

## Phage `bS21` and `h45` recovery from Logan assemblies

Because the Lavaca River Texas Nanopore metagenomes (`PRJNA1126728`) have no GenBank assemblies and raw FASTQ files span `30.1–45.7 GB` per run, we bypassed congested server-side NCBI SRA BLAST queues by streaming pre-assembled Logan `k = 31` de Bruijn contigs (`https://logan-pub.s3.amazonaws.com/c/<ACC>/<ACC>.contigs.fa.zst`) for `SRR29492075` (`273.6 MB`), `SRR29492108` (`340.1 MB`), `SRR29492104` (`451.8 MB`), Elbe estuary `ERR14949450` (`362.7 MB`), and German pond DNA `SRR33770517` (`238.0 MB`).

### 1. Clade-unique 14-locus 12-mer scanner (`scripts/fscan_fa.c`, `data/ultra_loci.txt`)

Fourteen clade-unique 16S target regions (`16–36 bp` each; minimum `4–7` mismatches to *E. coli* `rrsA` and *P. hahnii* ZE-4 16S) were compiled in `data/ultra_loci.txt`:

| Locus | Sequence (`5' → 3'`) | Length (bp) | Overlapping 12-mers | Region / Role |
|---:|---|---:|---:|---|
| 1 | `TAACATCGGAACATACCTTGTAGCGG` | 26 | 15 | 5′ clade-divergent helix |
| 2 | `TAACAAATTGAAAGAT` | 16 | 5 | V1–V2 clade signature |
| 3 | `ACTACAAGATTGGCCG` | 16 | 5 | Divergent internal loop |
| 4 | `AAAGCTCTTTTACTTG` | 16 | 5 | Divergent internal stem |
| 5 | `GTAAAGAATTTGTAGG` | 16 | 5 | Divergent internal stem |
| 6 | `GTGAGAGGTAAGTGGAATTCCTAGTG` | 26 | 15 | Central domain clade motif |
| 7 | `GGCGACTTACTGGCAC` | 16 | 5 | Central domain clade motif |
| 8 | `CTGACGCTGAGAAATGAAAGCGTGGG` | 26 | 15 | Central domain clade motif |
| 9 | `TGTCAACTCGTATTTG` | 16 | 5 | 3′ major domain clade motif |
| 10 | `GGTCGGTACAGAGAGC` | 16 | 5 | 3′ major domain clade motif |
| 11 | `TCTCACAAAACCGATCCTAGTCCGGA` | 26 | 15 | 3′ major domain clade motif |
| 12 | `CCATGGAAGTTGTTATCATTAGAAGTGAATATTTTA` | 36 | 25 | 1400–1445 clade tract |
| 13 | `CAAGGAGGAAGTTCACCACAGTGGTAGCGATGACTG` | 36 | 25 | 1450–1488 clade tract |
| 14 | `TAGGGGTACCGGAAGGTGCCCCTGG` | 25 | 14 | Remodeled phage `h45` (`1506–1530`) |

All `159` overlapping 12-mers and their reverse complements were bit-packed (`2 bits/base`, masked with `0xFFFFFFu`) into a `16 MB` direct-address lookup table (`uint8_t km_loc[1 << 24]`), storing locus ID `loc` (`1..14`) for forward 12-mers and `loc + 128` (`129..142`) for reverse-complement 12-mers. Each streamed FASTA record was scanned in linear time ($O(L)$), tracking per-strand total hits (`fh`, `rh`) and distinct-locus bitmasks (`fl`, `rl`, counted via `__builtin_popcount`). Contigs were retained at `min_hits >= 10` and `min_loci >= 2` on the same strand (self-test on `data/phage_16S_CBBGJA.fna`: `159` hits across all `14` loci).

### 2. Six-frame phage `bS21` recovery (`scripts/find_bs21.c`)

To recover phage-encoded `bS21` directly without sequence alignment servers, `scripts/find_bs21.c` translated all contigs (`len >= 160 bp`) across all six reading frames using the standard bacterial genetic code and scored every 45-amino-acid ungapped window against the conserved core (`0-based indices 12..56`, length `45 aa`) of both empty-site phage `bS21` (`LR796341.1` `CAB4138180.1`, `74 aa`: `VKPIYGNSVIVKDGKVEQALRKFKKKVMESGLLQELRDREFYEKPTTARKKKKAAAKNRHRKELAKQALPKKLY`) and *E. coli* `bS21` (`PDB: 7K00` chain `U`, `71 aa`: `MPVIKVRENEPFDVALRRFKRSCEKAGVLAEVRRREFYEKPTTERKRAKASAVKRHAKKLARENARRTRLY`). Hits with exact identity score $\ge 18/45$ were emitted, and full DNA contigs were dumped for strong phage matches (`score >= 20/45` to `REF1`).

Recovered complete Texas phage `bS21` (`SRR29492108_2522456`, `ka:f:12.0`, `73 aa`, physically joined to the 5′ end of 16S) was aligned by anchoring on the universally conserved `KPT` motif (`residues 40–42` in 1-based *E. coli* `bS21` numbering including initiator Met1; note: anchoring on `KPT` rather than `KP` avoids matching the N-terminal `VKPI` of `LR796341.1`) and evaluated across all `16S`-contacting residues (`<= 4.0 Å` in `7K00`) against `LR796341.1` (`52/73 = 71.2%` full-length identity; `52/72 = 72.2%` excluding initiator Met1; `Y38, K40, P41, T42, R45, K46` = `YEKPTT` `100%` conserved, while adjacent substitutions `E36Q/F37T/E44R` lie `5.7–6.8 Å` from 16S in `7K00`), *E. coli* `bS21`, and five co-occurring empty-site Texas `bS21–dnaK` phages (`SRR29492075_21831`, `576043`, `128343`, `154442`, `654379`).

### 3. De Bruijn graph traversal and 5′/3′ RNase III stem verification (`scripts/walk_logan.py`)

Contigs spanning the 5′ start of 16S (`AGAGTTTGATCCTGGCTCAG` and variants with $\ge 60$ bp upstream flank) and the 3′ trailer (`CGATAAGTGTGGGCACT` / `CGATAAGTGTGAGCACT`) were extended via breadth-first traversal (`max_depth = 2–3`) of Logan header link tags (`L:<strand>:<node>:<strand>`). Across the `478-bp` intergenic spacer between Texas phage `bS21` stop and `AGAGTTTGATC` (`SRR29492108_2522456`) versus the 3′ trailer past `ATCACCTCCTTT` into phage `dnaK` (`SRR29492108_309237`), every `30-bp` antiparallel window pair was scored for Watson–Crick (`A–T`, `G–C`) and wobble (`G–T`) complementarity, identifying an intact `29/30`-bp (`28` WC + `1` G•U) bacterial RNase III processing stem (`5′ = −101`, `3′ = +20`, also confirmed in `SRR29492075_1416333` and Elbe `ERR14949450_1563883`). Canonical bacterial tandem `P1/P2` σ⁷⁰ promoter elements (`P1`: `TTGACA`–17 bp–`TACACT` and `P2`: `TTGACA`–17 bp–`TAAACT`, separated by ~100 bp with an upstream A-tract UP-element, mirroring bacterial `rrn` operons) were mapped by exact pattern search.

---

## Alignment, `h45` covariation, and RBS profiling

All full-length and partial (`8F–1492R`) 16S sequences (`CBBGJA`, *P. hahnii* ZE-4, six GenBank freshwater clones `JN656783.1`, `JN656790.1`, `AY947960.1`, `AY948046.1`, `EF520461.1`, `EF520477.1`, and the polished Raritan cellular operon consensus) were mapped into a common 1-based *E. coli* `rrsA` (`1,542 nt`) coordinate frame via a custom banded semi-global Needleman–Wunsch aligner (`scripts/align_clade.py`: `band = 90`, `match = +2`, `mismatch = -1`, internal `gap = -2`, zero-cost terminal gaps on query ends).

### 1. Functional-site and substitution classification (`scripts/check_lethal_16s.py`, `scripts/stress_test_h45_part2.py`)

Across `E. coli` coordinates `30–1479` (covered by both full-length sequences and `8F–1492R` Sanger clones), we audited:
- **49 classic dominant-lethal / universally conserved 16S sites** (Yassin et al., *PNAS* 2005), including decoding center (`G530`, `A1492`, `A1493`, `C1400`, `U1498`), `U1409–A1491` (`47/49` identical to *E. coli* plus `2/49` canonically covaried as *Betaproteobacteria* `U1409–A1491`, shared with *P. hahnii*, yielding `49/49` functionally intact), and intersubunit bridges (`B2a` `1408–1413` & `1488–1495`, `B3` `1482–1487`, `B5` `1417–1423` & `1472–1478`, `B6` `1428–1433`, `B7a` `700–706`, `B7b` `770–778`, `B8` `338–350`), plus `uS4` (`404–438`) and `bS21` `h23/h26` (`718–728`) binding elements. *(Note: crown Sanger clones `JN656783.1` and `JN656790.1` terminate at `1506–1510 = TAACC` because of universal PCR primer `1492R` overwrite, whereas basal clone `EF520461.1` retains `1506–1511 = TAGCCG`; `1492R`-primed bases were excluded from `h45` allele inference.)*
- **Substitution partitions across sites conserved between *E. coli* and *P. hahnii* (`N = 1,162` sites in `30–1479` with 3D coordinates in `7K00`):**
  1. **61 fixed ancestral clade substitutions** where *E. coli* == *P. hahnii* and all 7 clade members (`CBBGJA` + 6 GenBank clones) share a derived base (`35/61` GC→AT).
  2. **101 within-clade polymorphic sites** (`99` mapped to `7K00` coordinates) where *E. coli* == *P. hahnii* and $\ge 5$ clade members cover the position with $\ge 2$ alleles.
  3. **16 `CBBGJA`-private substitutions** where `CBBGJA` differs from a unanimous consensus across all four crown-clade clones (`JN656783.1`, `JN656790.1`, `AY947960.1`, `AY948046.1`).

### 2. Helix 45 (`positions 1506–1530`) stem covariation

All recovered cellular and phage `h45` alleles were aligned base-for-base to 1-based *E. coli* `rrsA` (`AACAAGG` = `1499–1505`; 10-bp antiparallel stem `1506:1529` through `1515:1520`, carrying two universal `U•G` wobble pairs at `1506:1529` and `1512:1523`; tetraloop `1516–1519` = `GGAA`; base `1530` = `G`):

| Source / Allele | `1506–1530` (`5' → 3'`) | `1508:1527` | `1509:1526` | `1510:1525` | `1511:1524` | `1514:1521` | `1515:1520` | Stem pairs (incl. `1506•1529`, `1512•1523`) |
|---|---|---|---|---|---|---|---|---|
| *E. coli* K-12 `rrsA` (`7K00`) | `TAACCGTAGGGGAACCTGCGGTTGG` | `A–U` | `C–G` | `C–G` | `G–C` | `G–C` | `G–C` | `8 WC + 2 G•U` |
| *P. hahnii* ZE-4 | `TAGCCGTATCGGAAGGTGCGGCTGG` | `G–C` | `C–G` | `C–G` | `G–C` | `U•G` | `C–G` | `7 WC + 3 G•U` |
| Raritan cellular operon (`Operon_Cons10`) | `TAGCCGTAGCGGAAGCTGCGGCTGG` | `G–C` | `C–G` | `C–G` | `G–C` | `G–C` | `C–G` | `8 WC + 2 G•U` |
| Europe `CBBGJA` & German pond DNA `SRR33770517` | `TAGGGGTACCGGAAGGTGCCCCTGG` | `G–C` | **`G–C`** | **`G–C`** | `G–C` | `C–G` | `C–G` | `8 WC + 2 G•U` |
| Texas `SRR29492108` & `SRR29492075` (phage DNA) | `TAGGGGTACCGGAAGGTGTCCCTGG` | `G–C` | **`G–C`** | **`G–C`** | `G•U` (`C1524U`) | `C–G` | `C–G` | `7 WC + 3 G•U` |
| German pond RNA `SRR12063611_535088` (covaried phage) | `TAGGGGTAGCGGAAGCTGTCCCTGG` | `G–C` | **`G–C`** | **`G–C`** | `G•U` (`C1524U`) | **`G–C`** | `C–G` | `7 WC + 3 G•U` |

### 3. Shine–Dalgarno (RBS) usage (`scripts/audit_bs21_rbs.py`, `scripts/audit_its_and_virion_rbs.py`)

Upstream translation initiation windows (`-20..-1 nt` relative to annotated start codons) were extracted for all `431` CDSs of empty-site phage `LR796341.1` (stratified into virion/late `n = 10` [`20.0%` 4–5 nt SD, Fisher *P* = `0.20` vs early `42.0%`] vs. other/early CDSs by annotation keywords) and all `2,289` CDSs of *P. hahnii* ZE-4 (`OZ248351.1`). Canonical Shine–Dalgarno presence was scored as an exact match to `AGGAG`, `GGAGG`, `GGAG`, `GAGG`, or `AGGA` within `-18..-4 nt`, accompanied by full 5-mer frequency spectra across the 12-nt window `-16..-5 nt` (`u[4:16]`; unique-CDS occurrence verified equal to total counts for the top 4 canonical 5-mers).

---

## Three-dimensional cryo-EM contact mapping and cellular `bS21` controls

Heavy-atom 3D coordinates (`ATOM` records only) were parsed directly from gzip-compressed mmCIF files for `PDB: 7K00` (2.0 Å *E. coli* 70S ribosome; chain `A` = 16S rRNA, chain `a` = 23S rRNA, chains `B–U` = 20 SSU ribosomal proteins, with chain `U` = `bS21`) and `PDB: 7O5H` (*E. coli* 30S–KsgA complex; chain `A` = 16S, chain `V` = KsgA/RsmA) (`scripts/map_3d_ribosome.py`, `scripts/map_ksga_7o5h.py`, `scripts/stress_test_h45_part2.py`).

### 1. mmCIF coordinate parsing and QC correction

In mmCIF `_atom_site` tables, columns `_atom_site.group_PDB`, `_atom_site.auth_asym_id`, `_atom_site.auth_seq_id`, `_atom_site.auth_comp_id`, `_atom_site.auth_atom_id`, and `_atom_site.Cartn_{x,y,z}` were parsed. Because ribose heavy-atom identifiers containing a prime (`'`) are double-quoted in mmCIF (e.g., `"O2'"`, `"C5'"`), atom names were normalized using `.strip('"')` **only** (retaining the prime `'`) and partitioned into sugar–phosphate backbone atoms (`P`, `OP1`, `OP2`, `O5'`, `C5'`, `C4'`, `O4'`, `C3'`, `O3'`, `C2'`, `O2'`, `C1'`) versus nucleobase atoms (all other heavy atoms). *(QC note: initial versions of `scripts/check_base_contacts_clean.py` and `scripts/audit_bs21_rbs.py` misclassified quoted ribose atoms; `audit_bs21_rbs.py` was patched and `stress_test_h45_part2.py` additionally evaluates modified `HETATM` rRNA nucleotides in `7K00`.)*

### 2. Spatial hashing, contact thresholds, and disjoint Fisher contingency tests

All partner heavy atoms (`7K00` chains `B–U` and `a`) were indexed into a `5.0 Å` cubic spatial hash grid (`floor(coord / 5.0)`). For each 16S nucleotide, distances were computed across all partner atoms in the `3 × 3 × 3` neighboring grid cells; a nucleotide was scored as making a direct nucleobase contact if any non-backbone heavy atom lay within Euclidean distance $\le 4.0\text{ Å}$ of any partner heavy atom. For `7O5H` (30S–KsgA), all 16S–KsgA heavy-atom distances $\le 4.5\text{ Å}$ were enumerated exhaustively. All depletion tests against the conserved background (`E. coli == P. hahnii`, `195/1,162 = 16.8%`) were computed on strictly **disjoint** $2 \times 2$ partitions (each mutation set vs. the complement inside `bg_cons`).

- **Exact 3D nucleobase-contact rates (`7K00`, 16S positions `30–1479`, $\le 4.0\text{ Å}$):**
  - All 16S `ATOM` sites: `214/1,429` (`15.0%`); conserved *E. coli* == *P. hahnii*: `195/1,162` (`16.8%`). Including the 7 post-transcriptionally modified `HETATM` nucleotides inside `30–1479` (`516, 527, 966, 967, 1207, 1402, 1407`, all 7 conserved, 3 making nucleobase contacts) gives `198/1,169` (`16.94%`), slightly strengthening depletion.
  - Cellular divergence control (*P. hahnii* vs. *E. coli*): `19/247` (`7.7%`).
  - All `CBBGJA` vs. *P. hahnii* differences: `14/247` (`5.7%`).
  - Fixed ancestral clade mutations: `1/61` (`1.6%`; disjoint within `bg_cons`: `1/60` vs `194/1,102`, two-sided Fisher *P* = `2.7 × 10⁻⁴`; lone core hit is `G134A ↔ bS16 Arg25.NH1` at `3.20 Å`).
  - Within-clade polymorphic sites: `5/99` (`5.1%`; disjoint `5/99` vs `190/1,063`, two-sided Fisher *P* = `3.9 × 10⁻⁴`; hits: `G450↔bS16`, `G668↔uS15`, `U828↔uS2`, `G941↔uS9`, `G1297↔uS7`).
  - `CBBGJA`-private mutations vs. 4 crown clones: `0/16` (`0.0%`; disjoint within `bg_cons`: `0/11` vs `195/1,151`, *P* = `0.23`).
- **Helix 45 (`1506–1530`) partner contacts:**
  - **`7K00` (`bS21`, chain `U`):** `G1526.N7` ↔ `Lys40.NZ` (`2.51 Å`), `G1525.N7` ↔ `Lys40.NZ` (`3.40 Å`), `U1527.C5` ↔ `Thr42.OG1` (`3.56 Å`), and `G1530.O6` ↔ `Lys46.NZ` (`2.36 Å`; `G1530.N7` `2.91 Å`).
  - **`7O5H` (KsgA, chain `V`, $\le 4.5\text{ Å}$):** Zero contacts to the remodeled lower stem (`1508–1510`/`1525–1527`); backbone-only phosphate contacts at `A1513.O3'–Arg222.CG` (`3.5 Å`), `G1514.OP2–Lys155.NZ` (`2.6 Å`), `G1515.OP2–Arg221.NH1` (`3.0 Å`); backbone + base contacts across the conserved `GGAA` tetraloop (`G1516–A1519`, `2.6–3.6 Å`) and `C1520` (`OP2–Lys186.N` `2.6 Å`, `C6–Val187.CG1` `3.6 Å`).

### 3. Phylogenetic `h45`–`bS21` genomic control

GenBank `core_nt` BLAST hits sharing `C1525–C1526` or `C1526–C1527` in `h45` (*D. proteolyticus* `CP002536.1`, *M. silvanus* `CP002042.1`, *Symbiochloris* chloroplast `NC_065389.1`) and genome-reduced *Burkholderiales* endosymbionts (*Ca. Tremblaya princeps* `CP003156.1`, *Ca. Kinetoplastibacterium* `CP003978.1`) were audited via GenBank feature tables (`efetch rettype=ft`) for `rpsU` (`bS21`). Only `Ca. Tremblaya princeps` encoded `rpsU` (and lacks the `C1525–C1526` stem); `rpsU` was absent from all three `C1525–C1526` cellular genomes (a string match to `S21` in *M. silvanus* was verified as UniProt ID `C1XS21`, a DUF45 metal-dependent hydrolase, not `rpsU`).

---

## Extraction and validation of cellular `16S–ITS–23S` operons (`PRJNA780327`)

To test whether extant freshwater bacteria carry closely related 16S rRNA genes inside bona fide cellular `16S–ITS–23S` operons, we analyzed Nanopore full-length rRNA operon amplicons (~4.0–4.2 kb) from Raritan River biofilms (`PRJNA780327`, 135 total runs).

1. **Native-`zlib` FASTQ streaming (`scripts/kscan_gz.c`, `scripts/pull_operons_zlib.py`):** Because macOS Apple `gzip` terminated prematurely (~14%) on concatenated multi-member ENA `.fastq.gz` streams, we implemented a native-`zlib` C scanner (`gzdopen(0, "rb")`, `gzbuffer(gz, 1 << 20)`) using the identical 14-locus 12-mer lookup table (`data/ultra_loci.txt`, `min_hits = 10`, `min_loci = 3` on the same strand). Across 18 runs spanning Sites 1–3 (`3` concurrent streams), runs completing without EBI FTP resets confirmed 100.0% read-count parity with ENA metadata (`gzerr = 0`; e.g., `SRR16943583` `6,893/6,893`, `SRR16943551` `7,329/7,329`, `SRR16943552` `9,645/9,645`, `SRR16943600` `10,726/10,726`, `SRR16943574` `21,712/21,712`, `SRR16943504` `33,678/33,678`), while several later Site 2/3 streams hit EBI FTP connection resets (`gzerr = -5`; e.g., `SRR16943505` yielded `25,164/43,109` reads and 6 hits), recovering 44 candidate reads (`data/PRJNA780327_true_operons.fna`) and motivating the complete 135-run Logan `c/` sweep below.
2. **Operon filtering, consensus polishing, and chimera verification (`scripts/polish_operon_consensus.py`, `scripts/audit_its_and_virion_rbs.py`):** Candidate reads were oriented to the sense strand and scored by exact 11-mer overlap to `CBBGJA` 16S (`ph11`) minus *P. hahnii* ZE-4 16S (`oz11`). Ten full-length (~4.0–4.1 kb) divergent operons met `ph11 - oz11 >= 50` and were aligned to *E. coli* `rrsA` (`band = 90`, `+2/-1/-2`) to build a column-by-column majority-vote 16S consensus requiring $\ge 4$ non-gap votes per column (`Operon_Cons10`, `1,535 bp`, `49.77%` GC; `89.6%` identical to `CBBGJA`, `91.3%` to `EF520461.1`, `84.0%` to `OZ248351.1`). Six reads with intact 16S-end and 23S-start anchors had compressed, tRNA-free internal transcribed spacers (`252, 255, 257, 259, 261, 263 bp`, verified against *P. hahnii* ZE-4's 523-bp tRNA-Ile-bearing ITS), and independent NCBI `core_nt` `blastn` queries on 16S vs. 23S halves (`JB1X7NCP016`, `JB275D05016`) confirmed matching *Burkholderiales* divergence (`~78–80%` raw / `~84–85%` error-corrected identity), ruling out PCR chimerism.
3. **Complete 135-run `h45` allele survey (`scripts/scan_raritan_logan.py`):** All 135 `PRJNA780327` runs were screened via Logan `c/` contigs (`646.5 MB`, `0` errors, `72.9 s`) for phage `h45` (`TAGGGGTACCGGAAGGT`, `GGAAGGTGCCCCTGG`, `GGAAGGTGTCCCTGG`) versus generic *Betaproteobacteria* cellular `h45` 17-mers (`TAGCCGTAGCGGAAGCT`, `TAGCCGTACCGGAAGGT`), yielding `0` phage `h45` hits, `9,005` generic *Betaproteobacteria* `TAGCC` contigs, and `1` `CLADE_V1` hit. *(Note: `scan_raritan_logan.py` predated discovery of the covaried Pond 611 phage `TAGGGGTAGCGGAAGCT` allele and did not query that variant.)*

---

## Metatranscriptomic `U1498`–`h45` linkage analysis (`PRJNA640812` and `SRR37483954`)

To resolve whether the `U1498` RT-mismatch signal in German kettle-hole pond metatranscriptomes (`PRJNA640812`, `98` total RNA runs, `623.6 GB` raw FASTQ) originates from phage 16S (`h45` position 1509 `G`: `TAGGG...`) or from a co-occurring cellular bacterium (`h45` position 1509 `C`: `TAGCC...`), we performed a two-tier screen of Logan `c/` contigs and high-resolution Logan `u/` unitigs (uncompacted `k = 31` de Bruijn graph branches annotated with mean k-mer abundance `ka:f`, preserving alternative single-nucleotide RT-mismatch bubbles at `U1498` down to `ka:f ≈ 1.5`).

### 1. Tier 1: Pond-wide Logan `c/` contig screen

All `94` available `PRJNA640812` runs in Logan `c/` (`SRR12063528`–`SRR12063625`, `1,006.6 MB`, `28,291,435` contigs, `148.4 s`; four runs [`SRR12063588`, `SRR12063611`, `SRR12063615`, `SRR12063618`] returned HTTP 404 in `c/` but were present in `u/`) were screened with `fscan_fa` (`min_hits = 8`, `min_loci = 2`), targeted `h45`/1450/phage-`DnaK` probes, and regex extraction spanning `AACAAGGTA…ATCACCTCCT`. Luxembourg stranded RNA (`SRR37483954`, `30.6 MB`) and Elbe estuary RNA (`ERR14949533`, `304.6 MB`) were screened identically.

### 2. Tier 2: Unitig-level `U1498` × `h45` linkage audit (`scripts/u1498_scan.c`, `scripts/c611_census.c`, `scripts/run_u1498_more.py`)

Twelve German pond runs, comprising all four runs absent from `c/` (`SRR12063588`, `SRR12063611`, `SRR12063615`, `SRR12063618`) plus eight ponds carrying phage 16S or `DnaK` signals (`SRR12063583`, `SRR12063608`, `SRR12063542`, `SRR12063566`, `SRR12063567`, `SRR12063576`, `SRR12063599`, `SRR12063619`), together with Luxembourg `SRR37483954` (`401.9 MB`) were streamed from Logan `u/` (`max_workers = 3` for remote batch streaming) through compiled C scanners restricting record lengths to `30 <= len <= 5000 bp` and checking both strands:

- **19-probe multi-pond unitig scanner (`scripts/u1498_scan.c`):** Checked exact forward and reverse-complement matches to all 5 `U1498` phage-linked alleles (`AAGTCG[T/A/C/G]AACAAGGTAGGG` plus 1-bp deletion `AAGTCGAACAAGGTAGGG`), immediate phage `h45` junctions (`AACAAGGTAGGGGTA`, `TAGGGGTACCGGAAG`, `GGAAGGTGCCCCTGG`, `GGAAGGTGTCCCTGG`), clade-specific `1400–1495` upstream signatures (`CCATGGAAGTTGTTA`, `CCATGGAAGTTGTCG`, `GGCGTTCACCACAGT`, `GAAGTTCACCACAGT`, `GCGCCGACCACAGTA`, `GGTGGCAGTGACTGGG`, `GTAGCGGCGACTGGGG`, `GTAGCGATGACTGGGG`), and Raritan cellular operon signatures (`TAGTGAGCGATGACTG`, and `AGCGGAAGCTGCGGCT` conditioned on `TGGGGTAAAG`). Chloroplast false positives carrying `TAGGGCTACT` were excluded during post-filtering.
- **Exhaustive `SRR12063611` census (`scripts/c611_census.c`):** Performed three non-overlapping passes on every unitig (`30 <= len <= 5000`, both strands):
  1. `PH_G1509`: `AAAGTCG` followed by `0` or `1` base (`-`, `A`, `C`, `G`, `T`) immediately followed by `AACAAGGTAGG` (phage `G1509`, catching every possible base or deletion at `U1498`).
  2. `CLADE_0..2`: `GATGACTGGGGTAAAGTCG`, `AGTGACTGGGGTAAAGTCG`, or `GGCGACTGGGGTAAAGTCG`, recording the base at `U1498` (`q[19]`) irrespective of downstream `h45` allele.
  3. `H45_0..4`: `TAGGGGTAGCG`, `TAGGGGTACCG`, `GGAAGCTGTCCCTGG`, `GGAAGGTGCCCCTGG`, or `GGAAGGTGTCCCTGG`, excluding chloroplast/non-16S artifacts matching `AAATAACTCC`.
- **De Bruijn graph lineage purity check (`SRR12063611`):** Exact 30-mer predecessor tracing in `SRR12063611.unitigs.fa.zst` verified that all `GATGACTGGGGT` (`18.0 T : 6.8 G/A = 27.4%`) and `ACAGTAGCGGCAGTGACT` (`6060194` clade: `25.0 T : 4.6 G/A = 15.5%`) branches derive strictly from *Burkholderiales* sister lineages feeding into cellular `TAGCC` with zero leak to `TAGGG`, whereas an `AGTGACTGGGGT...TAGC` unitig (`7735721`, `ka:f = 4.0 G`) derived from unrelated pond bacteria (`AAGGTAGGGCTAGTGACT...`) and was excluded from clade-pure methylation rates.
- **3′ pre-rRNA maturation cliff control (`scripts/audit_3p_trailer_cliff.py`, `data/trailer_maturation_cliff.tsv`):** To calibrate trailer abundance in Logan `u/` against a mature cellular bacterium in the exact same water samples, we profiled exact 31-mer `ka:f` across offsets `-10..+26 nt` past `ATCACCTCCTTT` of *P. hahnii* ZE-4 across all `9,482,995` unitigs of `SRR12063611` and `9,501,767` unitigs of `SRR12063583`, alongside four 25-mer probes from the 156-bp phage `16S–dnaK` intergenic spacer (`SRR33770517_860146`). *P. hahnii* dropped `17–67×` across `+8→+9 nt` (`200→11.5` in `611`; `800→12.0` in `583`; pond 583 shows a transient shared bacterial 31-mer spike to `255%` at `+3 nt`) and fell to `0.0` (`< 0.02%` of `off = 0` depth `5,500`/`4,900`, `>2,000-fold` depleted) across `+15..+24 nt`, whereas both 3′-spanning phage `TAGGG` RNAs persisted at `+24 nt` (`84.6%` [`3.3/3.9 ka:f`] in `583`; `100%` [`4.4/4.4`] of the `+24 nt`-spanning unitig, or `74.6%` [`4.4/5.9`] of all pond 611 phage `TAGGG` unitigs) with **`0` intergenic spacer reads** in both ponds.

### 3. Detection-limit calibration and NCBI QBlast audit (`check_ncbi_jobs.py`)

Internal positive controls in the same unitig graphs verified that Logan `u/` recovers minor `U1498` RT-mismatch branches (`G` and `A`) down to `ka:f = 1.5–1.9` (e.g., `SRR12063583` *Deinococcus*/chloroplast-type `TAGGGGTACTGGAAGGTGCTCCTGG` at `ka:f = 8.5 T` vs. `13.7 G + 11.0 A`; `SRR12063611` cellular `TAGCC` sisters down to `ka:f = 1.8`). Because de Bruijn unitigs exclude singleton k-mers (`abundance = 1`), we also audited our NCBI QBlast submissions (`check_ncbi_jobs.py`, polled `>10 h` post-submission):
- **`env_nt` (`JB0R5V6R016`, COMPLETED):** Returned `112` tabular hits (`results/blast_env_nt_JB0R5V6R016.tsv`; top hit `OZ377637.1` at `83.06%` identity, `0` phage/clade 16S hits).
- **SRA/WGS QBlast submissions (`JB0916BJ016`, `JB093JTY016`, `JB08386D016`, `JB09KTXZ016`, `JB092BA9016`, `JB24ZAJS016`, `JB5PDJX9014`):** All seven failed server-side because standard `Blast.cgi` PUT endpoints reject `SRP`/`SRR`/`wgs` database parameters without web SRA-BLAST/WGS routing (caught and surfaced explicitly by the repaired `check_ncbi_jobs.py`). All primary metagenomic and metatranscriptomic conclusions therefore rest on direct Logan S3 `c/`/`u/` and ENA analyses.

---

## Statistical re-analysis and two-source mixture modeling

All statistical tests and biophysical mixture models were implemented from first principles in `scripts/quant_stress_test.py` without approximation.

### 1. Exact hypergeometric Fisher tests and leave-k-out sensitivity

For a $2 \times 2$ table $\begin{pmatrix} a & b \\ c & d \end{pmatrix}$ with row sums $R_1 = a + b$, $R_2 = c + d$, column sum $C_1 = a + c$, and total $N = R_1 + R_2$, exact hypergeometric probabilities were computed via `math.comb`:

$$P(X = k) = \frac{\binom{R_1}{k}\binom{R_2}{C_1 - k}}{\binom{N}{C_1}}$$

One-sided *P*-values summed $P(X \ge a)$; two-sided *P*-values summed all $k$ with $P(X = k) \le P(X = a) \cdot (1 + 10^{-12})$ (multiplicative tolerance so extreme tails $\ll 10^{-12}$ remain exact).

| Comparison | RNA misread / total | DNA misread / total | One-sided *P* | Two-sided *P* |
|---|---:|---:|---:|---:|
| Anthropic pre-registered blind test | `8 / 33` (`24.2%`) | `0 / 14` (`0%`) | `0.0442` | `0.0843` |
| Sensitivity: drop 1 RNA misread | `7 / 32` (`21.9%`) | `0 / 14` (`0%`) | `0.0629` | `0.0833` |
| Sensitivity: drop 2 RNA misreads | `6 / 31` (`19.4%`) | `0 / 14` (`0%`) | `0.0904` | `0.1555` |
| Sensitivity: drop 3 RNA misreads | `5 / 30` (`16.7%`) | `0 / 14` (`0%`) | `0.1312` | `0.1607` |
| Anthropic pooled pond RNA vs. DNA | `32 / 107` (`29.9%`) | `0 / 486` (`0%`) | `2.12 × 10⁻²⁶` | `2.12 × 10⁻²⁶` |

### 2. Two-source cellular + phage mixture and stoichiometry models

Let $f_{\text{cell}}$ be the cellular fraction of DNA copies matching the clade 16S locus, $r_{\text{cell}} = 1$ and $r_{\text{phage}}$ be steady-state RNA copies per DNA copy normalized to *Polynucleobacter*, and $m_{\text{cell}}$ and $m_{\text{phage}}$ be the respective `U1498` RT-mismatch probabilities. Bulk matched RNA per DNA copy and bulk `U1498` RT-error fraction are:

$$R_{\text{tot}} = f_{\text{cell}} r_{\text{cell}} + (1 - f_{\text{cell}}) r_{\text{phage}}, \qquad E_{\text{tot}} = \frac{f_{\text{cell}} r_{\text{cell}} m_{\text{cell}} + (1 - f_{\text{cell}}) r_{\text{phage}} m_{\text{phage}}}{R_{\text{tot}}}$$

Evaluating $f_{\text{cell}} = 0.0025$ (`0.25%` cellular DNA), $r_{\text{phage}} = 0.0025$, $m_{\text{cell}} = 0.60$, and $m_{\text{phage}} = 0$ (zero phage 30S assembly) yields $R_{\text{tot}} = 0.005$ (`1/200×`) and $E_{\text{tot}} = 0.300$ (`30.0%`), matching both of Anthropic's bulk observables without phage ribosome assembly. As an explicit steel-man check, we also computed bulk RNA/DNA under active phage transcription (`100–2,000` phage 16S RNAs per infected cell diluted across `10–200` free virions per infected cell, spanning `1/60×` to `1/5,000×`) and host free SSU r-protein pool limits (`~1–2%` of `1,000–3,000` ribosomes/cell $\approx$ `10–60` free copies of each of the 20 missing host SSU r-proteins per cell without de novo host r-protein synthesis).

---

## Figure generation

All publication figures (`figures/fig1_locus_and_h45_structure.{png,svg}`, `figures/fig2_u1498_tiebreaker.{png,svg}`, and `figures/fig3_3d_conservation_and_rbs.{png,svg}`) were rendered programmatically at `300 DPI` (raster PNG) and editable vector SVG (`svg.fonttype = none`) using `scripts/make_figures.py` and `scripts/_pub_style.py` (`uv`, `matplotlib`, `numpy`, Arial/Helvetica/DejaVu Sans typography, pure white `#FFFFFF` background, dark ink `#111827`/`#000000`, bold uppercase panel letters `A`–`D`, centered bold titles, open top/right spines, zero gridlines, frameless legends, and locked semantic palette: `#C2410C` vermilion = phage `TAGGG`, `#0F766E` teal = cellular `TAGCC`/bacterial controls, `#1D4ED8` indigo = `m³U1498` RT-mismatch signal, `#334155`/slate = `bS21` and neutral context). Every visible text element on all three figures is programmatically verified to be `>= 11.8 pt` via `verify_min_font(fig, min_pt=11.8)` and passes `pub_style_audit.py` (0 violations) with deterministic SHA-256 replay. The 3D cryo-EM interface inset in Figure 1C was ray-traced headlessly from `PDB: 7K00` using open-source PyMOL (`scripts/render_7k00_h45_bs21.py`, OSMesa, `1800 × 1450`, `ray=1`, session saved in `figures/7k00_h45_bs21.pse`). Binomial error bars in Figures 3A–B represent exact 95% Wilson score confidence intervals ($z = 1.96$).

---

## Session and computational telemetry

Because this audit was executed interactively with an agentic LLM harness (Antigravity CLI, coded session `session-main`), we extracted exact execution, token, tool-call, and data-throughput telemetry directly from the session JSONL transcript (`scripts/extract_telemetry.py`). Telemetry is reported across two nested windows: (1) the **scientific investigation** alone (user turns 1–19, from initial prompt through final synthesis before documentation), and (2) **end-to-end through drafting this Methods document** (turns 1–20, immediately prior to appending this telemetry section).

| Metric | Scientific investigation (Turns 1–19) | End-to-end through `METHODS.md` (Turns 1–20) |
|---|---|---|
| Session window (UTC / PST) | `2026-12-18 17:44:59–20:57:15 UTC` (`09:44:59–12:57:15 PST`) | `2026-12-18 17:44:59–20:59:33 UTC` (`09:44:59–12:59:33 PST`) |
| Wall-clock span | `3h 12m 16s` (`192.3 min`) | `3h 14m 34s` (`194.6 min`) |
| Active agent execution time (lower bound)* | `1h 33m 05s` (`93.1 min`) | `1h 34m 55s` (`94.9 min`) |
| Human review / inter-turn time | `1h 39m 21s` (`99.3 min`) | `1h 39m 49s` (`99.8 min`) |
| LLM inference calls (`PLANNER_RESPONSE`) | `313` (`74` `gemini-4-neon-high`, `239` `gemini-4-neon-xhigh`) | `318` (`74` `gemini-4-neon-high`, `244` `gemini-4-neon-xhigh`) |
| Context-compaction checkpoints (`CHECKPOINT`) | `1` | `1` |
| Uncached (new) input tokens (incl. checkpoint) | `2,001,186` | `2,020,319` |
| Prompt-cache read tokens (incl. checkpoint) | `75,755,510` (`97.43%` cache hit) | `78,211,991` (`97.48%` cache hit) |
| Total prompt tokens (`uncached + cache_read`) | `77,756,696` | `80,232,310` |
| Output tokens (reasoning + responses + tool args) | `446,506` | `458,324` |
| Total tool invocations | `513` | `520` |
| Tool-call breakdown | `run_command`: 274, `manage_task`: 169, `read_file`: 31, `update_steps`: 11, `search_web`: 10, `edit_file`: 10, `write_file`: 8 | `run_command`: 275, `manage_task`: 169, `read_file`: 36, `update_steps`: 11, `search_web`: 10, `edit_file`: 10, `write_file`: 9 |

*\*Measurement note: Active agent time sums per-turn intervals from each `USER_INPUT` timestamp to the latest `PLANNER_RESPONSE` or `GENERIC` tool-event timestamp within that turn (one turn overlapped a queued user prompt by 10 s, so active + review slightly exceeds wall-clock by 10 s). Because the transcript logs `PLANNER_RESPONSE` start timestamps without a separate end timestamp for text-only replies, active time is a slight lower bound omitting final-reply generation tails.*

### Effort by analytical phase (Turns 1–20)

| Phase | Turns | Active time | Planner steps | Tool calls |
|---|---:|---:|---:|---:|
| 1. Initial audit, 3D cryo-EM contact mapping & statistical modeling | 1 | `20.7 min` | 74 | 141 |
| 2. Raritan River ENA operon extraction, polishing & `core_nt` BLAST | 5 | `27.8 min` | 87 | 189 |
| 3. Workspace archiving & Texas/Elbe Logan `bS21`/promoter/RNase III recovery | 6 | `17.0 min` | 61 | 78 |
| 4. 135-run Raritan + 94-pond `c/` & 12-pond `u/` `U1498×h45` tie-breaker | 2 | `27.6 min` | 86 | 105 |
| 5. Biological interpretation Q&A & `METHODS.md` drafting | 6 | `1.9 min` | 10 | 7 |

### Post-draft independent QC and figure-revision telemetry

Following initial drafting of `METHODS.md` (Turns 1–20), two fresh-context adversarial QC subagents independently audited all primary data, scripts, statistics, prose, and figures, prompting the *P. hahnii* 3′-trailer maturation control, PyMOL 3D cryo-EM render, script portability refactor, and `>= 9 pt` figure rebuild:

| Component | Active span | Inference calls | Tool calls | Uncached input | Cache reads (hit %) | Output tokens |
|---|---:|---:|---:|---:|---:|---:|
| QC Subagent 1: Scientific & code audit (`qc-agent-1`) | `16.5 min` | `36` | `59` | `320,827` | `6,485,882` (`95.29%`) | `101,518` |
| QC Subagent 2: Visual & editorial audit (`qc-agent-2`) | `6.8 min` | `17` | `47` | `185,142` | `1,986,597` (`91.47%`) | `45,679` |
| Main session (all turns through QC & final push) | n/a* | `429` (+2 cp) | `691` | `3,325,250` | `106,380,056` (`96.97%`) | `743,710` |
| **Combined end-to-end total (main + 2 QC agents)** | n/a | **`482`** | **`797`** | **`3,831,219`** | **`114,852,535` (`96.77%`)** | **`890,907`** |

*\*Main-session wall-clock spanned `12.9 h` (`09:44–22:37 PST`) including an `~8.4 h` daytime break between initial drafting and the evening QC/figure revision pass.*

### Data throughput

- **Logan S3 `c/` contigs (`236` runs, `3.65 GB` compressed):** Lavaca River TX (`SRR29492075` `273.6 MB`, `SRR29492108` `340.1 MB`, `SRR29492104` `451.8 MB`), Elbe estuary DNA/RNA (`ERR14949450` `362.7 MB`, `ERR14949533` `304.6 MB`), German pond DNA (`SRR33770517` `238.0 MB`), Raritan River `PRJNA780327` (`135` runs, `646.5 MB`, `0` errors), German pond RNA `PRJNA640812` (`94` runs, `1,006.6 MB`, `28,291,435` contigs), and Luxembourg RNA (`SRR37483954`, `30.6 MB`).
- **Logan S3 `u/` unitigs (`13` runs):** `12` German kettle-hole ponds (`137.0–266.5 MB` compressed for logged files: `SRR12063588` `162.1 MB`, `SRR12063611` `152.8 MB`, `SRR12063615` `137.0 MB`, `SRR12063618` `145.9 MB`, `SRR12063583` `266.5 MB`, plus `7` additional pond unitig graphs streamed directly through `curl | zstd -dc | u1498_scan`) and Luxembourg RNA `SRR37483954` (`401.9 MB`).
- **Raw ENA `.fastq.gz`, PDB, and NCBI GenBank queries:** `18` `PRJNA780327` Nanopore amplicon runs plus initial `PRJNA640812`/`SRR37483954` scouts; `3` RCSB structures (`7K00`, `7O5H`, `4E8B`; `4.39 MB` compressed); `2` MAGs, `2` bacterial genomes, `5` empty-site T4-like phages, `6` freshwater Sanger clones, `5` cellular `h45`/`bS21` genomic controls, and `10` server-side NCBI `blastn` submissions (`2` completed `core_nt` queries, `1` completed `env_nt` query [`JB0R5V6R016`, `112` hits], and `7` SRA/WGS QBlast attempts that failed server-side).

---

## Code, data manifest, and reproducibility

All `5` compiled C programs (`453` LOC), `24` portable Python scripts (`23` in `scripts/` plus root `check_ncbi_jobs.py`; `3,505` LOC total, zero hardcoded personal paths), `1` self-contained interactive walkthrough (`explainer.html`), `10` archived data files (`data/`), and `1` completed BLAST result table (`results/blast_env_nt_JB0R5V6R016.tsv`) are stored under `conjecture-68-phage-16s/`. All scripts read archived inputs from `data/` automatically and resolve external reference caches (`7K00.cif.gz`, `7O5H.cif.gz`, `OZ248351.fna`, `LR796341.fna`, `CBBGJA010000009.1.fna`, fetched in ~3 s via `scripts/fetch_cache.py`) via `scripts/_paths.py` (`C68_CACHE` environment variable).

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/kscan_gz.c` | C (113) | Native-`zlib` (`gzdopen`, 1 MB buffer) 12-mer FASTQ scanner for multi-member ENA `.fastq.gz` streams |
| `scripts/fscan_fa.c` | C (87) | 24-bit direct-LUT 14-locus 12-mer FASTA scanner for streamed Logan `c/` contigs |
| `scripts/find_bs21.c` | C (108) | 6-frame translator & 45-aa sliding-window `bS21` finder against phage `LR796341.1` and *E. coli* `7K00` |
| `scripts/u1498_scan.c` | C (80) | 19-probe bidirectional Logan `u/` unitig scanner for `U1498`, `h45`, and clade upstream tracts |
| `scripts/c611_census.c` | C (65) | Exhaustive 3-pass `U1498` × `h45` census on `SRR12063611` Logan `u/` unitigs |
| `scripts/_paths.py` | Py (111) | Portable path, compiled-binary, and Python 3.10–3.14+ `.zst` stream resolver (`data/` first, then `C68_CACHE` / `cache/`) |
| `scripts/_pub_style.py` | Py (159) | Publication figure style, dark-ink palette, & `>= 11.8 pt` font validator |
| `scripts/fetch_cache.py` | Py (61) | Idempotent downloader for public RCSB/NCBI reference files (`7K00`, `7O5H`, `OZ248351`, `LR796341`, `CBBGJA010000009.1`; ~6.8 MB) |
| `scripts/audit_16s.py` | Py (168) | MAG chimera breakpoint, GC profile, and flanking ORF audit (`CBBGJA`, `CBBVLC`, `OZ248351.1`) |
| `scripts/align_clade.py` | Py (154) | Banded semi-global NW aligner (`band = 90`, `+2/-1/-2`) into 1-based *E. coli* `rrsA` frame |
| `scripts/check_lethal_16s.py` | Py (60) | Audit of 49 classic dominant-lethal / universal bacterial 16S positions |
| `scripts/audit_bs21_rbs.py` | Py (138) | `7K00` base/backbone contact check and genome-wide Shine–Dalgarno RBS audit (`LR796341.1` vs. `OZ248351.1`) |
| `scripts/audit_its_and_virion_rbs.py` | Py (72) | Operon ITS length (`252–263 bp`), tRNA-Ile check, and virion/structural module RBS listing |
| `scripts/map_3d_ribosome.py` | Py (203) | `7K00` mmCIF spatial-hash (`5.0 Å` grid) 3D contact mapper across all 20 SSU r-proteins + 23S |
| `scripts/map_ksga_7o5h.py` | Py (84) | `7O5H` 30S–KsgA heavy-atom contact mapper (`<= 4.5 Å`, backbone vs. nucleobase) |
| `scripts/check_base_contacts_clean.py` | Py (96) | Initial nucleobase-contact prototype (preserved for audit trail; superseded by `stress_test_h45_part2.py`) |
| `scripts/stress_test_h45_part2.py` | Py (201) | Corrected `7K00` disjoint Fisher audit, `HETATM` sensitivity check, bridges, and cellular `bS21` controls |
| `scripts/pull_operons_zlib.py` | Py (64) | Parallel 3-stream ENA `.fastq.gz` dispatcher piping into `kscan_gz` for `PRJNA780327` |
| `scripts/stream_resume.py` | Py (53) | Resumable ENA FASTQ streaming helper |
| `scripts/polish_operon_consensus.py` | Py (86) | 11-mer operon specificity scoring (`ph11 - oz11 >= 50`) and majority-vote 16S consensus polishing |
| `scripts/walk_logan.py` | Py (64) | Depth-limited BFS traversal of Logan `L:` de Bruijn graph links for 5′/3′ flanking recovery |
| `scripts/scan_raritan_logan.py` | Py (75) | Complete 135-run `PRJNA780327` Logan `c/` screen for `TAGGG` vs. generic `TAGCC` `h45` alleles |
| `scripts/run_u1498_more.py` | Py (36) | Batch `max_workers = 3` Logan `u/` unitig dispatcher piping into `u1498_scan` |
| `scripts/audit_3p_trailer_cliff.py` | Py (195) | Empirical 3′-trailer maturation cliff control (`P. hahnii` vs. phage `+24 nt` & spacer check) |
| `scripts/quant_stress_test.py` | Py (81) | Exact hypergeometric Fisher tests, leave-k-out sensitivity, and two-source mixture/stoichiometry models |
| `scripts/render_7k00_h45_bs21.py` | Py (195) | Headless PyMOL OSMesa ray-tracer for `PDB: 7K00` `h45`–`bS21` 3D cryo-EM inset + `.pse` session |
| `scripts/make_figures.py` | Py (796) | Generates verified `>= 11.8 pt` publication-grade Figures 1–3 (`PNG` 300 DPI + `SVG`) using `scripts/_pub_style.py` |
| `scripts/extract_telemetry.py` | Py (208) | Reproducible extraction of session time, token/cache counts, tool calls, and LOC inventory |
| `check_ncbi_jobs.py` | Py (145) | Status & error auditor for all 8 NCBI QBlast RIDs (archives `results/blast_env_nt_JB0R5V6R016.tsv`) |
| `explainer.html` | HTML/JS | Self-contained interactive editorial supplement with figures and lightbox |

```bash
# 0. Populate local public reference cache (~6.8 MB from RCSB PDB + NCBI GenBank)
python3 conjecture-68-phage-16s/scripts/fetch_cache.py

# 1. Re-run exact Fisher tests, 3D contact audit, and RBS / alignment analyses
python3 conjecture-68-phage-16s/scripts/quant_stress_test.py
python3 conjecture-68-phage-16s/scripts/stress_test_h45_part2.py
python3 conjecture-68-phage-16s/scripts/audit_bs21_rbs.py

# 2. Re-run 3'-trailer maturation cliff control (streams Logan S3 if cache absent)
python3 conjecture-68-phage-16s/scripts/audit_3p_trailer_cliff.py

# 3. Compile native-zlib FASTQ scanner and Logan C contig/unitig scanners
clang -O3 conjecture-68-phage-16s/scripts/kscan_gz.c -lz -o kscan_gz
clang -O3 conjecture-68-phage-16s/scripts/fscan_fa.c -o fscan_fa
clang -O3 conjecture-68-phage-16s/scripts/find_bs21.c -o find_bs21
clang -O3 conjecture-68-phage-16s/scripts/u1498_scan.c -o u1498_scan
clang -O3 conjecture-68-phage-16s/scripts/c611_census.c -o c611_census

# 4. Render 3D 7K00 cryo-EM inset and Figures 1–3 (>= 11.8 pt verified; PEP 723 uv scripts)
uv run conjecture-68-phage-16s/scripts/render_7k00_h45_bs21.py
uv run --with matplotlib --with numpy --with scipy --with pillow python3 conjecture-68-phage-16s/scripts/make_figures.py

# 5. Recompute session telemetry (pass local JSONL transcript path)
python3 conjecture-68-phage-16s/scripts/extract_telemetry.py /path/to/transcript_full.jsonl
```

# food-dbs

Reference database pipeline for dietary metabarcoding using the trnL (plant) and 12SV5 (vertebrate) markers. Builds DADA2- and QIIME2-compatible reference databases by combining RefSeq sequences downloaded locally with remote GenBank queries via the NCBI API.

> **Just adding a few species to an existing reference?** Skip "Getting started" below — that's for a full cluster rebuild. See "Using Extend reference.Rmd and Coverage recheck.Rmd" instead: it runs on a laptop in minutes and needs no cluster, no SLURM, and none of the large downloads (see "Extend, or rebuild?" for the full distinction).

------------------------------------------------------------------------

## Acquiring FoodSeq reference databases

This repository holds the latest FoodSeq reference databases, for use with the Edible Atlas FoodSeq Handbook. Download the FASTA files from [`data/outputs/dada2-compatible/`](data/outputs/dada2-compatible/) or [`data/outputs/qiime2-compatible/`](data/outputs/qiime2-compatible/). File names carry the release version (`_v2026.12`), matching the Zenodo version numbering; earlier releases are in each folder's `archive/`. Deposited releases are also on Zenodo, where <https://doi.org/10.5281/zenodo.22756736> always resolves to the latest one.

------------------------------------------------------------------------

## Repository structure

```         
food-dbs/
├── foodseq_reference_pipeline.Rmd  # Main pipeline (start here)
├── food-dbs.Rproj                  # RStudio project file
├── CHANGELOG.md                    # What changed in each release, and why
│
├── code/
│   ├── functions/                  # Functions sourced by the pipeline
│   │   ├── find_primer_pair.R      # In silico PCR trimming
│   │   ├── query_ncbi.R            # Batch NCBI nucleotide queries
│   │   ├── query_ncbi_accession.R  # Resolve accessions to taxon IDs
│   │   └── fetch_lineage_ncbi.R    # SQL-free taxid -> lineage lookup (used by Extend reference.Rmd)
│   ├── Descriptive-statistics.Rmd  # Summary statistics for built databases
│   ├── Extend reference.Rmd        # Add species to an existing reference without a rebuild - see "Extend, or rebuild?" below
│   ├── Parse ecoPCR.Rmd            # Parse ecoPCR output
│   ├── SQL to reference.Rmd        # Alternative taxonomy approach
│   ├── Taxa names.Rmd              # Taxon name handling
│   └── tree-building.Rmd           # Phylogenetic tree construction
│
├── data/
│   ├── inputs/
│   │   ├── human-foods.csv         # Curated list of food plant and animal species (`build_name` column maps NCBI synonyms)
│   │   ├── Manual renaming.csv     # Manual additions (merged in at step 1) and omissions (step 6) for trnL; the Brassica variety renamings are hard-coded in the pipeline, not read from here
│   │   ├── reference-additions.csv # Species list consumed by Extend reference.Rmd (blank template)
│   │   ├── reference-additions-*.csv # The lists used for past Extend runs, kept as a record of what was added and why
│   │   ├── omit-accessions.csv     # Records known to be mislabelled, dropped by the pipeline, Extend and the QC gate (what each sequence actually is, and the evidence)
│   │   └── known-absent-species.csv # Food-list species deliberately absent from a build, with the reason (read by the QC coverage ratchet)
│   └── outputs/
│       ├── dada2-compatible/       # Reference FASTAs for use with DADA2
│       │   ├── trnL/               # trnL database, current release (_v2026.12)
│       │   ├── 12Sv5/              # 12SV5 database, current release (_v2026.12)
│       │   ├── trnLCD/             # trnL c/d database, current release (_v2026.12)
│       │   ├── miscellaneous/      # Other marker databases
│       │   └── archive/            # Superseded releases (nov2026 = Zenodo v2026.11, oct2026 = Zenodo v2026.10, aug2026 = Zenodo v2026.08, may2026, 2022) and recovery snapshots
│       ├── qiime2-compatible/      # Reference FASTAs and TSVs for use with QIIME2
│       │   ├── trnL/               # _v2026.12
│       │   ├── 12Sv5/
│       │   ├── trnLCD/
│       │   └── archive/            # superseded releases, as above
│       ├── common-names/           # trnL and 12S ASV common names CSVs, rebuilt for v2026.12 by code/Common names.R (see its README)
│       ├── indistinguishable-groups/ # Species that share an amplicon, and the lookup for agglomerating 12S results (see its README)
│       ├── plants_missing_trnL.csv    # Food plants without trnL coverage (current run)
│       └── animals_missing_12SV5.csv  # Food animals without 12SV5 coverage (current run)
│
└── archive/                        # Superseded pipeline files (kept for reference)
    ├── code/
    │   ├── trnL-reference.Rmd
    │   ├── 12SV5-reference.Rmd
    │   └── functions/
└── ...
```

------------------------------------------------------------------------

## How the pipeline works

The pipeline builds two reference databases in parallel, following the same steps for each:

### Data sources

Sequences are drawn from two sources and merged, which apply the food species list at different points:

-   **RefSeq** (local): Full plastid (trnL) or mitochondrial (12SV5) genomes downloaded from the NCBI FTP server, filtered to one sequence per species, then in silico amplified using the target primer pair for *all* RefSeq species — the result is subset down to the food species list only after amplification.
-   **GenBank** (remote): Sequences queried directly from NCBI's nucleotide database using `query_ncbi()`, which searches only for the target marker across species already in the food species list — the query itself is scoped to `human-foods.csv`, so there's no separate post-hoc filter step on this side.

See "Pipeline flowchart" below for how this looks as a diagram.

### Species lists

-   **trnL**: All species in `human-foods.csv` where `category == "plant"`
-   **12SV5**: All species in `human-foods.csv` where `category == "animal"`

### Taxonomy

Accession numbers are mapped to full taxonomic lineages using a local `taxonomizr` SQL database (a mirror of NCBI taxonomy). Any accessions added to NCBI after the SQL database was built are resolved automatically using `query_ncbi_accession()`.

### Processing steps

For each marker, the pipeline:

1.  Downloads RefSeq genomes and queries GenBank (via SLURM jobs) — the GenBank query is already scoped to the food species list; RefSeq is not yet
2.  Applies in silico PCR with `find_primer_pair()` to extract the target amplicon
3.  Subsets the RefSeq amplicons down to the food species list (GenBank needs no equivalent step — see "Data sources" above)
4.  Removes unverified sequences and sequences with degenerate nucleotides
5.  Looks up full taxonomy for all accessions
6.  Applies manual curation (trnL only): omits the records listed as `omit` in `Manual renaming.csv` and the mislabelled accessions listed in `omit-accessions.csv`, and applies a few hard-coded *Brassica oleracea* variety renamings. The file's `add` rows, mostly whole-genome records that the 50 kb query cap cannot reach, are merged in earlier, alongside the GenBank sequences
7.  Standardises sequence orientation
8.  Deduplicates (identical sequences from the same taxon collapsed to one, with RefSeq accessions preferred)
9.  Saves DADA2- and QIIME2-compatible output files

### Primers

| Marker | Forward | Reverse |
|----|----|----|
| trnL (plant) | `GGGCAATCCTGAGCCAA` (trnLg) | `CCATTGAGTCTCTGCACCTATC` (trnLh) |
| 12SV5 (vertebrate) | `TAGAACAGGCTCCTCTAG` (V5F) | `TTAGATACCCCACTATGC` (V5R) |

### Pipeline flowchart

The same diagram as `pipeline-flowchart.html` (open that file directly for the interactive version, plus a table of everything that differs between the trnL and 12SV5 runs — species list, primers, phylum allowlist, output filenames):

``` mermaid
flowchart TD

    CTL["controls.csv"]
    SETUP["SLURM setup jobs"]
    REFSEQ_DL["RefSeq plastid + RefSeq mitochondrial"]
    SQL[("accessionTaxa.sql")]
    NCBI_FB["query_ncbi_accession<br/>accessions newer than the SQL build"]

    SETUP -->|download| REFSEQ_DL
    SETUP -->|prepareDatabase| SQL

    REFSEQ_DL -->|filter one per species · trnL, 12SV5| GENOME_SP["② RefSeq genomes<br/>one per species, accession kept"]

    GENOME_SP -->|find_primer_pair, all RefSeq species| REFSEQ["③ RefSeq amplicons"]
    NCBI_SPECIES["① plants or animals from human-foods.csv"] -->|query_ncbi + find_primer_pair| NCBI["④ GenBank sequences"]

    REFSEQ -->|"① Use plants or animals from human-foods.csv to filter amplicons"| REFSEQ_FOOD["RefSeq food amplicons"]

    REFSEQ_FOOD --> COMB["⑤ combined sequences"]
    NCBI -->|combine · trnL also merges manual additions| COMB
    COMB -->|accessionToTaxa| TAX["⑥ + taxonomy"]
    SQL --> TAX
    NCBI_FB -.->|fallback for missing IDs| TAX
    TAX -->|A6b/B6b · phylum allowlist| CLEAN["⑦ on-target only"]

    CLEAN -->|⑧ QC · ⑨ orientation · ⑩ dedup · add controls| OUT["⑩ reference database"]
    CLEAN -.->|trnL only| CUR["⑦b manual curation<br/>omissions from Manual renaming.csv<br/>and omit-accessions.csv<br/>+ hard-coded variety renamings"]
    CUR -.->|⑧ QC · ⑨ orientation · ⑩ dedup · add controls| OUT
    CTL -.->|add controls, oriented like the reference| OUT

    QC{"qc_reference_build.R<br/>controls · rank completeness · clade consistency<br/>accession integrity · orientation (primers, and strand by sequence content)<br/>count tolerance<br/>cross-family identity · coverage ratchet vs the 2025 reference<br/>(known-absent-species.csv · build_name)"}
    OUT --> QC
    QC -->|pass| SHIP["release<br/>files named _vYYYY.MM · previous release moved to archive/"]
    QC -->|fail, exit 1| BLOCK["do not ship"]

    NCBI_SPECIES -.->|trnL only · same species list and NCBI pull| CD["Part A-CD · trnL c/d<br/>alignment-augmented extraction:<br/>plastome introns · GenBank primers · GenBank alignment rescue"]
    GENOME_SP -.->|trnL only · plastome introns are the alignment panel| CD
    CD -.->|⑧ QC · ⑩ dedup · add controls| OUTCD["trnLCD reference database"]
    OUTCD -.-> QC

    SHIP -.->|after a release: species still missing| RECHECK["Coverage recheck.Rmd<br/>which missing species now have data at NCBI?"]
    RECHECK -.-> EXT["Extend reference.Rmd · laptop, no cluster<br/>SOURCE marker: NCBI records under 50 kb<br/>SOURCE plastome (trnL): complete chloroplast genomes<br/>forward-orients amplicons · rejects out-of-range lengths"]
    EXT -.->|new suffixed pair · gate again| QC

    style CUR fill:#F5EEDC,stroke:#C9A96E,color:#5F4A1E
    style QC fill:#C8E0C9,stroke:#2C5F2D,color:#1E3A1F
    style BLOCK fill:#F2DCD6,stroke:#BC5138,color:#5F1E1E
    style SHIP fill:#CDE3CE,stroke:#2C5F2D,color:#1E5F1E
    style CD fill:#E6EDF7,stroke:#7A93BC,color:#1E2F4F
    style OUTCD fill:#E6EDF7,stroke:#7A93BC,color:#1E2F4F
    style RECHECK fill:#EEE8F5,stroke:#9A82B8,color:#3A2A55
    style EXT fill:#EEE8F5,stroke:#9A82B8,color:#3A2A55
```

------------------------------------------------------------------------

## How to run this pipeline

There are two ways to run the FoodSeq reference sequence database creation yourself: you can either re-create the full database from scratch, or you can add reference sequences to an existing version of the database.

### Extend, or rebuild?

#### Extend (`code/Extend reference.Rmd`)

Adds a handful of newly-available species to an **existing** reference without touching any record already in it. It runs on a laptop in minutes: it queries NCBI directly for both sequences (`query_ncbi()`) and taxonomy (`fetch_lineage_ncbi()`, an e-utils-based lookup), so it doesn't need the cluster or the \~70 GB `accessionTaxa.sql` database the full pipeline depends on.

**Use it when:**

-   New species have shown up at NCBI since the last build for names already in `human-foods.csv`, or you're closing gaps identified by a coverage re-check (`data/outputs/coverage-recheck/CANDIDATES_*.csv` are already in the expected input format — a CSV with a `scientific_name` column)
-   You're adding species that were never on the target list at all (point `ADDITIONS` at any CSV with a `scientific_name` column, e.g. `data/inputs/reference-additions.csv`)
-   The only thing needed is new sequence — nothing about the existing records needs to change

**It can't help with anything that has to change an existing record**, because it only appends:

-   A taxonomy or curation fix, a mislabeled or renamed record
-   A change to the off-target filter, the dedup logic, or any other pipeline step
-   trnLCD — its extraction is alignment-based against a panel of plastome introns, not a single per-species NCBI query, so extending it needs a rebuild
-   A species whose only NCBI record is a complete genome — by default Extend applies the same 50 kb length cap as the full pipeline (`query_ncbi()`), so a complete plastid genome comes back empty even though sequence technically exists. For plants this is solved by setting `SOURCE <- "plastome"` (trnL only): it searches complete chloroplast genomes by organism and title, fetches them one at a time, and cuts the amplicon out by primer matching, with the same QC as the default path. Complete vertebrate mitogenomes (~16 kb) are already under the cap, so 12SV5 needs no equivalent

Extend never overwrites the reference it's extending — it always writes a new, separately-suffixed pair of files (e.g. `_v2026.12` → `_v2026.12_ext`), so a bad run is easy to discard and re-run. Like the full pipeline, it stores every amplicon forward-primer-first and rejects amplicons far outside the reference's length range; the QC gate fails on any record that starts with the reverse primer. Before shipping the result, run the QC gate against it with the marker as a 4th argument, e.g.:

``` bash
Rscript code/qc_reference_build.R . _v2026.12_ext _v2026.12 trnL
```

The 4th argument restricts the gate to the marker you actually extended — without it, the gate checks every marker under the new suffix and hard-fails on the ones you didn't touch, which reads as a failure even on a clean run.

#### Rebuild (`foodseq_reference_pipeline.Rmd`)

Needed for anything Extend can't do (above), and for periodic full refreshes that pick up whatever new sequence data has accumulated at NCBI more broadly since the last build. Requires the cluster setup described under **Getting started** below.

------------------------------------------------------------------------

### Getting started

#### Prerequisites

**R packages:**

``` r
# Bioconductor
BiocManager::install(c("Biostrings", "ShortRead"))

# CRAN
install.packages(c("taxonomizr", "tidyverse", "rentrez", "remotes"))

# GitHub
remotes::install_github("ammararuby/MButils")
```

**NCBI API key** (recommended): Create an NCBI account, go to Account Settings → API Key Management, and copy your key. In R, run:

``` r
rentrez::set_entrez_key("your_key_here")
```

This increases the NCBI query rate limit from 3 to 10 requests per second. NCBI also recommends running large queries on weekends or between 9 PM and 5 AM EST on weekdays.

#### Large file setup (cluster recommended)

Two large files must be obtained before running the pipeline. These are best downloaded on an HPC cluster due to their size and download time:

| File | Size | How to obtain |
|----|----|----|
| RefSeq plastid FASTA | \~15–20 GB uncompressed | NCBI FTP: `ftp://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/` |
| RefSeq mitochondrial FASTA | \~5–10 GB uncompressed | NCBI FTP: `ftp://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/` |
| `accessionTaxa.sql` | \~70 GB | Built with `taxonomizr::prepareDatabase()` |

SLURM job scripts for all three are generated and submitted automatically by the pipeline (sections 2a–2c of the Rmd).

#### Running the pipeline

1.  Clone this repository:

    ``` bash
    git clone https://github.com/LAD-LAB/food-dbs.git
    ```

2.  Open `foodseq_reference_pipeline.Rmd` in RStudio (or via RStudio Server on Open OnDemand)

3.  Update the paths in the **Configuration** chunk (section 0) to match your environment:

    ``` r
    SCRATCH  <- "/scratch/your_username"
    REPO_DIR <- "/path/to/food-dbs"
    SQL_PATH <- "/path/to/accessionTaxa.sql"
    QC_PREVIOUS_SUFFIX <- "_Nov2026"  # last archived build, for the QC gate
    ```

4.  Run the **Install packages** chunk (section 1) once on first use

5.  Submit the three SLURM jobs (sections 2a–2c) and monitor their progress (section 3)

6.  Once jobs are complete, run **Part A** (trnL) and/or **Part B** (12SV5) sequentially

7.  The notebook's final section, **Verify before shipping**, runs the QC gate automatically and prints the result — 0 FAIL means the build is safe to archive. If `QC_PREVIOUS_SUFFIX` was left at its default (`"-"`), this step fails loudly rather than comparing against the wrong build; set it and re-run just that chunk.

8.  The common-name files (`data/outputs/common-names/`) are rebuilt automatically: the notebook runs `code/Common names.R` just before the QC gate (set `UPDATE_COMMON_NAMES <- FALSE` in Configuration to skip it), and `Extend reference.Rmd` does the same for the marker it extended. The script carries the hand-curated `common_name` column forward from the files already there, and names each row of several species that has no curated name from the members' common names. A row that still has no name gets its scientific name as a placeholder, so it stays in plots (`name_source` marks which is which: `curated`, `sourced from GBIF`, `generated from members`, `scientific name placeholder`), so commit the new files only after reviewing the lists it writes to `data/outputs/common-names/review/`. QC check 12 fails if the files do not cover every amplicon in the reference. To run it by hand: `Rscript "code/Common names.R" . _v2026.12` (see `data/outputs/common-names/README.md`).

9.  To package a release for Zenodo, run `Rscript "code/Build zenodo package.R" . 2026.12 "../zenodo-upload-v2026.12" --commit=<hash>` after the branch is merged (leave `--commit` off for a draft). The package holds the DADA2 and QIIME 2 files for the three markers, three input files, the two common-name files and the indistinguishable-groups tables, the README written in `zenodo/README_v2026.12.md`, and checksums. The review lists, coverage lists and code stay in the repository.

Output files are written to `data/outputs/dada2-compatible/` and `data/outputs/qiime2-compatible/` as date-less files (`trnLGH.fasta`, not `trnLGH_v2026.12.fasta`) — once the QC gate passes, archive them under a new suffix before the next rebuild overwrites them in place.

------------------------------------------------------------------------

### Using Extend reference.Rmd and Coverage recheck.Rmd

Together these grow an existing reference from a laptop, without the cluster setup above — see "Extend, or rebuild?" for when this is (and isn't) the right tool. The usual order is: find candidates, pull sequence, verify, promote.

#### 1. Find candidates — `code/Coverage recheck.Rmd`

Open in RStudio and run top to bottom. Configuration options:

-   `RUN_PHASE1` (default `TRUE`): re-checks species already on `human-foods.csv` but missing from the current build against NCBI, resolving each name to its current NCBI-accepted synonym first so a renamed species isn't misreported as missing. Writes `data/outputs/coverage-recheck/CANDIDATES_plants_trnL<suffix>.csv` and `CANDIDATES_animals_12SV5<suffix>.csv`. This is the routine thing to run before an Extend session.
-   `RUN_PHASE2` (default `TRUE`, set `FALSE` to skip): audits a curated list of \~199 globally significant foods against `human-foods.csv` for species missing from the target list entirely, not just missing sequence. An occasional audit rather than something to re-run every time.
-   `REF_SUFFIX` / `OUT_SUFFIX`: which built reference to check "missing" against, and what to suffix the output CSVs with.

Queries are checkpointed to `data/outputs/coverage-recheck/raw/`, so a killed or resumed run doesn't re-query species already recorded — Part 1 alone is a multi-hour job against \~1,500 species without an NCBI API key. A hit means NCBI has *some* record for that species, not a confirmed amplicon — `Extend reference.Rmd` is the real test.

#### 2. Pull sequence — `code/Extend reference.Rmd`

Point `ADDITIONS` at a `CANDIDATES_*.csv` from step 1 (or any CSV with a `scientific_name` column — `data/inputs/reference-additions.csv` is a blank template for ad hoc additions):

``` r
MARKER     <- "trnL"        # or "12SV5" - run once per marker
ADDITIONS  <- here('data', 'outputs', 'coverage-recheck',
                    'CANDIDATES_plants_trnL_Aug2026.csv')
SOURCE     <- "marker"      # or "plastome" (trnL only): complete chloroplast genomes
IN_SUFFIX  <- "_v2026.12"   # the reference you're extending
OUT_SUFFIX <- "_v2026.12_ext" # what to write - never overwrites IN_SUFFIX
```

Run top to bottom. Species already in the reference are skipped automatically; species with no primer-spanning record are reported at the end rather than silently dropped.

#### 3. Verify before shipping

``` bash
Rscript code/qc_reference_build.R . _v2026.12_ext _v2026.12 trnL
```

The same gate the full pipeline uses. The 4th argument restricts it to the marker you extended — without it, the gate checks every marker under the new suffix and hard-fails on the ones you didn't touch. A clean run should show the record count rise by exactly what was added and every other check still pass.

#### 4. Promote the result

If the QC gate passes, rename the `OUT_SUFFIX` files to whatever the new canonical suffix is (e.g. `_v2026.12_ext` → `_v2026.13`) so they become what the rest of the repo — and the next `Extend` or `Coverage recheck` run — treats as current.

------------------------------------------------------------------------

## Database coverage

### Food species list

The pipeline targets all species in `human-foods.csv`, a curated list of 3,806 food species assembled from 32+ literature and database sources (29 species were added in a July 2026 coverage re-check; see "Coverage over time" below for how that affects comparisons across builds).

| Category                             | Species   |
|--------------------------------------|-----------|
| Plants (species-level)               | 1,573     |
| Plants (genus/family-level entries)  | 7         |
| Animals (species-level)              | 2,121     |
| Animals (genus/family-level entries) | 70        |
| Fungi                                | 33        |
| Bacteria                             | 2         |
| **Total**                            | **3,806** |

**Synonyms (`build_name`).** NCBI sometimes files a species' sequences under a different name from the one on the food list: a rename (*Pisum sativum* is now *Lathyrus oleraceus*), a spelling variant (*Ctenopharyngodon idellus* / *idella*), or an infraspecific name whose species is in the reference (*Brassica oleracea* var. *italica*). The `build_name` column of `human-foods.csv` records the name the reference actually uses for such entries — 241 of them (171 plants, 70 animals). `scientific_name` is never changed, so the food list and its denominators are unaffected. A species counts as covered if either its `scientific_name` or its `build_name` is a species in the reference, and the QC gate applies the same rule. The mappings come from audits in October 2026 and a name check in December 2026: the taxon NCBI assigns to the records it returns for each name, and a lookup of every uncovered name in NCBI Taxonomy (per-name results in `data/outputs/coverage-recheck/SYNONYM_pass_Oct2026.csv`). Hybrids are not mapped to a single parent. To add a mapping, put the reference's name in `build_name` (separate several with a comma); the QC gate warns if a `build_name` is no longer in the build.

### Coverage over time

**trnL (plants)**

| Version  | Sequences | Unique taxa | Food plants covered (exact name) | Coverage | Incl. synonyms  | Coverage |
|----------|-----------|-------------|----------------------------------|----------|-----------------|----------|
| Oct 2022 | 1,402     | 807         | 716 / 1,570                      | 46%      | —               | —        |
| 2025     | 1,991     | 1,169       | 1,060 / 1,570                    | 68%      | —               | —        |
| May 2026 | 1,991     | 1,169       | 1,060 / 1,570                    | 68%      | —               | —        |
| Aug 2026 (Zenodo v2026.08) | 2,027 | 1,196 | 1,078 / 1,573             | 69%      | 1,225 / 1,573   | 78%      |
| v2026.10 | 2,116     | 1,272       | 1,137 / 1,573                    | 72%      | 1,302 / 1,573   | 83%      |
| v2026.11 | 2,109     | 1,271       | 1,136 / 1,573                    | 72%      | 1,301 / 1,573   | 83%      |
| v2026.12 | 2,107     | 1,271       | 1,136 / 1,573                    | 72%      | 1,307 / 1,573   | 83%      |

**12SV5 (vertebrates)**

| Version  | Sequences | Unique taxa | Food animals covered (exact name) | Coverage | Incl. synonyms  | Coverage |
|----------|-----------|-------------|-----------------------------------|----------|-----------------|----------|
| Oct 2022 | 57        | —           | —                                 | —        | —               | —        |
| 2025     | 2,991     | 2,112       | 1,099 / 2,095                     | 52%      | —               | —        |
| May 2026 | 3,390     | 2,337       | 1,168 / 2,095                     | 56%      | —               | —        |
| Aug 2026 (Zenodo v2026.08) | 2,384 | 1,720 | 982 / 2,121             | 46%      | 1,042 / 2,121   | 49%      |
| v2026.10 | 2,684     | 1,984       | 1,238 / 2,121                     | 58%      | 1,307 / 2,121   | 62%      |
| v2026.11 | 2,684     | 1,984       | 1,238 / 2,121                     | 58%      | 1,307 / 2,121   | 62%      |
| v2026.12 | 2,696     | 1,984       | 1,237 / 2,121                     | 58%      | 1,307 / 2,121   | 62%      |

**Reading these tables**

- "Exact name" counts a food-list species only when the reference has a species of that exact name, so those columns compare across all rows. "Incl. synonyms" also counts species the reference holds under their `build_name` (see "Synonyms" above); earlier builds were not recomputed that way.
- Denominators count species-level entries only.
- The food list grew between May and August 2026, so fractions before and after are not directly comparable. Against today's list, May 2026 covers 67% of plants and 42% of animals by exact name.
- The Oct 2022 12SV5 database was a small subset of the Schneider et al. database.

What changed in each release, and why, is in [CHANGELOG.md](CHANGELOG.md).

### Remaining gaps (v2026.12)

Most of the gap is species with little or no public sequence for the marker. Each missing species was checked against NCBI in October 2026 with the build's own rules (`data/outputs/coverage-recheck/GAP_check_Oct2026.csv`, one row per species), and the unrecognised names were reviewed again in December. Counts for species whose name was resolved are reported against the corrected name.

| Why the species is not in the reference | Plants (trnL) | Animals (12SV5) |
|---|---|---|
| Name not recognised by NCBI Taxonomy (obsolete name, unrecognised variety, or a valid name NCBI has no sequence for; 52 of the animals are invertebrates) | 9 | 75 |
| No record for the marker at NCBI under 50 kb (plants: and no complete chloroplast genome either) | 177 | 343 |
| Records exist, but none carries both primer sites (plants: includes 6 algae whose plastome lacks the trnL g/h sites) | 55 | 366 |
| Primer pair present only on UNVERIFIED records, or only on sequences with ambiguity codes | 15 | 2 |
| Non-vertebrate whose amplicon the Chordata filter excludes (crustaceans, a jellyfish) | — | 11 |
| Hybrid, not mapped to a single parent | — | 3 |
| Name resolved to an NCBI taxon, but no usable amplicon there | 8 | 13 |
| Only record is a known mislabel, omitted (*Peperomia pellucida* in v2026.11; *Chitala chitala* in v2026.12) | 1 | 1 |
| Valid amplicon at NCBI, not yet added to the reference (*Omphalea diandra*) | 1 | 0 |
| **Total missing** | **266** | **814** |

**Plants without trnL sequences: 266 / 1,573 (17%)** (species not in the reference under either name)

| Source                                            | Missing species |
|---------------------------------------------------|-----------------|
| Lim, *Edible Medicinal and Non-Medicinal Plants*  | 95              |
| Milla 2020 Crop Origins                           | 92              |
| BP (contributor)                                  | 21              |
| Newton, *The Oldest Foods on Earth*               | 16              |
| Peters, *Edible Wild Plants of Subsaharan Africa* | 10              |
| JL (contributor)                                  | 9               |
| van Wyk, *Food Plants of the World*               | 5               |
| Other sources                                     | 18              |

**Animals without 12SV5 sequences: 814 / 2,121 (38%)** (species not in the reference under either name)

| Source                                   | Missing species |
|------------------------------------------|-----------------|
| FDA The Seafood List                     | 655             |
| SJ (contributor)                         | 50              |
| Halloran et al., *Edible Insects* †      | 42              |
| FAO Cultured Aquatic Species Fact Sheets | 20              |
| BP (contributor)                         | 20              |
| Newton, *The Oldest Foods on Earth*      | 9               |
| JL (contributor)                         | 8               |
| Other sources                            | 10              |

† Insects are not vertebrates and are therefore not targeted by the 12SV5 marker; these gaps are expected.

Full lists are in [`data/outputs/plants_missing_trnL.csv`](data/outputs/plants_missing_trnL.csv) and [`data/outputs/animals_missing_12SV5.csv`](data/outputs/animals_missing_12SV5.csv).

### Species the amplicons cannot tell apart

Coverage is not the same as resolution. In v2026.12, 71% of the trnL g/h species, 36% of the c/d species and 23% of the 12SV5 species share an amplicon with at least one other species (identical or contained in one another, after trimming the primer sites), so a read matching one of them cannot be assigned to that species alone. `data/outputs/indistinguishable-groups/` lists the groups, a lookup for agglomerating 12S results (`code/functions/collapse_to_group_rank.R`) and a group common name for each, built from the members' common names (`code/functions/compose_group_name.R`, also used for the common-name files); see the README in that folder for the definitions and limits. It is generated by `code/Indistinguishable groups.R` and is specific to a release.

------------------------------------------------------------------------

## Citation

Cite the latest deposited version, 2026.11:

> Brown, S., Petrone, B., Subramanian, A., Aqeel, A., Jiang, S., Superdock, D., & David, L. (2026). FoodSeq Reference Database (Version 2026.11) [Dataset]. Zenodo. <https://doi.org/10.5281/zenodo.24144519>

To cite the database without a version, use the concept DOI <https://doi.org/10.5281/zenodo.22756736>, which always resolves to the latest deposit.

The files in this repository are release 2026.12, which is not yet deposited. Earlier releases, [2026.10](https://doi.org/10.5281/zenodo.23772049) and [2026.08](https://doi.org/10.5281/zenodo.22756737), contain mislabelled records that were corrected later, so please use 2026.11 or newer. See [CHANGELOG.md](CHANGELOG.md).

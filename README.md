# beetasm

Genome assembly of beet from PacBio HiFi reads (BAM or FASTQ): two phased haplotypes for a heterozygous plant, or one
assembly for an inbred, each with nine nuclear chromosomes and the chloroplast and mitochondrial genomes.

```
HiFi BAM or FASTQ ----+-> hifiasm (heterozygous: hap1, hap2, primary; inbred: primary)
                      |     -> remove organelle, contaminant and short contigs     -> BUSCO
                      |     -> scaffold on the nine EL10.2 chromosomes (RagTag) -+
                      |                                                          |
                      +-> Oatk: chloroplast (pt) and mitochondrion (mt) ---------+-> final assembly -> report
```

It runs on one machine or as linked SLURM jobs, and resumes where it stopped.

## 1. Install

Needs Linux, Python 3.9 or later, `curl`, and conda or mamba.

```bash
git clone https://github.com/liu3zhenlab/beetasm.git
cd beetasm
bash install.sh                 # or: CONDA=/path/to/conda bash install.sh
export PATH=$PWD/bin:$PATH      # add this line to ~/.bashrc, with the full path
```

This takes 15 to 40 minutes and about 4 GB of disk, and may need more memory than a login node allows. On a
cluster, submit it: `sbatch -c 4 --mem 24G -t 2:00:00 --wrap "bash install.sh"`.

It creates three environments inside the package. Your other conda environments are not touched, and
nothing needs to be activated.

| Environment | Software |
|---|---|
| `envs/asm` | hifiasm 0.25.0, minimap2, RagTag 2.1.0, Kraken2, samtools, bgzip |
| `envs/busco` | BUSCO 6.0.0, miniprot, HMMER |
| `envs/oatk` | Oatk 1.0, HMMER |

**If you move the package**, the environments stop working, because conda writes the full path into its programs.
Reinstall them; the reference data in `resources/` can stay:

```bash
rm -r envs/asm envs/busco envs/oatk
bash install.sh && bin/beetasm check
```

To use environments you already have, write a file `tools.conf` in the package directory. Several
environments can be joined with `:`.

```
asm = /path/to/envs/hifiasm:/path/to/envs/ragtag
busco = /path/to/envs/busco
oatk = /path/to/envs/oatk
```

## 2. Reference data

**Updating from 0.2.0 or earlier:** run `bash install.sh` and `beetasm setup` again. They add only what is new
(Oatk and its gene database).

```bash
beetasm setup                 # downloads what is missing; needs about 30 GB during setup, 18 GB after
beetasm check                 # confirms that every tool runs and the data are complete
```

| In `resources/` | Content | Source |
|---|---|---|
| `EL10.2/EL10.2v1.fasta` | EL10.2: chr1-chr9, scaf1-scaf9, mt and pt; used in the screen | NCBI GCF_026745355.1 |
| `EL10.2/EL10.2v1.nuclear_chr.fasta` | chr1-chr9 only; used for scaffolding | made by `setup` |
| `organelles/organelles.fasta` | 1 chloroplast (KR230391.1) and 4 mitochondria (NC_002511.2, NC_015099.1, FP885834.1, BA000024.1) | NCBI |
| `kraken2/` | PlusPFP-16 database: bacteria, archaea, viruses, human, fungi, protozoa, plants (2025-04-02) | genome-idx (AWS) |
| `oatkdb/` | organelle gene profiles of land plants (`embryophyta`, v20230921) | OatkDB (GitHub) |
| `busco_downloads/` | `eudicotyledons_odb12` | BUSCO server |

Local copies can be used instead of downloading, and `setup` can be repeated: it fetches only what is missing:

```bash
beetasm setup --ref EL10.2.fasta --organelles organelles.fasta --kraken k2_dir --oatkdb OatkDB/v20230921 \
    --busco eudicotyledons_odb12
```

To keep the data elsewhere, for example shared by a group, set `BEETASM_RESOURCES=/shared/dir` before
`setup`, `check` and `run`.

## 3. Run

**On SLURM** (each step becomes a job; the command returns at once):

```bash
beetasm run --slurm -b plant.hifi_reads.bam -p SAMPLE -o SAMPLE_phased
beetasm status -o SAMPLE_phased
```

**On one machine:**

```bash
beetasm run -b plant.hifi_reads.bam -p SAMPLE -o SAMPLE_phased -t 24
```

### Input reads

| Input | Option | Notes |
|---|---|---|
| BAM | `-b`, `--bam` | reads below `--min-rq` (0.99) are left out; the rest are written to `01_reads/` as FASTQ |
| FASTQ, plain or gzip | `-q`, `--fastq` | checked and used where it is, without making a copy; keep it until the run is finished |

```bash
beetasm run --slurm -q cell1.fastq.gz cell2.fastq -p SAMPLE -o SAMPLE_phased
```

- **A FASTQ must hold HiFi reads only** (accuracy of at least 0.99, Q20). It has no accuracy tag, so `--min-rq` does not
  apply to it. If it comes from a `ccs` run that also kept other reads, filter it first or use the BAM.
- Gzip is recognised from the content, not from the file name. Each read must have four lines.
- Several files can follow `-b` and `-q`, and both can be used in one run. Do not give the same reads twice, for example
  a BAM and the FASTQ made from it: that doubles the coverage.

**All files must come from the same genotype** (one plant or its clones):
other plants add extra haplotypes and spoil the phasing.

### Heterozygous or inbred

| `--genome-type` | Use for | hifiasm | Screened and scaffolded |
|---|---|---|---|
| `heterozygous` (default) | outcrossing plants, hybrids | `-l3` | hap1 and hap2, separately |
| `inbred` (or `homozygous`) | inbred lines, doubled haploids | `-l0` | the primary assembly |

```bash
beetasm run --slurm --genome-type inbred -b line.hifi_reads.bam -p LINE1 -o LINE1_inbred
```

If you are not sure, start with `heterozygous`. An inbred run warns when the plant looks heterozygous: a k-mer
peak at half the expected coverage, an assembly over 1.3 times `--genome-size`, or BUSCO duplication over 10%.
The type of a run cannot be changed later; use a new `-o` directory.

Useful options (`beetasm run -h` lists all):

| Option | Default | Use |
|---|---|---|
| `-g`, `--genome-type` | `heterozygous` | see above |
| `--purge-level` | 3 | hifiasm `-l` (1-3) for a heterozygous genome |
| `--min-rq` | 0.99 | minimum accuracy of reads taken from a BAM |
| `--dry-run` | | list the steps that would run |
| `--genome-size` | `700m` | haploid size, used to recognise the homozygous coverage peak |
| `--hom-cov` | detect | set the homozygous coverage yourself |
| `--similarity` | hifiasm's | hifiasm `-s`; try 0.45 if one haplotype is much larger than the other |
| `--drop-review` | off | also remove contigs called "review" |
| `--min-contig` | 10000 | keep only nuclear contigs longer than this (bp); 0 keeps all |
| `--max-removed` | `40m` | stop if the screen would remove more than this from a haplotype; short contigs do not count |
| `--oatk-cov` | automatic | Oatk coverage cutoff, see section 5 |
| `--skip-organelle` | off | leave out pt and mt |
| `--skip-busco` | off | leave out BUSCO |
| `--asm-mem`, `--asm-time` | `64G`, 1 day | hifiasm job limits; a shorter time may start sooner |
| `--mail` | | e-mail on failure and at the end |
| `--sbatch-args` | | extra options, e.g. `"--partition=x --account=y"` |

### Resume or change something

Run **the same command again** to continue after a failure. Finished steps are skipped, and hifiasm reuses
its saved read corrections.

To change a setting of a finished step, add `--redo` with the step name; later steps are repeated too:

```bash
beetasm run --slurm -b plant.hifi_reads.bam -p SAMPLE -o SAMPLE_phased --drop-review --redo screen
```

Steps: `reads assemble screen scaffold organelle merge busco report` (or one assembly, e.g. `screen.hap1`, or `screen.primary` for an inbred).

## 4. Results

| Path | Content |
|---|---|
| **`08_report/report.md`** | Start here: warnings, all statistics, a procedure paragraph with software versions, and the commands of every step (`summary.tsv` has the same numbers as a table) |
| **`06_final/X.hap1.final.fasta`** | **Final assembly**: chr1-chr9, `pt`, `mt`, then unplaced contigs; with `.agp`; the same for hap2 |
| `02_hifiasm/X.{primary,hap1,hap2}.fasta` | Contigs before screening |
| `03_screen/X.hap1.clean.fasta` | Screened contigs |
| `03_screen/X.hap1.removed.fasta` | Contigs that were removed, short ones included |
| `03_screen/X.hap1.screen.tsv` | Evidence and call for every contig |
| `04_scaffold/X.hap1.scaffold.fasta` | Nuclear scaffolds only, with `.agp` |
| `05_organelle/X.pt.fasta`, `X.mt.fasta` | Chloroplast and mitochondrial genomes; Oatk's own output is in `oatk_c*/` |
| `07_busco/` | BUSCO output for the primary, hap1 and hap2 |
| `logs/` | One log per step |

An inbred run has `primary` in place of `hap1` and `hap2` in these names.

The folders are numbered in the order of the steps: `01_reads`, `02_hifiasm`, `03_screen`, `04_scaffold`,
`05_organelle`, `06_final`, `07_busco`, `08_report`. Runs started before 0.6.0 keep their old names (`04_organelle`,
`05_final`, `05_busco`, `06_report`), also when they are resumed. Do not rename the folders of a run yourself.

When you are satisfied, `01_reads/` and `02_hifiasm/*.bin` can be deleted to save space. They are needed
only to repeat the assembly. beetasm never changes or deletes your input files.

## 5. How it decides

**Procedure and commands in the report.** Commands and versions come from the step logs, so keep `logs/`. For
runs made with version 0.1.0, whose logs have no versions, the installed versions are shown and the report says so.
To add these sections to an older run, repeat its command with `--redo report`.

**Homozygous coverage.** In very heterozygous genomes the heterozygous k-mer peak is the strongest, and
hifiasm can take it for the homozygous one, which leaves the haplotypes poorly separated. beetasm compares
the peaks with *total bases / haploid genome size*. If hifiasm's choice is more than 15% off, it runs
hifiasm again with the right `--hom-cov`, reusing the read corrections.

**Screen.** Every contig is compared with the organelle genomes, EL10.2 and the Kraken2 database.

| Call | Rule | Kept? |
|---|---|---|
| organelle | at least 80% matches an organelle genome | no |
| contaminant | at least 3% foreign k-mers, over 5 times the plant k-mers, and under 10% aligned to EL10.2 | no |
| short | not organelle or contaminant, but 10,000 bp or shorter (`--min-contig`) | no |
| review | mixed evidence, or no sign of being beet | yes, unless `--drop-review` |
| keep | everything else | yes |

The 3% default was set on one beet genome, so look at the `screen.tsv` of a new sample.
The step stops without scaffolding if it would remove over 40 Mb or any contig over 1 Mb; short contigs do not count.

**Short contigs** are removed before scaffolding, so the final assembly has none, neither in a chromosome nor
unplaced. They are in `03_screen/*.removed.fasta`. To use this on a run made with 0.3.0 or earlier, repeat its
command with `--redo screen`; to keep such a run as it was, add `--min-contig 0`.

**Scaffolding.** Only the nine nuclear chromosomes of EL10.2 are used, so no contig is placed on its unplaced
scaffolds or on its mt and pt. Contigs that match no chromosome stay as unplaced contigs.

**Organelles.** Oatk assembles pt and mt from the reads. Its coverage cutoff is 6 times the nuclear coverage; if a
genome is not one complete circle of a plausible size (pt 120-180 kb, mt 200-700 kb), 4 and 9 times are tried too.
A genome that is still incomplete is left out of the final assembly, with a warning in the report.

| Genome | Starts at | Strand |
|---|---|---|
| pt | first base of the large single-copy region, as in the reference KR230391.1 | `trnH-GUG` and `psbA` on minus, `rbcL` on plus |
| mt | first base of *cox1* | `cox1` on plus |

The pt start is the usual one for chloroplasts. Plant mitochondria have no standard start; *cox1* is a choice of
beetasm that makes samples comparable. The small single-copy region of pt can have either orientation, as both occur
in the plant.

**BUSCO.** Compare with the EL10.2 row in the report. About 11-12% of complete genes show internal stop
codons in EL10.2 too, so that alone does not indicate assembly errors.

## 6. Limits

- Heterozygous runs: phasing uses HiFi reads only. It is local: contigs can switch between parents, and hap1/hap2 are arbitrary
  labels, not parents. Chromosome-scale phasing needs Hi-C or parental reads, which this version does not use.
- Inbred runs are not phased. In regions that are still heterozygous, both alleles can appear as separate contigs.
- mt is one possible arrangement. Plant mitochondria usually hold several, joined differently at long repeats that
  HiFi reads may not span. Do not draw conclusions on mitochondrial structure from it.
- pt and mt are the same in the hap1 and hap2 files. Keep one copy if you join the two files, for example for mapping.
- Scaffolds follow the order and orientation of EL10.2, so rearrangements between contigs are hidden.
- At least 30x HiFi coverage of the haploid genome is advised.
- Defaults suit diploid *Beta vulgaris*. Wild relatives may align poorly to EL10.2.

## 7. Problems

| Message | What to do |
|---|---|
| `not ready to run` | `beetasm check` shows the missing tool or file |
| `setup is incomplete` | A server was unavailable (the BUSCO server often is). Repeat `setup`: it retries only the missing parts. Or give a local copy, e.g. `--busco` |
| `envs/... was installed in ...` | The package was moved. Delete that directory and repeat `install.sh` |
| `envs/... is incomplete` | An install was interrupted. Delete that directory and repeat `install.sh` |
| `FASTQ line N: ...` | The file is damaged, incomplete or not a four-line FASTQ. Copy or export it again |
| `the screen would remove ...` | Check `03_screen/*.screen.tsv`; if the calls are right, raise `--max-removed` and add `--redo screen` |
| `jobs from this run are still queued or running` | Wait, or cancel them with `scancel` |
| `... changed, but finished steps used the old value` | Add the `--redo` shown, or use a new `--out` |
| `no complete mt genome ...` | Look at `05_organelle/oatk_c*/`; try another `--oatk-cov` with `--redo organelle` |
| hifiasm runs out of memory | Raise `--asm-mem`; more reads need more memory |

## Please cite

hifiasm, RagTag, Oatk, HMMER, minimap2, Kraken2, BUSCO, samtools, and the EL10.2 assembly (GCF_026745355.1).

## License

MIT; see `LICENSE`.

# beetasm

Genome assembly of beet from PacBio HiFi BAM files: two phased haplotypes for a heterozygous plant, or one
assembly for an inbred.

```
HiFi BAM(s) -> FASTQ -> hifiasm (heterozygous: hap1, hap2, primary; inbred: primary)
                          -> remove organelle and contaminant contigs
                               -> scaffold each assembly separately on EL10.2 (RagTag)
                               -> BUSCO
                                    -> report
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

It creates two environments inside the package. Your other conda environments are not touched, and
nothing needs to be activated.

| Environment | Software |
|---|---|
| `envs/asm` | hifiasm 0.25.0, minimap2, RagTag 2.1.0, Kraken2, samtools, bgzip |
| `envs/busco` | BUSCO 6.0.0, miniprot, HMMER |

**If you move the package**, the environments stop working, because conda writes the full path into its programs.
Reinstall them; the reference data in `resources/` can stay:

```bash
rm -r envs/asm envs/busco
bash install.sh && bin/beetasm check
```

To use environments you already have, write a file `tools.conf` in the package directory. Several
environments can be joined with `:`.

```
asm = /path/to/envs/hifiasm:/path/to/envs/ragtag
busco = /path/to/envs/busco
```

## 2. Reference data

```bash
beetasm setup                 # downloads what is missing; needs about 30 GB during setup, 18 GB after
beetasm check                 # confirms that every tool runs and the data are complete
```

| In `resources/` | Content | Source |
|---|---|---|
| `EL10.2/EL10.2v1.fasta` | EL10.2, sequences named chr1-chr9 and scaf1-scaf11 | NCBI GCF_026745355.1 |
| `organelles/organelles.fasta` | 1 chloroplast (KR230391.1) and 4 mitochondria (NC_002511.2, NC_015099.1, FP885834.1, BA000024.1) | NCBI |
| `kraken2/` | PlusPFP-16 database: bacteria, archaea, viruses, human, fungi, protozoa, plants (2025-04-02) | genome-idx (AWS) |
| `busco_downloads/` | `eudicotyledons_odb12` | BUSCO server |

Local copies can be used instead of downloading, and `setup` can be repeated: it fetches only what is missing:

```bash
beetasm setup --ref EL10.2.fasta --organelles organelles.fasta --kraken k2_dir --busco eudicotyledons_odb12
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

Several BAM files can follow `-b`. **They must all come from the same genotype** (one plant or its clones):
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
| `--dry-run` | | list the steps that would run |
| `--genome-size` | `700m` | haploid size, used to recognise the homozygous coverage peak |
| `--hom-cov` | detect | set the homozygous coverage yourself |
| `--similarity` | hifiasm's | hifiasm `-s`; try 0.45 if one haplotype is much larger than the other |
| `--drop-review` | off | also remove contigs called "review" |
| `--max-removed` | `40m` | stop if the screen would remove more than this from a haplotype |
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

Steps: `reads assemble screen scaffold busco report` (or one assembly, e.g. `screen.hap1`, or `screen.primary` for an inbred).

## 4. Results

| Path | Content |
|---|---|
| **`06_report/report.md`** | Start here: warnings, all statistics, a procedure paragraph with software versions, and the commands of every step (`summary.tsv` has the same numbers as a table) |
| **`04_scaffold/X.hap1.scaffold.fasta`** | Scaffolded haplotype, with `.agp`; the same for hap2 |
| `03_screen/X.hap1.clean.fasta` | Screened contigs |
| `03_screen/X.hap1.removed.fasta` | Contigs that were removed |
| `03_screen/X.hap1.screen.tsv` | Evidence and call for every contig |
| `02_hifiasm/X.{primary,hap1,hap2}.fasta` | Contigs before screening |
| `05_busco/` | BUSCO output for the primary, hap1 and hap2 |
| `logs/` | One log per step |

An inbred run has `primary` in place of `hap1` and `hap2` in these names.

When you are satisfied, `01_reads/` and `02_hifiasm/*.bin` can be deleted to save space. They are needed
only to repeat the assembly.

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
| review | mixed evidence, or no sign of being beet | yes, unless `--drop-review` |
| keep | everything else | yes |

The 3% default was set on one beet genome, so look at the `screen.tsv` of a new sample.
The step stops without scaffolding if it would remove over 40 Mb or any contig over 1 Mb.

**BUSCO.** Compare with the EL10.2 row in the report. About 11-12% of complete genes show internal stop
codons in EL10.2 too, so that alone does not indicate assembly errors.

## 6. Limits

- Heterozygous runs: phasing uses HiFi reads only. It is local: contigs can switch between parents, and hap1/hap2 are arbitrary
  labels, not parents. Chromosome-scale phasing needs Hi-C or parental reads, which this version does not use.
- Inbred runs are not phased. In regions that are still heterozygous, both alleles can appear as separate contigs.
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
| `the screen would remove ...` | Check `03_screen/*.screen.tsv`; if the calls are right, raise `--max-removed` and add `--redo screen` |
| `jobs from this run are still queued or running` | Wait, or cancel them with `scancel` |
| `... changed, but finished steps used the old value` | Add the `--redo` shown, or use a new `--out` |
| hifiasm runs out of memory | Raise `--asm-mem`; more reads need more memory |

## Please cite

hifiasm, RagTag, minimap2, Kraken2, BUSCO, samtools, and the EL10.2 assembly (GCF_026745355.1).

## License

MIT; see `LICENSE`.

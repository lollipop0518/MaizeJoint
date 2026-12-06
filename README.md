# MaizeJoint

**Version 1.1.1** · Joint genotype single-sample maize gVCFs with GATK GenomicsDBImport and GenotypeGVCFs. MaizeJoint builds a sample-by-chromosome map, divides the reference into windows, and produces a raw cohort VCF, filtered GWAS and LD panels, and QC reports. The default targets are the ten nuclear maize chromosomes.

## Install

Clone the repository and build the supplied Conda environment. It includes Java 17, GATK 4.6.2.0, HTSlib, samtools, bcftools and its plugins, and the Python dependencies. The commands below assume a shell with Conda initialized. [Miniforge installers](https://github.com/conda-forge/miniforge#download)

### Ubuntu (x86-64)

In a terminal with Miniforge installed:

```bash
git clone https://github.com/lollipop0518/MaizeJoint.git
cd MaizeJoint
conda env create -f environment.yml
conda activate maizejoint
python maizejoint.py --version
```

### Windows (WSL 2, x86-64)

In an administrator PowerShell, install Ubuntu:

```powershell
wsl --install -d Ubuntu
```

Restart if prompted, open Ubuntu, install the Linux x86-64 Miniforge distribution inside WSL, and follow the Ubuntu commands above. Run the analysis from the Ubuntu shell. For large imports, put the gVCFs, reference and output on the Linux filesystem, for example under `~/maize`. A Windows folder such as `D:\maize` is accessible as `/mnt/d/maize`. WSL's memory allocation limits the available job budget. [WSL installation](https://learn.microsoft.com/windows/wsl/install) · [WSL resource settings](https://learn.microsoft.com/windows/wsl/wsl-config)

### macOS (Apple silicon)

Use Rosetta 2 and an Intel Conda environment for GATK's native libraries. With Miniforge installed, run:

```bash
softwareupdate --install-rosetta --agree-to-license
git clone https://github.com/lollipop0518/MaizeJoint.git
cd MaizeJoint
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
conda activate maizejoint
conda config --env --set subdir osx-64
python -c 'import platform; print(platform.machine())'  # x86_64
python maizejoint.py --version
```

Use the same analysis commands below in the activated environment. Check free space on the output volume before starting a large cohort. [GATK platform guidance](https://github.com/broadinstitute/gatk#requirements)

## Preview and run

Set the paths to your files. The reference version is a provenance label. MaizeJoint checks contig names and lengths against the FASTA. Use the exact assembly used to call the inputs.

```bash
args=(
  --reference-version B73v5
  --reference "$HOME/maize/reference/B73v5.fa"
  --gvcf-dir "$HOME/maize/gvcfs"
  --output-dir "$HOME/maize/results"
  --expected-samples 288
)
python maizejoint.py "${args[@]}" --dry-run
python maizejoint.py "${args[@]}"
```

The preview reads headers and indexes and reports assembly, paths, detected sample and file counts, example mappings, selected contigs, stage, CPU capacity, available memory, JVM heap, job count, batch size and disk headroom. It creates no run directories or FASTA sidecars. Missing tools, insufficient resources or inconsistent inputs give a nonzero exit status. The full run also validates compressed streams and prepares reference sidecars. The FASTA directory must be writable if its indexes are missing.

### Input conventions

- Supply one sample per BGZF-compressed gVCF and a nonempty, current `.tbi` index beside it. The input directory is searched recursively. Accepted endings are `.g.vcf`, `.gvcf` and `.vcf`, followed by `.gz`, `.bgz` or `.bgzf`.
- Sample identity comes from the VCF sample column. Chromosomes come from records represented in the tabix index. Names such as `lineA.1.GATK_HC.g.vcf.bgz` and `lot-407.gvcf.gz` both work. A whole-genome file can serve several chromosomes. Each sample must cover every target in exactly one input file; duplicate assignments and missing chromosomes stop the run.
- The default target list accepts FASTA contigs named `1` through `10` or `chr1` through `chr10`. Use `--contigs chr1 chr2` to analyze a smaller or differently named set. The gVCFs must use the FASTA's actual contig names. Give `--expected-samples` to catch a completely missing sample. The default model assumes diploid maize.
- Keep the output root outside the input tree. Supply an uncompressed FASTA. An existing `.fai` speeds up the preview; otherwise MaizeJoint scans the FASTA for lengths.

### Resource planning

The planner uses available RAM, CPU affinity and Linux cgroup memory/CPU limits where exposed. It reserves 25% of the available budget, allows up to half of the remainder per worker for the Java heap (2–8 GiB), and reserves at least an equal amount per worker for native allocations. Import, genotype, gather, validation and QC use bounded concurrency. Before each shard or chromosome job, the scheduler checks current free memory again. These are estimates: cohort complexity, GenomicsDB native allocations and competing processes affect peak usage. [GATK GenomicsDB memory guidance](https://gatk.broadinstitute.org/hc/en-us/articles/360056138571-GenomicsDBImport-usage-and-performance-guidelines)

Use `--memory-gib 32 --jobs 2` to impose stricter ceilings. At least 6 GiB available is recommended for a single worker. The inherited large-cohort disk policy requires the greater of 500 GiB and 55% of compressed input size, with a 150 GiB emergency floor. For a small pilot, copy `Config.yml`, adjust the three disk settings to the volume and cohort, and pass `-c pilot.yml`. The reserve is a startup threshold, not a prediction of final disk use.

## Stages, output and resume

```bash
python maizejoint.py --list-stages
python maizejoint.py "${args[@]}" --stage prepare-reference
python maizejoint.py "${args[@]}" --stage preflight
```

The full workflow runs reference preparation, preflight, validation, shard preparation, import, genotyping, chromosome gathering, cohort gathering, filtering and QC in order. The default window is 20 Mb. Stage-specific runs require completed prerequisites. For shard-level work, select IDs from `reports/shards.tsv` with `--stage import --shards ID` or `--stage genotype --shards ID`.

| Location under the output root | Contents |
| --- | --- |
| `MaizeJoint-B73v5/vcf/` | Raw joint calls, normalized and hard-filtered VCFs, GWAS and haplotype/LD SNP panels |
| `MaizeJoint-B73v5/reports/` | Input manifest, sample order, software provenance and shard intervals |
| `MaizeJoint-B73v5/qc/` | Per-file stats, sample and variant counts, SHA-256 checksums |
| `MaizeJoint-B73v5/logs/` | Stage and shard command logs |
| `work/MaizeJoint-B73v5/`, `tmp/MaizeJoint-B73v5/` | Sample maps, GenomicsDB workspaces and temporary files |

Repeat the same command to resume completed stages. A run lock prevents simultaneous writers to one run. Changed workflow code, input file metadata, assembly label, targets or analysis configuration require a new `--run-id`, whereas operational settings (resource budgets, disk thresholds, tool paths and intermediate retention) can be adjusted on resume. Resuming a run past preflight checks the runtime disk floor (`abort_below_free_gib_during_run`) rather than the initial startup reserve. Use `--force` to archive conflicting incomplete outputs when requested by a stage.

The default panels keep strictly biallelic PASS SNPs (excluding multiallelic loci and spanning-deletion `*` sites) after masking genotypes with missing or low quality (`GQ < 20` or `DP < 3`). The GWAS profile requires MAF ≥ 0.05 and missing fraction ≤ 0.08. The LD profile uses MAF ≥ 0.01 and missing fraction ≤ 0.20. Profile `variant_type` and `biallelic_only` settings in `Config.yml` control variant class selection and output naming. Review `Config.yml` for site-level thresholds and retention settings.

## Tests and license

Run `python -m unittest discover -s tests -v` in the activated environment. For the full GATK integration test, run `MAIZEJOINT_INTEGRATION=1 python -m unittest discover -s tests -v`. This adds a two-sample run through QC, checks the final tabix index and tests resume. Tests generate small indexed gVCFs in temporary directories. MaizeJoint is distributed under the [Apache License 2.0](LICENSE).

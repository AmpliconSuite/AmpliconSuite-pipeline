![AmpliconSuite-pipeline logo](https://github.com/AmpliconSuite/AmpliconSuite-pipeline/blob/master/images/AmpliconSuite-pipeline_banner.png)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/AmpliconSuite/AmpliconSuite-pipeline)
[![Docker Image Version (latest by date)](https://img.shields.io/docker/v/jluebeck/ampliconsuite-pipeline?logo=docker)](https://hub.docker.com/r/jluebeck/ampliconsuite-pipeline)
[![Docker pulls](https://img.shields.io/docker/pulls/jluebeck/ampliconsuite-pipeline?logo=docker)](https://hub.docker.com/r/jluebeck/ampliconsuite-pipeline)
[![Apptainer](https://img.shields.io/badge/apptainer-available-blue)](https://github.com/orgs/AmpliconSuite/packages/container/package/ampliconsuite-pipeline)
[![Conda](https://img.shields.io/conda/dn/bioconda/ampliconsuite?logo=Anaconda)](https://anaconda.org/bioconda/ampliconsuite)


An end-to-end wrapper for [AmpliconArchitect](https://github.com/jluebeck/AmpliconArchitect) and [AmpliconClassifier](https://github.com/AmpliconSuite/AmpliconClassifier) to enable analysis of focal copy number amplifications such as ecDNA, BFBs, and other complex focal amplifications from paired-end whole genome sequencing data.

AmpliconSuite-pipeline can be invoked to begin at any intermediate stage of the data preparation process and can itself invoke both AmpliconArchitect and the downstream tool AmpliconClassifier.

[comment]: # (Initial commit: March 5th, 2019)

Before working with this tool, we recommend heading over to our [**detailed guide**](https://github.com/AmpliconSuite/AmpliconSuite-pipeline/blob/master/documentation/GUIDE.md) to learn about best practices and to see FAQs. 

Maintainers should follow the coordinated [release process](documentation/RELEASE.md) when publishing AmpliconSuite-pipeline, AA, AC, containers, or Bioconda updates.

AmpliconSuite-pipeline supports `hg19`, `GRCh37`, `GRCh38`, and the mouse genome `mm10`. It also supports analysis with a human-viral hybrid reference genome we provide, `GRCh38_viral`, which can be used to detect oncoviral hybrid focal amplifications in oncoviral cancers. The aliases `hg38` (→ `GRCh38`) and `GRCm38` (→ `mm10`) are also accepted.

## Amplification types detected
The classification step (`--run_AC`, [AmpliconClassifier](https://github.com/AmpliconSuite/AmpliconClassifier)) characterizes the **focal oncogene amplifications** reconstructed by AmpliconArchitect; it does **not** analyze karyotypic abnormalities such as aneuploidy, balanced translocations, or broad chromosome/arm-level gains and losses. The categories it reports are:
- **ecDNA** — circular, extrachromosomal amplicons (`ecDNA+`).
- **BFB** — breakage–fusion–bridge amplification, marked by fold-back inversions and a stair-step copy-number gradient, retained chromosomally (often as an HSR) (`BFB+`).
- [**FAN**](https://github.com/AmpliconSuite/AmpliconClassifier/blob/main/docs/fan_primer.md) (focal amplification in neochromosome) — a broad, structurally complex, multi-chromosomal amplification integrated into a chromosome or neochromosome rather than an extrachromosomal circle. FAN is a term we introduce for these neochromosome-like amplifications; the flag is independent and can co-occur with `ecDNA+`/`BFB+` (`FAN+`).
- **CNC** (complex non-cyclic) — an abstract label for a focal amplification embedded in a complex rearrangement that lacks the genome cycles characteristic of ecDNA.
- **Linear** — a focal amplification with few or no significant rearrangements.
- **Virus / human–viral hybrid** — when the `GRCh38_viral` reference is used, amplicons corresponding to a viral genome are labeled `Virus`, and amplicons fusing viral and human sequence are reported through their human mechanism (e.g. `ecDNA`) with a `contains_viral` flag.

For full definitions, the mechanistic-flag vs. abstract-decomposition-class distinction, and the output file formats, see the [AmpliconClassifier README](https://github.com/AmpliconSuite/AmpliconClassifier#amplification-types-detected-by-ampliconclassifier).

## Licenses
The modules wrapped in AmpliconSuite-pipeline are tied to the following licenses. Please note that the AmpliconArchitect license specifies that AmpliconArchitect is for research use and does not give license for commercial for-profit use.
- [AmpliconSuite-pipeline license](https://github.com/AmpliconSuite/AmpliconSuite-pipeline/blob/master/LICENSE) (BSD 2-Clause)
- [AmpliconArchitect license](https://github.com/AmpliconSuite/AmpliconArchitect) (University of California software license)
- [AmpliconClassifier license](https://github.com/AmpliconSuite/AmpliconClassifier/blob/main/LICENSE) (BSD 2-Clause)
- [BFBArchitect license](https://github.com/AmpliconSuite/BFBArchitect/blob/main/LICENSE) (BSD 3-Clause)

Other dependencies used by these modules (e.g. Mosek, samtools, etc.) have their own set of licensing requirements which users should make themselves aware of as needed. See the section below on optimizer licenses.

## Optimizer licenses — do I need one? (Short answer: no)

AmpliconSuite-pipeline ships with everything it needs to run out of the box. **You no longer need to obtain an additional optimizer license to run AmpliconArchitect or the pipeline.** The pipeline includes free, open-source solvers — **Clarabel** (for AmpliconArchitect's copy-number optimization) and **CBC** (for BFBArchitect's BFB reconstruction) — that handle every step and require no license of their own. For AmpliconArchitect's copy-number optimization, the results are nearly identical across solvers. For BFBArchitect's BFB reconstruction the solvers also agree in the large majority of cases, though in rare borderline instances the choice of solver can shift a BFB score across the `BFB+`/`BFB-` calling threshold. In practice, adding an optional commercial-solver license mainly reduces runtimes — by just a few minutes per sample.

Because that speedup only adds up across many samples, a commercial-solver license is really only worth obtaining if you're analyzing **large cohorts (~50+ samples)**. Of the optional solvers, **Gurobi gave the best runtime reduction in our tests**, however the academic license has the shortest renewal period. For typical use, the built-in solvers are all you need and you can safely ignore this section.

AmpliconSuite installation wires all three BFBArchitect solver backends — Gurobi, Mosek, and CBC — so users choose which commercial license they want, if any. The solver packages and Python bindings are installed even when no license is configured.

| Your situation | What to get | Where to put it |
|---|---|---|
| Getting started / typical use | **Nothing** — built-in free solvers work automatically | — |
| Large cohorts, or want faster BFB reconstruction | Free academic **[Gurobi](https://www.gurobi.com/academia/academic-program-and-licenses/)** license | `$HOME/gurobi.lic` (or point `$GRB_LICENSE_FILE` at it) |
| Already have Mosek, or prefer a longer-lived license | Free academic **[Mosek](https://www.mosek.com/products/academic-licenses/)** license | `$HOME/mosek/mosek.lic` |

**Which solver runs which step:**
- *AmpliconArchitect* (copy-number optimization): **Mosek** when requested and available, otherwise **Clarabel** (see `--AA_solver`). AA also retries with Clarabel if Mosek fails at runtime.
- *BFBArchitect* (BFB reconstruction, run under `--run_AC`): automatically tries **Gurobi**, then **Mosek**, then the license-free **CBC** solver. If a selected commercial solver is unavailable or fails on a model, BFBArchitect logs a warning and retries the next solver. Gurobi autodetection verifies that its environment starts, but a restricted license may still reject a larger model at solve time and trigger this fallback.

The pipeline auto-detects supported licenses and uses the corresponding solver. When a commercial solver is unavailable, it uses the appropriate built-in solver and notes this in the log. Nothing needs to be configured for license-free operation.

**License lifetimes** (if you do get one): free academic **Gurobi** licenses must be renewed every ~3 months; free academic **Mosek** licenses last a year; the built-in solvers never expire.

## Installation

### Option A: Installation-free platforms

#### [Nextflow](https://nf-co.re/circdna):
AmpliconSuite-pipeline can also be run through Nextflow, using the [nf-core/circdna pipeline](https://nf-co.re/circdna) constructed by [Daniel Schreyer](https://github.com/DSchreyer). However, this route does not receive updates as frequently as the installation options below.

### Option B: Conda or Mamba
```bash 
conda create -n ampsuite && conda activate ampsuite
conda install -c conda-forge -c bioconda ampliconsuite
conda install -c gurobi gurobi

# then run the installer script to install Mosek and finalize the data repo and optional license locations
wget https://raw.githubusercontent.com/AmpliconSuite/AmpliconSuite-pipeline/master/install.sh
chmod +x install.sh
./install.sh --finalize_only  # -h to see options
```

The Gurobi package is a required installation step, and Mosek is installed so that every solver path is ready if the user's license strategy changes. If Mosek cannot be installed or loaded, `install.sh` warns and AmpliconArchitect uses Clarabel. Their unrestricted licenses are **optional**. If desired, obtain a [Gurobi](https://www.gurobi.com/academia/academic-program-and-licenses/) or [Mosek](https://www.mosek.com/products/academic-licenses/) license and place it in the location shown above. Without one, BFBArchitect falls back to CBC and AmpliconArchitect can use Clarabel (see [Optimizer licenses](#optimizer-licenses--do-i-need-one-short-answer-no)). `install.sh --finalize_only` verifies the local Gurobi binding for native and Conda installations, and uses pip to install the latest stable Mosek if it is missing. When it is used only to prepare a container host, these local steps are skipped because the bindings are already in the image.

- If Conda fails to solve the environment, [Mamba](https://mamba.readthedocs.io/en/latest/installation.html) seems to function robustly for installing AmpliconSuite. These steps also function on macOS.
```bash
# alternate instructions using Mamba (solves dependencies more effectively on some setups)
mamba create -n ampsuite python=3.10 && mamba activate ampsuite
mamba install -c conda-forge -c bioconda ampliconsuite
mamba install -c gurobi gurobi
wget https://raw.githubusercontent.com/AmpliconSuite/AmpliconSuite-pipeline/master/install.sh
chmod +x install.sh
./install.sh --finalize_only
```



### Option C: Standalone installation using the installer script
Can be used on recent Unix systems (e.g. Ubuntu 18.04+, CentOS 7+, macOS). Requires `python>=3.9`. Typical install time ~5 minutes.
1. Pull source code and run install script (**skip if installed via Conda**):
    ```bash
    # first install some dependencies (BWA, R, samtools) if you don't already have them
    # for ubuntu:
    sudo apt install bedtools bwa curl git r-base r-base-dev samtools
    # or for macOS: brew install bedtools bwa curl git r samtools  
   
    git clone https://github.com/AmpliconSuite/AmpliconSuite-pipeline
    cd AmpliconSuite-pipeline
    # To see install  options, consider first doing 
    # ./install -h
    # The install.sh script will install python dependencies using 'python3 -m pip install' 
    ./install.sh 
   source ~/.bashrc  # either do this or open a new session to make changes live
    ```
   
Mac users will need to perform one additional installation step:
```bash
brew install coreutils
```

2. (Optional) To use Mosek, [obtain a license](https://www.mosek.com/products/academic-licenses/) (free for academic use) and place it in `$HOME/mosek/`. Without one, the pipeline uses the license-free `clarabel` solver (see [Optimizer licenses](#optimizer-licenses--do-i-need-one-short-answer-no)).


3. (Optional) If you have a [Gurobi](https://www.gurobi.com/academia/academic-program-and-licenses/) license (free for academic use), place it at `$HOME/gurobi.lic` (or point `GRB_LICENSE_FILE` to it). The standalone installer already installs the required `gurobipy` binding through the pinned BFBArchitect package. When `--run_AC` is used, BFBArchitect can use Gurobi for BFB reconstruction; if an unrestricted license is unavailable or fails for a model, it retries another installed solver and ultimately CBC.


4. (Optional) If you want the Arial font in your AA figures (helpful for publication-quality fonts), but do not have Arial  on your Linux system, please see [these instructions](https://github.com/AmpliconSuite/AmpliconSuite-pipeline/blob/master/documentation/CUSTOM_INSTALL.md#getting-mscorefonts-onto-your-system) for making it available to Matplotlib. 



### Option D: Apptainer/Singularity & Docker images
Containerized versions of AmpliconSuite-pipeline are available for Apptainer/Singularity and Docker.

1. Obtain the AmpliconSuite-pipeline image from the options below:
   - **Apptainer/Singularity**:
     * Use [Apptainer 1.0+](https://apptainer.org/docs/admin/main/installation.html). Apptainer is the current name of the open-source Singularity project, which joined the Linux Foundation in 2021, and it runs the same SIF images. Existing Singularity 3.6+ installations also work; the launch wrappers use `apptainer` if it is available, and `singularity` otherwise.
     * Pull the image: `apptainer pull ampliconsuite-pipeline.sif oras://ghcr.io/ampliconsuite/ampliconsuite-pipeline:latest`
     * Alternatively, build it from the Docker image: `apptainer pull ampliconsuite-pipeline.sif docker://jluebeck/ampliconsuite-pipeline:latest`
     * Replace `latest` with a version number, such as `1.6.2`, to get a specific release. Images from the former Sylabs library are no longer available.

   - **Docker**:
     * Docker installation: https://docs.docker.com/install/
     * Pull the docker image: `docker pull jluebeck/ampliconsuite-pipeline`
    
     * (Optional): Add user to the docker group:
         `sudo usermod -a -G docker $USER` (log out and back in after performing).
   
2. Obtain the execution script and configure the data repo location
    ```bash
    git clone https://github.com/AmpliconSuite/AmpliconSuite-pipeline
    cd AmpliconSuite-pipeline
   # Can use ./install.sh -h to see help before installing
    ./install.sh --finalize_only
    source ~/.bashrc  # either do this or open a new session to make changes live

    ```

3. Optional optimizer licenses:
    * To use Mosek, [obtain a `mosek.lic` file](https://www.mosek.com/products/academic-licenses/). The license is free for academic use.
    * Place the file in `$HOME/mosek/` (the `mosek/` folder that now exists in your home directory).
    * If you are not able to place the license in the default location, set its directory with `MOSEKLM_LICENSE_FILE=/custom/path/`. The Docker and Singularity runscripts mount detected license files read-only.
    * Mosek is optional for the containers. Without a Mosek license, the runscript selects the license-free `clarabel` solver. If Mosek fails during optimization, AA retries with Clarabel.
    * If you have a [Gurobi](https://www.gurobi.com/academia/academic-program-and-licenses/) license at `$HOME/gurobi.lic` (or pointed to by `GRB_LICENSE_FILE`), the runscript automatically mounts it so BFBArchitect can use Gurobi under `--run_AC`. Without an external license, BFBArchitect still performs its normal solver autodetection. A restricted Gurobi environment can pass startup validation but reject a larger model; runtime failures are logged before retrying with Mosek or CBC.

   
4. (Recommended) Pre-download AA data repositories and set environment variable AA_DATA_REPO:
   - See the instructions in the section below on obtaining required reference annotations. 
   - If you do not do this process, the container runscript will attempt to download the files into the container before running. This can add to your compute time, especially if you are running many samples.

#### Launching the execution script for the container:

These scripts use most of the same arguments are the main driver script `AmpliconSuite-pipeline.py`
   - Singularity: `AmpliconSuite-pipeline/singularity/run_paa_singularity.py`
     * The Singularity option also exposes `GroupedAnalysisAmpSuite.py` via `AmpliconSuite-pipeline/singularity/run_ga_singularity.py`
   - Docker: `AmpliconSuite-pipeline/docker/run_paa_docker.py`.
     * You can opt to run the docker image as your current user (instead of root) by setting `--run_as_user`. 

An example command might look like:

`AmpliconSuite-pipeline/singularity/run_paa_singularity.py --sif /path/to/ampliconsuite-pipeline.sif -o /path/to/output_dir -s name_of_run -t 8 --bam bamfile.bam --run_AA --run_AC`

#### Running the image directly (workflow engines):
Workflow engines such as Cromwell, Nextflow and Snakemake usually run commands inside the image themselves instead of using the wrapper scripts. In the images, `AmpliconSuite-pipeline.py`, `GroupedAnalysisAmpSuite.py`, `AmpliconArchitect.py` and `amplicon_classifier.py` are on `PATH` and can be called by name. Mount your data repo at `/home/data_repo`, or set `AA_DATA_REPO` to where it is mounted. The component versions in an image are listed in `/home/programs/component_refs.txt` and in the image labels.

### Option E: Custom installation without installer script
For environments where the installer cannot be used, see the [manual installation instructions](documentation/CUSTOM_INSTALL.md).

## Downloading required reference annotations (AA data repo)
Before running AmpliconSuite-pipeline, populate the data repo with required annotations for the reference genomes of interest.
This can be done using the example command below. Specifying `[ref]_indexed` will download a version that includes the BWA index, which is useful for alignment.

`AmpliconSuite-pipeline.py --download_repo [GRCh38|hg19|mm10|... or GRCh38_indexed|hg19_indexed...]`

- Running the same command again updates an installed repo. The download is checked against the published md5 and unpacked next to the installed repo, which is replaced only once the new one is complete. Nothing from the old folder is kept, including files added to it later, such as a BWA index AmpliconSuite-pipeline built for alignment. Files at the top of `$AA_DATA_REPO`, such as `coverage.stats`, are kept.
- Data repo files can also be downloaded manually and placed in the `$AA_DATA_REPO` directory.
   - Go [here](https://refs.ampliconrepository.org/?prefix=data/module_support_files/AmpliconArchitect/) to see available data repos and copy the URL of the one you want, then
      ```bash
      cd $AA_DATA_REPO
      wget [url of reference_build]
      tar zxf [reference_build].tar.gz
      rm [reference_build].tar.gz
      ```

## Running AmpliconSuite-pipeline
The main driver script for the standalone pipeline is called `AmpliconSuite-pipeline.py`. 

#### Example: Starting from .fastq files, using CNVkit for seed generation.

>`AmpliconSuite-pipeline.py -s sample_name  -t n_threads --fastqs sample_r1.fq.gz sample_r2.fq.gz --ref GRCh38 [--run_AA] [--run_AC]`


* `--run_AA` will invoke AmpliconArchitect directly at the end of the data preparation.
* `--run_AC` will invoke AmpliconClassifier on the AmpliconArchitect outputs.
* `--cnvkit_dir` is only needed if cnvkit.py is not on the system path (typically if it was a custom install).
* CNVkit requires R version 3.5 or greater. This is not standard on older Linux systems. Specify `--rscript_path /path/to/Rscript` with your locally installed current R version if needed. 



#### Example: Starting from .bam, using CNVkit for seed generation

CRAM files are also accepted with `--bam`. See [CRAM references and container cache setup](documentation/CRAM.md)
for decoder requirements, reference downloads, and persistent Docker/Singularity cache mounts.

>`AmpliconSuite-pipeline.py -s sample_name -t n_threads --bam sample.bam [--run_AA] [--run_AC]`


#### Example: Starting from .bam and your own whole-genome CNV calls, or an existing AA_CNV_SEEDS.bed
* If using your own CNV calls:


>`AmpliconSuite-pipeline.py -s sample_name -t 1 --cnv_bed your_cnvs.bed --bam sample.bam [--run_AA] [--run_AC]`

Where the CNV bed file reports the following four fields:

`chr    start        end       copy_number`

Additional fields between `end` and `copy_number` may exist, but `copy_number` must always be the last column.

* You can also use the CNVkit `sample_name.cns` file instead of .bed for this argument.


#### Example: Starting from a completed collection of AA output files (reclassification)

This mode allows reclassification of files or uploading of previously completed runs. `--completed_AA_runs` can be a directory or a .tar.gz/.zip file. 
Note that when this mode is used, all AA results must have been generated with respect to the same reference genome version.

>`AmpliconSuite-pipeline.py -s your_collection_name -o output_location -t 1 --completed_AA_runs directory_of_runs/ --ref GRCh38 [--run_AA]`


#### Example: Analyzing a collection of related samples (replicates or multi-region sampling)

If you have multiple samples from the same patient, cell line, etc., these should be run as a group to ensure that the same regions are studied across those samples.
Please see the `GroupedAnalysisAmpSuite.py` [example below](#--grouped-analysis-of-related-samples-groupedanalysisampsuitepy) for instructions.


#### Example: Analyzing an oncoviral sample for human-viral hybrid ecDNA detection
Note that users must start with fastq files and `--ref GRCh38_viral` or a bam file aligned to the `AA_DATA_REPO/GRCh38_viral` reference.

>`AmpliconSuite-pipeline.py -s sample_name  -t n_threads --fastqs sample_r1.fq.gz sample_r2.fq.gz --ref GRCh38_viral --cnsize_min 10000 [--run_AA] [--run_AC]`


## Command line arguments to AmpliconSuite-pipeline

#### Downloading data repo files:
- `--download_repo {ref1, ref2, ...}`: This will populate your `$AA_DATA_REPO` directory with files for your reference genome of choice. 
  - Options for this argument are
  `[hg19, GRCh37, GRCh38, mm10, GRCh38_viral, hg19_indexed, GRCh37_indexed, GRCh38_indexed, mm10_indexed, GRCh38_viral_indexed]`. 
  - `*_indexed` refs include the BWA index, only useful if starting from fastqs.

Otherwise, you will instead need these arguments below:

#### Required

- `-o | --output_directory {outdir}`: Directory where results will be stored. Defaults to current directory.

- `-s | --sample_name {sname}`: A name for the sample being run.

- `-t | --nthreads {int}`: Number of threads to use for BWA and CNVkit. Recommend 12 or more threads to be used.

- One of the following input files:

  * `--bam {sample.cs.bam}` Coordinate-sorted bam
  * `--fastqs {sample_r1.fq.gz sample_r2.fq.gz}` Two fastqs (r1 & r2)
  * `--completed_AA_runs {/path/to/some/AA_outputs}`, a directory with AA output files (one or more samples).

#### To invoke downstream analysis

- `--run_AA`: Run AA at the end of the preparation pipeline.

- `--run_AC`: Run AmpliconClassifier following AA. No effect if `--run_AA` not set.

#### Optional

- `--ref {ref name} `: Name of ref genome version, one of `hg19`, `GRCh37`, `GRCh38`, `mm10`, `GRCh38_viral` (the aliases `hg38` and `GRCm38` are also accepted, mapping to `GRCh38` and `mm10`). This will be auto-detected if it is not set. Required with fastq input.

- `--cnv_bed {cnvfile.bed}` Supply your own CNV calls. Bed file with CN estimate in last column, or the CNVkit `sample.cns` file. If not specified, CNVkit will be called by the wrapper.

- `--cnvkit_dir {/path/to/cnvkit.py}` Path to directory containing `cnvkit.py`. Required if CNVkit was installed from source and `--cnv_bed [cnvfile.bed]` is not given.

- `--normal_bam {matched_normal.bam}` Specify a matched normal BAM file for CNVkit. Not used by AA itself.

- `--completed_run_metadata {run_metadata.json}`, Required only if starting with completed results (`--completed_AA_runs`). Specify a run metadata file for previously generated AA results. If you do not have it, set to 'None'." 

- `--rscript_path {/path/to/Rscript}` (Relevant if using CNVkit and system Rscript version is < 3.5). Specify a path to a local installation of Rscript.

- `--python3_path {/path/to/python3}` Specify custom path to python3 if needed when using CNVkit.

- `--aa_python_interpreter {/path/to/python}` By default PrepareAA will use the system's default `python` path. If you would like to use a different python version with AA, set this to either the path to the interpreter or `python3` or `python2` (default `python`)

[//]: # (- `--freebayes_dir` &#40;Currently deprecated&#41; Specify custom path to freebayes installation folder &#40;not path to executable&#41;. Assumes freebayes on system path if not set. Please note this flag is currently deprecated.)

[//]: # (- `--vcf [your_file.vcf]`: &#40;Currently deprecated&#41;. Supply your own VCF to skip the freebayes step. )
- `--cngain {float}`: Set a custom threshold for the CN gain considered by AA. Default: 4.5.

- `--cnsize_min {int}`: Set a custom threshold for CN interval size considered by AA. Default: 50000.

- `--downsample {float}`: Set a custom threshold for bam coverage downsampling during AA. Does not affect coverage in analyses outside of AA. Default: 10.

- `--use_old_samtools`: Set this flag if your SAMtools version is < 1.0.

- `--no_filter`: Do not invoke `amplified_intervals.py` to filter amplified seed regions based on CN, size and ignorefile regions. Skipping filtering is not recommended and will harm reliability of results.

- `--no_QC`: Skip QC on the BAM file.

- `--sample_metadata {sample_metadata.json}`: Path to a JSON of sample metadata to build on. Please expand from the template `sample_metadata_skeleton.json`.

- `--purity {float between 0 and 1}`: Specify a tumor purity estimate for CNVkit (not used by AA). 
  Note that specifying low purity may lead to many high copy-number seed regions after rescaling is applied. Consider 
  setting a higher `--cngain` threshold for low purity samples undergoing correction (e.g. `--cngain 8`).

- `--ploidy {float}`: Specify a ploidy estimate of the genome for CNVkit (not used by AA).

- `--cnvkit_segmentation {str}`: Segmentation method for CNVkit (if used), defaults to `cbs`., choices=`'cbs', 'haar', 'hmm', 'hmm-tumor',
                        'hmm-germline', 'none'` 

- `--AA_runmode {FULL, BPGRAPH, CYCLES, SVVIEW}`: Default `FULL`. See AA documentation for more info.

- `--AA_extendmode {EXPLORE/CLUSTERED/UNCLUSTERED/VIRAL}`: Default `EXPLORE`. See AA documentation for more info.

- `--AA_solver {mosek, clarabel}`: Copy-number optimizer AA uses (passed to AA's `--solver`). Default `mosek`; the pipeline selects the license-free `clarabel` solver if Mosek is unavailable, and AA retries with Clarabel if Mosek fails at runtime. Set to `clarabel` to skip Mosek entirely for AA.

- `--AA_insert_sdevs {float}`: Default 3.0. Suggest raising to 8 or 9 if library has poorly controlled insert size (low fraction of properly-paired reads). See AA documentation for more info.

- `--pair_support_min {int}`, Default is auto-detected by AA based on downsampling parameter, but 2 for default downsampling. This is the minimum number of reads required for breakpoint support.

- `--foldback_pair_support_min {int}`, Number of read pairs for minimum foldback SV support. Default is the same value as `pair_support_min`, however value will be the maximum of `pair_support_min` and this argument. Raising to 3 will help dramatically in heavily artifacted samples (e.g. FFPE).

- `--AC_config {file}`: AmpliconClassifier parameter configuration file (JSON), passed to AC as `--config`. See AC's `AC_config_parameters.md`. Requires AC 2.1.0 or newer.

- `--no_known_false_filter`: Keep features that match AC's list of known false amplicons (germline CNVs and reference problems). By default AC removes them and logs each removal. Requires AC 2.1.0 or newer.

- `--bfb_solver {auto, gurobi, mosek, cbc}`: ILP solver BFBArchitect uses inside AC. AC's default, `auto`, picks Gurobi if a license can be checked out, otherwise MOSEK, otherwise CBC. Requires AC 2.1.0 or newer.

  These three AC options apply with `--run_AC`, also work in `GroupedAnalysisAmpSuite.py` and the container wrappers, and are recorded in the run metadata with the known false list version.

- `--samtools_path`: Path to a specific samtools binary for use (e.g., /path/to/my/samtools). Uses samtools on system path by default.

- `--sv_vcf`: Provide a VCF file of externally called SVs to augment SVs identified by AA internally.

- `--sv_vcf_no_filter`: Use all external SV calls from the --sv_vcf arg, even those without 'PASS' in the FILTER column.

- `--sv_vcf_include_sr`: Include single-ended reads when counting support for an SV in the provided `--sv_vcf`.

#### Optional AmpliconRepository upload arguments
- `--upload`: Sets condition to upload after run completes.

- `--project_uuid {str}`: Project UUID where sample(s) will be uploaded to (required if `--upload` set). Obtained from key icon on AmpRepo project page.

- `--project_key {str}`: Project secret key (required if `--upload` set). Obtained from key icon on AmpRepo project page.

- `--username {str}`: Username on AmpliconRepository

- `--upload_server local|dev|prod`: This is a developer argument to assist with debugging upload functionality. The default is `prod` which is AmpliconRepository.org.


## Interpreting classification outputs
- Information about the amplicon classification files produced at the end of the workflow are available [here](https://github.com/AmpliconSuite/AmpliconClassifier?tab=readme-ov-file#3-outputs).
- Information on interpreting the AA cycles file is available [here](https://github.com/jluebeck/AmpliconArchitect#interpreting-the-aa-cycles-files).

## Testing your installation
To ensure your local installation of, we provide a small test dataset (~3 Gb), which users can download from SRA. After 
obtaining either the BAM or FASTQ files for GBM39_FF-8 provided [on SRA](https://trace.ncbi.nlm.nih.gov/Traces/?run=SRR4009231), users 
can run the method and compare their results against the files in the `test_outputs/` directory. This should complete in ~2 hours or less.

```bash
AmpliconSuite-pipeline.py \
  -s SRR4009231 \
  --ref GRCh38 \
  --fastqs SRR4009231_1.fq.gz SRR4009231_2.fq.gz \
  --run_AA \
  --run_AC \
  -o /path/to/output_dir \
  -t 16  # set threads higher or lower as needed
```

## FAQ
Please check out our [guide document](documentation/GUIDE.md).

## Upload Results to AmpliconRepository.org

AmpliconSuite-pipeline can automatically upload your analysis results to [AmpliconRepository.org](https://ampliconrepository.org), a public repository for sharing amplicon data and results.

### Setup Requirements

1. **Create an account** at [ampliconrepository.org](https://ampliconrepository.org)

2. **Create or access a project**:
   - Create a new project, or 
   - Enter an existing project where you are listed as an owner
   - Project can be either public or private

3. **Get your project credentials**:
   - Click the key icon next to your project name
   - Copy the **Project UUID** and **Project Key** that are displayed

### Upload During Pipeline Execution

To upload results automatically when running the full pipeline, add these arguments:

```bash
AmpliconSuite-pipeline.py \
  --run_AA --run_AC \
  --upload \
  --project_uuid "your-project-uuid-here" \
  --project_key "your-project-key-here" \
  --username "your-username@domain.com" \
  [other pipeline arguments...]
```

**Required arguments for upload:**
- `--upload` - Enable upload functionality
- `--project_uuid` - Your project's UUID from the key icon
- `--project_key` - Your project's key from the key icon  
- `--username` - Your AmpliconRepository account email
- `--run_AA` and `--run_AC` - Both required for upload (ensures complete results)

### Upload Completed Results

You can also upload results from previously completed AmpliconArchitect runs:

```bash
AmpliconSuite-pipeline.py \
  --completed_AA_runs /path/to/AA_results/ \
  --ref GRCh38 \
  --sample_name sample_name \
  --upload \
  --project_uuid "your-project-uuid-here" \
  --project_key "your-project-key-here" \
  --username "your-email@domain.com"
```

This mode will run AmpliconClassifier on the existing results and upload everything to your project.

**Note:** Upload requires both AmpliconArchitect and AmpliconClassifier results to ensure complete analysis data is shared.

The upload function identifies the AA-associated files from the directory and zips them for the site, leaving behind sequencing data files or other archives that may be mixed in.

## Citing
If using AmpliconSuite-pipeline in your publication, please cite all the relevant modules used in the analysis, which are summarized in [CITATIONS.md](https://github.com/jluebeck/AmpliconSuite-pipeline/blob/master/CITATIONS.md).

## Additional analysis tools and scripts

### - Grouped analysis of related samples `GroupedAnalysisAmpSuite.py`
For samples derived from a common origin (longitudinal, multiregional sampling from the same source material), 
it is advised that the seed intervals be unified before running AA in order to provide the best comparability between runs. 
We provide a script `GroupedAnalysisAmpSuite.py` which automates this analysis. 
`GroupedAnalysisAmpSuite.py` takes almost all the same arguments as `AmpliconSuite-pipeline.py`, 
however it requires an additional input file, listing the inputs. This file is to be formatted as follows (columns separated by whitespace)

`sample_name` `bamfile` `"tumor"|"normal"` `[CNV_calls.bed]` `[sample_metadata.json]` `[SV_calls.vcf]`

Where `CNV_calls.bed`, `sample_metadata.json`, `SV_calls.vcf` are all optional. All samples listed in each file should be uniquely named and from the same group of related samples. These arguments are positional, so if `CNV_calls` is skipped, it should be set as either `NA` or `None`.
Do not include different collections of related samples in the same table - make different tables. 

AA and AC run by default, but both can be disabled with `--no_AA`. GroupedAnalysis runs AA for each sample, then
runs AC once over all completed AA outputs. The cohort-wide AC process divides `--nthreads` between parallel
amplicons (`--jobs`) and BFBArchitect solver threads (`--bfb_threads`) using the same policy as the standalone
pipeline. AC also computes cross-sample feature-similarity scores during this combined classification stage.

#### Native installation example:
> `GroupedAnalysisAmpSuite.py -i {inputs.txt} -o {output_dir} -t {num_threads} --ref {ref_genome}`

#### Singularity example:
(See installation Option D)
> `AmpliconSuite-pipeline/singularity/run_ga_singularity.py --sif {path_to_sif} -i {inputs.txt} -o {output_dir} -t {num_threads} --ref {ref_genome}`

Note: The Singularity wrapper (`run_ga_singularity.py`) automatically handles file path mounting and uses a hybrid approach where large BAM files are directly mounted while smaller files (CNV calls, metadata, SV calls) are copied to a shared location to minimize mount points.

### - **C**andidate **AM**plicon **P**ath **E**numerato**R** `CAMPER.py`
Exahustively search an AA graph file for longest paths (cyclic and non-cyclic) which conform to the multiplicities of each segment. A median amplicon copy number must be specified, or the script will attempt to estimate on its own.
`CAMPER.py` first rescales the copy numbers by the median to estimate the multiplicity of each segment within the amplicon, and then 
searches for longest paths explaining the copy number multiplicities through a constrained DFS. This is useful for identifiying some candidate ecDNA structures where a single species exists in the amplicon graph and no SVs are missing.
The output will be an AA-formatted cycles file with additional annotations for length and quality control filter status.
The quality filters take into account root-mean-square residual of copy numbers ("RMSR", lower score is better), as well as "DBI" representing the Davies-Bouldin index of copy-number to multiplicity clustering. More information on the method can be found in the [methods section of this publication](https://www.nature.com/articles/s41588-022-01190-0).
The first entry (Cycle1) will be a cyclic path, while the second entry (Cycle2) will be a non-cyclic path. A full explanation of arguments is available with `-h`. Note that this should only be applied to AA amplicons with at most 1 ecDNA present in the AA amplicon (multiple-species reconstruction not supported).

> `AmpliconSuite-pipeline/scripts/CAMPER.py -g sample_amplicon1_graph.txt [--scaling_factor (CN estimate value)] [--remove_short_jumps] [--keep_all_LC] [--max_length (value in kbp)]`

### - `breakpoints_to_bed.py`
Requires `intervaltree` python package. Write discordant edges (breakpoint junctions) from an AA graph into a pseudo-bed file.
The `.input` file is automatically produced by AC, but is formatted like so

`samplename /path/to/sample_amplicon1_cycles.txt /path/to/sample_amplicon1_graph.txt`

Usage:
>`scripts/breakpoints_to_bed.py -i (AC.input) [--regions chrA:start-stop chrB:start-stop ...]`

### - `convert_cns_to_bed.py`
Many users will choose to run CNVkit outside AmpliconSuite-pipeline and then want to use the CNVkit calls in AA. We recommend using the `.cns` file as a source for the seeds. 
Note the `.call.cns` file is different and contains more aggressively merged CNV calls, which we do not recommend as a source of seeds. As the `.cns` file specifies a log2 ratio,
we provide the following script to reformat the `.cns` file from CNVkit into a `.bed` file. 

This script should not be needed by most users, as the `*_cnvkit_output/` directory will already contain a 
`.bed` of genome-wide CNV calls produced by CNVkit. 

Usage:
>`scripts/convert_cns_to_bed.py sample.cns`


### - `cycles_to_bed.py`
Requires `intervaltree` python package. Write an AA cycles file as a series of bed files, one for each decomposition. Writes two types of bed files, an `unordered_cycle` file, where segments are merged and sorted, and order and orientation of segments is lost, and also writes
an ordered file where the order and orientation of the genome segments comprising the cycle is maintained.

Usage:

>`scripts/cycles_to_bed.py -c sample_amplicon1_cycles.txt`

### - `graph_cleaner.py`
Requires `intervaltree` python package. Poorly controlled insert size can lead to numerous spurious short breakpoint edges. This enables users to remove SV edges from the AA graph file based on type of SV, support and SV size. 
Namely, for artifact removal it can clean the very short everted (inside-out read pair) duplication-like orientation edges characteristic of sequencing artifact. These will appear as numerous short brown 'spikes' in the AA amplicon image. 
Most artifacts should be filtered though by increasing AA's `--AA_insert_sdevs` paramter to 9 or higher. However users can still use this script for other cleaning purposes (e.g. SVs with weak support).


Usage:

>`scripts/graph_cleaner.py -g /path/to/sample_ampliconx_graph.txt [--max_hop_size 4000] `

or

>`scripts/graph_cleaner.py --graph_list /path/to/list_of_graphfiles.txt [--max_hop_size 4000] `


This will output an AA graph file(s) `/path/to/my_sample_ampliconX_cleaned_graph.txt`.

### - `graph_to_bed.py`
Requires `intervaltree` python package. Create a bed file of the graph segments and a bedpe file of the disordant graph edges. Can also filter to only get segments with CN above `--min_cn`. 
Setting `--unmerged` will not merge adjacent graph segments and will print the graph segment CN in the last column.

Usage:

>`scripts/graph_to_bed.py -g sample_amplicon_graph.txt [--unmerged] [--min_cn 0] [--add_chr_tag]`

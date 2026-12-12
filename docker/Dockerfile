FROM ubuntu:22.04

ARG SAMTOOLS_VERSION=1.21

LABEL title="AmpliconSuite-pipeline" \
      description="A quickstart tool for AmpliconArchitect. Performs all preliminary steps (alignment, CNV calling, seed interval detection) required prior to running AmpliconArchitect."

# Build in non-interactive mode for online continuous building
ARG DEBIAN_FRONTEND=noninteractive

WORKDIR /home

RUN mkdir -p /home/requirements \
             /home/data_repo \
             /home/programs \
             /home/output \
             /home/input \
             /home/mosek \
             /home/gurobi \
             /tmp/programs/AmpliconArchitect \
             /tmp/programs/AmpliconClassifier \
             /tmp/programs/AmpliconSuite \
             /tmp/programs/NGSCheckMate && \
    touch /home/gurobi/gurobi.lic

COPY requirements/requirements.txt /home/requirements/
COPY internal_docker_script.sh /home/

# - Accept EULA for ttf-mscorefonts-installer package
# - Install required packages
# - Clearup any cached build files
# - Rebuild font cache
RUN echo "ttf-mscorefonts-installer msttcorefonts/accepted-mscorefonts-eula select true" | debconf-set-selections && \
    apt-get update && \
    apt-get install -y -q --fix-missing --no-install-recommends \
        bcftools \
        bedtools \
        build-essential \
        bwa \
        ca-certificates \
        curl \
        fontconfig \
        gfortran \
        bzip2 \
        libbz2-dev \
        libcurl4-openssl-dev \
        liblzma-dev \
        libncurses-dev \
        libssl-dev \
        python3-dev \
        ttf-mscorefonts-installer \
        unzip \
        wget \
        zlib1g-dev \
        r-base-core \
        python3-pip && \
    apt clean && \
    rm -rf /var/lib/apt/lists/* && \
    fc-cache -f

# Ubuntu 22.04 supplies samtools 1.13. Build a recent decoder so CRAM 3.1
# input is handled consistently with the pysam/HTSlib used by CNVKit.
RUN wget -q "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" -O /tmp/samtools.tar.bz2 && \
    tar -xjf /tmp/samtools.tar.bz2 -C /tmp && \
    cd "/tmp/samtools-${SAMTOOLS_VERSION}" && \
    ./configure --prefix=/usr/local && \
    make -j2 && \
    make install && \
    cd / && \
    rm -rf "/tmp/samtools-${SAMTOOLS_VERSION}" /tmp/samtools.tar.bz2 && \
    samtools --version && \
    python3 -c 'import re, subprocess; v = subprocess.check_output(["samtools", "--version"]).decode(errors="replace").splitlines()[0]; m = re.match(r"samtools (\d+)\.(\d+)", v); assert m and tuple(map(int, m.groups())) >= (1, 21), "Container requires samtools >=1.21: " + v'

# - Make python3 the default python interpreter
# - Verify Python version (build check)
# - Install Python requirements
# - Cleanup any cached Python build files
# - Install R requirements
# - Verify CNVKit installation (build check)
RUN ln -s /usr/bin/python3 /usr/bin/python && \
    python --version && \
    pip3 install --upgrade pip && \
    pip3 install --default-timeout=100 --no-cache-dir -r /home/requirements/requirements.txt --extra-index-url https://download.pytorch.org/whl/cpu && \
    find /usr/local/lib/python3.* -type f -name '*.pyc' -delete && \
    find /usr/local/lib/python3.* -type d -name '__pycache__' -prune -exec rm -rf {} + && \
    rm -rf /root/.cache/pip && \
    Rscript -e 'if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")' && \
    Rscript -e 'BiocManager::install("DNAcopy")' && \
    cnvkit.py version

# Component sources. Each defaults to the release tag this PAA version bundles, so an image built from a PAA
# release tag contains exactly the released code. To build a release candidate before the tags exist, pass a
# branch or commit SHA, e.g. --build-arg AA_REF=<sha>. Keep these in step with paalib/_version.py and the
# pinned bfbarchitect version in requirements/requirements.txt.
ARG PAA_REF=v1.6.2
ARG AA_REF=v1.6.r2
ARG AC_REF=v2.0.1
ARG NCM_REF=ef7a38c51dadbd4ef5b6b6db60775f239926f0a8

LABEL org.opencontainers.image.title="AmpliconSuite-pipeline" \
      org.opencontainers.image.source="https://github.com/AmpliconSuite/AmpliconSuite-pipeline" \
      org.ampliconsuite.paa.ref="${PAA_REF}" \
      org.ampliconsuite.aa.ref="${AA_REF}" \
      org.ampliconsuite.ac.ref="${AC_REF}" \
      org.ampliconsuite.ngscheckmate.ref="${NCM_REF}"

# Grab required remote packages
ADD https://github.com/AmpliconSuite/AmpliconArchitect/archive/${AA_REF}.zip /tmp/programs/AmpliconArchitect/source.zip
ADD https://github.com/AmpliconSuite/AmpliconClassifier/archive/${AC_REF}.zip /tmp/programs/AmpliconClassifier/source.zip
ADD https://github.com/AmpliconSuite/AmpliconSuite-pipeline/archive/${PAA_REF}.zip /tmp/programs/AmpliconSuite/source.zip
ADD https://github.com/parklab/NGSCheckMate/archive/${NCM_REF}.zip /tmp/programs/NGSCheckMate/source.zip

# Set environmental variables
RUN echo export MOSEKLM_LICENSE_FILE=/home/mosek/ >> ~/.bashrc && \
    echo export AA_DATA_REPO=/home/data_repo >> ~/.bashrc && \
    echo export AA_SRC=/home/programs/AmpliconArchitect-master/src >> ~/.bashrc && \
    echo export AC_SRC=/home/programs/AmpliconClassifier-main >> ~/.bashrc && \
    echo export NCM_HOME=/home/programs/NGSCheckMate-master/ >> ~/.bashrc && \
    echo export AS_NO_REPO_CHECK=1 >> ~/.bashrc

# A SIF built from this image has no .bashrc or %environment, so set these here too.
ENV MOSEKLM_LICENSE_FILE=/home/mosek/ \
    AA_DATA_REPO=/home/data_repo \
    AA_SRC=/home/programs/AmpliconArchitect-master/src \
    AC_SRC=/home/programs/AmpliconClassifier-main \
    NCM_HOME=/home/programs/NGSCheckMate-master/ \
    MPLCONFIGDIR=/tmp/.config/matplotlib \
    AS_NO_REPO_CHECK=1 \
    PATH=/home/programs/AmpliconSuite-pipeline-master:/home/programs/AmpliconArchitect-master/src:/home/programs/AmpliconClassifier-main:${PATH}

# - Unpack downloaded packages into fixed directory names (the launchers, AA_SRC and AC_SRC use these paths,
#   whatever ref was downloaded)
# - Record the component refs in the image
# - Make the entry-point scripts executable, so they run by name from PATH
# - Copy required conf for NGSCheckMate
# - Copy in CNVKit
# - Clear temp package zips
RUN for pair in AmpliconArchitect:AmpliconArchitect-master AmpliconClassifier:AmpliconClassifier-main \
                AmpliconSuite:AmpliconSuite-pipeline-master NGSCheckMate:NGSCheckMate-master; do \
        src="/tmp/programs/${pair%%:*}" && \
        unzip -q "$src/source.zip" -d "$src/unpacked" && \
        [ "$(ls "$src/unpacked" | wc -l)" -eq 1 ] && \
        mv "$src/unpacked"/* "/home/programs/${pair#*:}" || exit 1; \
    done && \
    printf "PAA_REF=%s\nAA_REF=%s\nAC_REF=%s\nNCM_REF=%s\n" "${PAA_REF}" "${AA_REF}" "${AC_REF}" "${NCM_REF}" > /home/programs/component_refs.txt && \
    chmod a+rx /home/programs/AmpliconSuite-pipeline-master/AmpliconSuite-pipeline.py \
               /home/programs/AmpliconSuite-pipeline-master/GroupedAnalysisAmpSuite.py \
               /home/programs/AmpliconArchitect-master/src/AmpliconArchitect.py \
               /home/programs/AmpliconArchitect-master/src/amplified_intervals.py \
               /home/programs/AmpliconClassifier-main/amplicon_classifier.py \
               /home/programs/AmpliconClassifier-main/make_results_table.py && \
    command -v AmpliconSuite-pipeline.py GroupedAnalysisAmpSuite.py AmpliconArchitect.py amplicon_classifier.py && \
    AmpliconSuite-pipeline.py --version && \
    cp /home/programs/AmpliconSuite-pipeline-master/docker/paa_default_ncm.conf /home/programs/NGSCheckMate-master/ncm.conf && \
    cp `which cnvkit.py` /home/programs/cnvkit.py && \
    cp /home/programs/AmpliconSuite-pipeline-master/singularity/internal_singularity_*.sh /home/ && \
    chmod a+rx /home/internal_singularity_*.sh && \
    rm -rf /tmp/programs

# set up a user
ARG set_uid
ARG set_gid
RUN if [ "$set_uid" = 0 ] || [ "$set_gid" = 0 ]; then echo "cannot set UID or GID to 0" ; fi
RUN if [ -z "$set_uid" ] || [ -z "$set_gid" ] || [ "$set_uid" = 0 ] || [ "$set_gid" = 0 ]; then groupadd -r -g 65533 aa_user && useradd -r -u 65533 -ms /bin/bash -g 65533 aa_user && echo "using non-custom uid" ; else echo "using custom uid ${set_uid}" && groupadd -r -g $set_gid aa_user && useradd -r -u $set_uid -ms /bin/bash -g $set_gid aa_user ; fi
RUN chmod a+rw /home && \
    mkdir -p /tmp/.config/matplotlib && \
    chmod a+rwx /tmp/.config /tmp/.config/matplotlib
USER aa_user
WORKDIR /home

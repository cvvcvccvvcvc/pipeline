FROM mambaorg/micromamba:latest

RUN micromamba install -y -n base \
      -c conda-forge -c bioconda \
      python=3.11 \
      matplotlib \
      fastqc \
      trimmomatic \
      sra-tools \
      spades \
      bwa \
      samtools \
      bcftools \
      htslib \
      procps-ng \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH
ENV CONDA_PREFIX=/opt/conda

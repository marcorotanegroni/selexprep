# syntax=docker/dockerfile:1
#
# selexprep container image.
#
# Build:   docker build -t selexprep:0.4.8 .
# Run:     docker run --rm selexprep:0.4.8 inspect SRR1234567
#          docker run --rm -v "$PWD":/data selexprep:0.4.8 run /data/accessions.tsv --outdir /data/out
#
# A prebuilt image is on BioContainers, so you may not need to build one:
#   docker run --rm quay.io/biocontainers/selexprep:0.4.8--pyhdfd78af_0 selexprep --help
# (tags: https://quay.io/repository/biocontainers/selexprep?tab=tags; that image
# is linux/amd64 only).
#
# This file installs selexprep from the local source tree (this checkout), so it
# also builds without the selexprep package on PyPI. cutadapt is a declared pip
# dependency, run as a subprocess; no apt package for it is needed.
# cutadapt and dnaio publish manylinux wheels for x86_64 only. On arm64 (Apple
# silicon, Graviton) pip compiles them from source, so the install layer adds
# gcc and libc6-dev for the build and removes them in the same layer.

FROM python:3.12-slim

LABEL org.opencontainers.image.title="selexprep" \
      org.opencontainers.image.description="Accession-first preprocessing for public HT-SELEX with constant-region inference" \
      org.opencontainers.image.source="https://github.com/marcorotanegroni/selexprep" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="0.4.8"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

WORKDIR /build

# Copy only the files the build backend (hatchling) needs to produce the wheel.
# pyproject references README.md (readme) and LICENSE (license-files); the
# package code and bundled catalog CSV live under src/.
COPY pyproject.toml README.md LICENSE ./
COPY src ./src

RUN apt-get update \
    && apt-get install -y --no-install-recommends gcc libc6-dev \
    && python -m pip install --upgrade pip \
    && python -m pip install . \
    && apt-get purge -y gcc libc6-dev \
    && apt-get autoremove -y \
    && rm -rf /var/lib/apt/lists/* /build

# Run as an unprivileged user; default working dir is a writable home.
RUN useradd --create-home --uid 1000 selex
USER selex
WORKDIR /home/selex

ENTRYPOINT ["selexprep"]
CMD ["--help"]

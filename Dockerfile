# syntax=docker/dockerfile:1
FROM python:3.11-slim-bookworm

ARG IGV_VERSION=2.19.9

LABEL org.opencontainers.image.title="vcf2curator" \
      org.opencontainers.image.description="Transform raw bioinformatics pipeline output into Curator-ready tables" \
      org.opencontainers.image.source="https://github.com/ClinSeq/vcf2curator" \
      igv.version="${IGV_VERSION}"

# procps: `ps`, which Nextflow needs to collect task metrics.
# xvfb, xauth: virtual X server so IGV runs without a display (HPC/CI).
# libx*, fontconfig, fonts: needed by Java AWT to render IGV snapshots.
# curl, unzip: download IGV.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       procps xvfb xauth \
       libxrender1 libxtst6 libxi6 libfreetype6 fontconfig fonts-dejavu-core \
       ca-certificates curl unzip \
    && rm -rf /var/lib/apt/lists/*

# IGV with its bundled Java 21. igv.sh is patched to start Java under xvfb-run,
# so it works headless; the build fails if the patch no longer matches igv.sh.
RUN curl -fsSL -o /tmp/igv.zip \
       "https://data.broadinstitute.org/igv/projects/downloads/${IGV_VERSION%.*}/IGV_Linux_${IGV_VERSION}_WithJava.zip" \
    && unzip -q /tmp/igv.zip -d /opt \
    && mv "/opt/IGV_Linux_${IGV_VERSION}" /opt/igv \
    && rm /tmp/igv.zip \
    && sed -i 's|^\(\s*\)java --module-path|\1xvfb-run --auto-servernum --server-num=1 java --module-path|' /opt/igv/igv.sh \
    && test "$(grep -c 'xvfb-run --auto-servernum --server-num=1 java --module-path' /opt/igv/igv.sh)" -eq 2 \
    && ln -s /opt/igv/igv.sh /usr/local/bin/igv.sh

# Python package, installed with the exact versions from uv.lock.
# testdata/ and tests/ are never copied (see also .dockerignore).
COPY --from=ghcr.io/astral-sh/uv:0.12 /uv /usr/local/bin/uv
WORKDIR /app
COPY pyproject.toml uv.lock README.md ./
COPY vcf2curator ./vcf2curator
RUN UV_COMPILE_BYTECODE=1 UV_PYTHON_DOWNLOADS=0 uv sync --locked --no-dev --no-editable --no-cache

ENV PATH="/app/.venv/bin:$PATH" \
    PYTHONUNBUFFERED=1

# No ENTRYPOINT, so Nextflow can run its own `bash -c` command in the container.
CMD ["vcf2curator", "--help"]

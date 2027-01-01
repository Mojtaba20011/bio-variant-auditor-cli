FROM python:3.12-slim

LABEL org.opencontainers.image.title="bio-variant-auditor-cli" \
      org.opencontainers.image.description="Audit-first streaming CLI for VCF QC, multi-sample normalization, BED stratification, and diffing (Research Use Only)." \
      org.opencontainers.image.licenses="MIT"

WORKDIR /app
COPY pyproject.toml LICENSE README.md ./
COPY src/ ./src/
COPY data/fixtures/ ./data/fixtures/

RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir .

ENTRYPOINT ["bva"]
CMD ["--help"]

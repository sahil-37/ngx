# ngx: Python + R environment for the deconvolution benchmark workflow.
#
#   docker build -t ngx:0.1 .
#   docker run --rm -v "$PWD/datasets:/app/datasets:ro" -v "$PWD/data:/app/data" \
#       -v "$PWD/runs:/app/runs" ngx:0.1 snakemake --profile workflow/profiles/local
#
# Data is never baked into the image: mount datasets/ (read-only), data/ and runs/.
FROM mambaorg/micromamba:1.5.10

WORKDIR /app
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
# R + Matrix are only needed for the one-time .rds conversion (rule convert).
RUN micromamba install -y -n base -f /tmp/environment.yml \
 && micromamba install -y -n base -c conda-forge r-base=4.4 r-matrix \
 && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml ./
COPY --chown=$MAMBA_USER:$MAMBA_USER src ./src
COPY --chown=$MAMBA_USER:$MAMBA_USER api ./api
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts ./scripts
COPY --chown=$MAMBA_USER:$MAMBA_USER workflow ./workflow
COPY --chown=$MAMBA_USER:$MAMBA_USER tests ./tests
ARG MAMBA_DOCKERFILE_ACTIVATE=1
# Editable install keeps ngx.paths.ROOT = /app, where the workflow and mounts live.
RUN pip install --no-deps --no-build-isolation -e . \
 && mkdir -p datasets data runs logs

ENV NGX_DATA=/app/data/processed NGX_RUNS=/app/runs PYTHONDONTWRITEBYTECODE=1
EXPOSE 8000
# Default: serve the results API for the newest run (override the command to run the workflow).
CMD ["uvicorn", "api.app:app", "--host", "0.0.0.0", "--port", "8000"]

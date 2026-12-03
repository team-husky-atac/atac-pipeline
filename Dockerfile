FROM mambaorg/micromamba:2.0.5-ubuntu20.04

# Copy the env file in, owned by image's non-root user
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/env.yaml

# Install every pipeline tool from the env file then procps-ng, then clean up
RUN micromamba install -y -n base -f /tmp/env.yaml && \
    micromamba install -y -n base -c conda-forge procps-ng=4.0.6 && \
    micromamba clean --all --yes

    # Put the env's tools on PATH even if the image's entrypoint is bypassed
    ENV PATH="/opt/conda/bin:$PATH"
    
FROM mambaorg/micromamba:1.5.8

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER . /app
WORKDIR /app
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN pip install --no-cache-dir ".[app]"

EXPOSE 8501
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
CMD ["refcons", "--help"]

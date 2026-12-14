# Container for reproducing every analysis in the LNP database paper.
#
#   docker build -t lnpdb:1.0.0 -f repro/Dockerfile .
#   docker run --rm -v "$PWD/out:/out" lnpdb:1.0.0 \
#       python analysis/reviewer_round/reviewer_response_analyses.py /data/lnp.db
#
# The database itself is not baked into the image; mount it at /data/lnp.db.
FROM condaforge/miniforge3:24.9.2-0

LABEL org.opencontainers.image.title="LNP database analysis environment"
LABEL org.opencontainers.image.version="1.0.0"
LABEL org.opencontainers.image.licenses="MIT AND CC-BY-4.0"

WORKDIR /work
COPY repro/environment.yml /tmp/environment.yml
RUN mamba env create -f /tmp/environment.yml && mamba clean -afy
SHELL ["conda", "run", "-n", "lnpdb", "/bin/bash", "-c"]
ENV PATH=/opt/conda/envs/lnpdb/bin:$PATH

# single-threaded by default: these analyses are small and thread explosion on
# a shared machine is the common failure mode
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

COPY . /work
RUN python -c "import rdkit, pandas, numpy, scipy, statsmodels, matplotlib; \
    from rdkit import Chem; \
    print('rdkit', rdkit.__version__, '| statsmodels', statsmodels.__version__)"
CMD ["python", "-c", "print('mount the database at /data/lnp.db and pass a script')"]

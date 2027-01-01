FROM mambaorg/micromamba:2.0.5

USER root
WORKDIR /app

COPY environment.yml requirements.txt ./

# Create R/Bioconductor environment + Python 3.12 runtime in one Linux container
RUN micromamba create -y -n microbiome-r -f environment.yml && \
    micromamba create -y -n microbiome-py python=3.12 pip && \
    micromamba run -n microbiome-py pip install --no-cache-dir -r requirements.txt && \
    micromamba clean --all --yes

COPY config/ config/
COPY src/ src/
COPY tests/ tests/
COPY examples/ examples/
COPY docs/ docs/
COPY README.md LICENSE ./

ENV R_CONDA_ENV=microbiome-r \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PATH="/opt/conda/envs/microbiome-py/bin:/opt/conda/envs/microbiome-r/bin:${PATH}"

ENTRYPOINT ["python", "src/run_pipeline.py"]
CMD ["--mode", "generic", "--config", "examples/synthetic_cohort/config.yaml", "--out-dir", "results/demo_generic_audit"]

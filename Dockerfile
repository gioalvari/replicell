# Replicell with R, edgeR and the browser app.
FROM node:22-slim AS ui
WORKDIR /src/workbench
COPY workbench/package.json workbench/package-lock.json ./
RUN npm ci
COPY workbench ./
RUN npm run build

FROM ghcr.io/astral-sh/uv:python3.12-bookworm-slim AS py
WORKDIR /src
ENV UV_LINK_MODE=copy UV_PYTHON_DOWNLOADS=never
COPY pyproject.toml uv.lock README.md LICENSE ./
COPY src ./src
COPY stats ./stats
COPY --from=ui /src/workbench/dist ./workbench/dist
RUN uv export --locked --no-dev --extra anndata --no-emit-project -o /tmp/req.txt -q \
 && uv build --wheel -o /tmp/dist \
 && uv venv /opt/replicell \
 && uv pip install -q --python /opt/replicell/bin/python --require-hashes -r /tmp/req.txt \
 && uv pip install -q --python /opt/replicell/bin/python --no-deps /tmp/dist/*.whl

FROM mambaorg/micromamba:2.10.0-ubuntu24.04 AS r
USER root
COPY stats/environment.yml /tmp/environment.yml
RUN micromamba create -y -p /opt/r -f /tmp/environment.yml && micromamba clean -ay

FROM python:3.12-slim-bookworm
COPY --from=r /opt/r /opt/r
COPY --from=py /opt/replicell /opt/replicell
ENV PATH=/opt/replicell/bin:/usr/local/bin:/usr/bin:/bin \
    REPLICELL_RSCRIPT=/opt/r/bin/Rscript
RUN useradd --create-home --uid 1000 replicell \
 && install -d -m 700 -o replicell -g replicell /workspace
USER replicell
WORKDIR /home/replicell
VOLUME /workspace
EXPOSE 8765
# Listens on all container interfaces; publish it on 127.0.0.1 only.
ENTRYPOINT ["python", "-m", "replicell.workbench", "--bind", "0.0.0.0", "--workspace", "/workspace"]

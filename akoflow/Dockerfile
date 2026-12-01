# syntax=docker/dockerfile:1
#
# Imagem única do workflow granular no AkôFlow.
#
# CONTEXTO DE BUILD = raiz deste repositório (a que tem `workflow/` e `akoflow/`):
#
#   docker build -f akoflow/Dockerfile \
#     --build-arg PTM_GIT_COMMIT=$(git rev-parse HEAD) \
#     --build-arg PTM_GIT_BRANCH=$(git rev-parse --abbrev-ref HEAD) \
#     --build-arg PTM_GIT_DIRTY=$(test -z "$(git status --porcelain)" && echo false || echo true) \
#     -t phylotreeminer-akoflow:$(git rev-parse --short HEAD) .
#
# A imagem não leva `.git`: sem os três `--build-arg`, o manifesto de cada execução sai com
# `git: null` e não diz de qual commit veio (IN-09).
#
# `akoflow/receita/` é cópia literal da receita pinada da raiz do PhyloTreeMiner
# (environment.yml + requirements*.txt): a versão da ferramenta faz parte do resultado (DEC-044).
#
# Sem ENTRYPOINT: o AkôFlow define o comando de cada atividade, e no SLURM o
# `apptainer exec` ignora o ENTRYPOINT. Tudo o que a atividade precisa vem de ENV.
FROM mambaorg/micromamba:1.5.10-jammy

USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends build-essential \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# MAFFT 7.526, IQ-TREE 3.1.3, RAxML-NG 2.0.2, FastTree 2.2.0, MrBayes 3.2.7, Clustal Omega 1.2.4
COPY --chown=$MAMBA_USER:$MAMBA_USER akoflow/receita/ /tmp/receita/
RUN micromamba install -y -n base -f /tmp/receita/environment.yml && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH

WORKDIR /app/BioComp_UFF
COPY --chown=$MAMBA_USER:$MAMBA_USER workflow/ /app/BioComp_UFF/workflow/
COPY --chown=$MAMBA_USER:$MAMBA_USER akoflow/conferir_ferramentas.py /app/BioComp_UFF/akoflow/
COPY --chown=$MAMBA_USER:$MAMBA_USER akoflow/config/ /app/config/
COPY --chown=$MAMBA_USER:$MAMBA_USER akoflow/data/ /app/data/
ENV PYTHONPATH=/app/BioComp_UFF MPLBACKEND=Agg

RUN python /app/BioComp_UFF/akoflow/conferir_ferramentas.py

# Runtime local: o daemon cria o workspace como root no host (docs/akoflow/08). No Apptainer
# a atividade roda com o uid de quem submete e a imagem é só leitura; por isso /app fica legível
# a todos e nada é gravado fora do diretório de trabalho.
USER root
ARG PTM_GIT_COMMIT=""
ARG PTM_GIT_BRANCH=""
ARG PTM_GIT_DIRTY=""
RUN python -c "import json, sys; c, b, d = sys.argv[1:]; \
json.dump({'commit': c or None, 'branch': b or None, 'dirty': {'true': True, 'false': False}.get(d)}, \
open('/app/BioComp_UFF/ORIGEM_GIT.json', 'w'))" "$PTM_GIT_COMMIT" "$PTM_GIT_BRANCH" "$PTM_GIT_DIRTY"
RUN chmod -R a+rX /app /opt/conda
WORKDIR /work

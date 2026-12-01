"""
Registra um workflow no AkôFlow local, planeja (HEFT), executa e coleta o que o servidor gravou.

Fluxo da API (docs/akoflow/07 §2.7-2.9, 2.18, medido em 08): ambiente -> escopo -> topologia ->
definição do workflow -> sessão de planejamento HEFT -> candidato selecionado -> POST
/execution-runs/ com o *bundle* (run + plano + workflow + recursos + escopo + topologia + runtimes).
O corpo só com `run` falha com `FOREIGN KEY constraint failed` (08 §problemas).

Uso::

    export AKOFLOW_API_URL=http://127.0.0.1:8080/akoflow-api AKOFLOW_API_TOKEN=...
    python akoflow/rodar_akoflow.py --yaml zika21.yaml --ambiente akoflow/environment.local.yaml \\
        --id zika21-r1 --coleta /tmp/coleta/zika21-r1
"""
import argparse
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

import yaml

API = os.environ.get("AKOFLOW_API_URL", "http://127.0.0.1:8080/akoflow-api").rstrip("/")
TOKEN = os.environ["AKOFLOW_API_TOKEN"]


def chamar(metodo, caminho, corpo=None, tipo="application/json", tolerar=()):
    dados = None
    if corpo is not None:
        dados = corpo if isinstance(corpo, bytes) else json.dumps(corpo).encode()
    req = urllib.request.Request(f"{API}/{caminho.lstrip('/')}", data=dados, method=metodo,
                                 headers={"Authorization": f"Bearer {TOKEN}", "Content-Type": tipo})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            texto = r.read().decode()
    except urllib.error.HTTPError as e:
        texto = e.read().decode()
        if e.code in tolerar:
            return {"_http": e.code, "_corpo": texto}
        raise SystemExit(f"{metodo} {caminho} -> HTTP {e.code}: {texto[:600]}")
    if not texto.strip():
        return {}
    try:
        return json.loads(texto)
    except ValueError:  # alguns endpoints de proveniência devolvem texto
        return {"_texto": texto}


def registrar_ambiente(arq):
    with open(arq, "rb") as fh:
        bruto = fh.read()
    amb = yaml.safe_load(bruto)
    ver = amb["version"]["id"]
    r = chamar("POST", "environments/", bruto, "application/yaml", tolerar=(409, 422, 500))
    escopo = {"id": f"{amb['environment']['id']}-scope", "name": "escopo local", "environmentVersionIds": [ver]}
    chamar("POST", "execution-scopes/", escopo, tolerar=(409, 422, 500))
    topo = {"id": f"{amb['environment']['id']}-topology", "name": "topologia local", "version": 1,
            "executionScopeId": escopo["id"], "links": []}
    chamar("POST", "network-topologies/", topo, tolerar=(409, 422, 500))
    return amb, escopo["id"], topo["id"]


# Proveniência por run no SQL do daemon (v1.0.37; as rotas lineage/entities da v1.0.11 saíram).
# tabela -> (filtro do run, junção); o daemon recusa algumas colunas (`metadata`, credenciais).
CONSULTAS_DO_RUN = {
    "task_executions": ("x.execution_run_id = :run", ""),
    "activity_lifecycle_events": ("t.execution_run_id = :run", "JOIN task_executions t ON x.task_execution_id = t.id"),
    "activity_metric_samples": ("x.execution_run_id = :run", ""),
    "activity_workspaces": ("x.execution_run_id = :run", ""),
    "workspace_leases": ("x.execution_run_id = :run", ""),
    "data_object_instances": ("x.execution_run_id = :run", ""),
    "data_transfer_observations": ("x.execution_run_id = :run", ""),
    "transfer_runs": ("x.execution_run_id = :run", ""),
    "schedule_plan_assignments": ("r.id = :run", "JOIN execution_runs r ON x.schedule_plan_id = r.schedule_plan_id"),
}


def exportar_sql(run_id, destino):
    os.makedirs(destino, exist_ok=True)
    esquema = {t["name"]: [c["name"] for c in t["columns"]]
               for t in chamar("GET", "provenance/sql/schema/")["items"]}
    for tabela, (filtro, juncao) in CONSULTAS_DO_RUN.items():
        colunas, linhas = list(esquema.get(tabela, [])), []
        while colunas:
            consulta = (f"SELECT {', '.join('x.' + c for c in colunas)} FROM {tabela} x {juncao} "
                        f"WHERE {filtro}")
            r = chamar("POST", "provenance/sql/", {"sql": consulta, "parameters": {"run": run_id},
                                                   "page": 1, "pageSize": 200}, tolerar=(400,))
            proibida = re.search(rf"access to {tabela}\.(\w+) is prohibited", r.get("_corpo", ""))
            if proibida:
                colunas.remove(proibida.group(1))
                continue
            if "_http" in r:
                print(f"[coleta sql {tabela}] {r['_corpo'][:300]}", file=sys.stderr)
                break
            linhas, pagina = r.get("items", []), 1
            while r.get("truncated") or len(r.get("items", [])) == 200:
                pagina += 1
                r = chamar("POST", "provenance/sql/", {"sql": consulta, "parameters": {"run": run_id},
                                                       "page": pagina, "pageSize": 200})
                linhas += r.get("items", [])
            break
        with open(os.path.join(destino, f"{tabela}.json"), "w") as fh:
            json.dump(linhas, fh, indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--yaml")
    ap.add_argument("--ambiente")
    ap.add_argument("--id", required=True, help="id do run (único)")
    ap.add_argument("--coleta", required=True)
    ap.add_argument("--coletar", action="store_true", help="não submete: só espera o run `--id` já criado e coleta")
    ap.add_argument("--espera-max", type=int, default=7200)
    a = ap.parse_args()
    os.makedirs(a.coleta, exist_ok=True)
    plano = {}
    if not a.coletar:
        amb, escopo, topo = registrar_ambiente(a.ambiente)
        env_id = amb["environment"]["id"]
        with open(a.yaml, "rb") as fh:
            definicao = yaml.safe_load(fh)
        # O nome leva o hash do conteúdo: o AkôFlow reaproveita a definição pelo nome, e um
        # `.yaml` alterado com o mesmo nome rodaria a versão antiga sem aviso.
        definicao["name"] = f"{definicao['name']}-{hashlib.sha256(open(a.yaml, 'rb').read()).hexdigest()[:8]}"
        yaml_bruto = yaml.safe_dump(definicao, sort_keys=False, allow_unicode=True).encode()
        wf = chamar("POST", "workflow-definitions/", yaml_bruto, "application/yaml", tolerar=(409, 422, 500))
        if "_http" in wf:  # mesmo conteúdo já registrado (409 na v1.0.37; 422/500 na v1.0.11): reexecução
            wf = chamar("GET", f"workflow-definitions/{definicao['name']}/")
        wv = wf["version"]["id"]
        ps = f"{a.id}-plan"
        chamar("POST", "planning-sessions/", {"id": ps, "workflowVersionId": wv, "executionScopeId": escopo,
               "networkTopologyId": topo, "algorithms": [{"id": "heft", "configuration": {}}],
               "deadlineSeconds": 0, "budget": 0})
        for _ in range(120):
            s = chamar("GET", f"planning-sessions/{ps}/")
            if s["session"]["status"] in ("completed", "failed"):
                break
            time.sleep(1)
        cands = chamar("GET", f"planning-sessions/{ps}/candidates/")
        if not cands:
            raise SystemExit(f"sem candidato de plano: {s}")
        plano = chamar("POST", f"planning-sessions/{ps}/candidates/{cands[0]['id']}/select/")
        bundle = {"run": {"id": a.id, "schedulePlanId": plano["id"], "mode": "real", "status": "created"},
                  "plan": plano, "workflow": wf["version"],
                  "resources": chamar("GET", f"environments/{env_id}/")["resources"],
                  "executionScope": chamar("GET", f"execution-scopes/{escopo}/"),
                  "networkTopology": chamar("GET", f"network-topologies/{topo}/"),
                  "runtimes": chamar("GET", f"environments/{env_id}/")["runtimes"],
                  "runtimeBindings": chamar("GET", f"environments/{env_id}/").get("resourceRuntimeBindings", [])}
        chamar("POST", "execution-runs/", bundle)
    t0 = time.time()
    while time.time() - t0 < a.espera_max:
        r = chamar("GET", f"execution-runs/{a.id}/", tolerar=(404,))
        if "run" in r and r["run"]["status"] in ("completed", "failed", "cancelled"):
            break
        time.sleep(2)
    fim = time.time() - t0
    r = chamar("GET", f"execution-runs/{a.id}/")
    json.dump(r, open(os.path.join(a.coleta, "run.json"), "w"), indent=1)
    json.dump(plano, open(os.path.join(a.coleta, "plano.json"), "w"), indent=1)
    try:
        json.dump(chamar("GET", "audit-events/?limit=200"),
                  open(os.path.join(a.coleta, "auditoria.json"), "w"), indent=1)
    except (SystemExit, OSError) as e:
        print(f"[coleta auditoria] {e}", file=sys.stderr)
    exportar_sql(a.id, os.path.join(a.coleta, "sql"))
    print(f"{a.id}: {r['run']['status']} em {fim:.1f} s (relógio de parede, inclui o polling)")
    if r["run"].get("failureReason"):
        print("falha:", r["run"]["failureReason"][:500])
    return 0 if r["run"]["status"] == "completed" else 1


if __name__ == "__main__":
    sys.exit(main())

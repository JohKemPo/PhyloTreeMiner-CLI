"""Calcula a próxima versão a partir dos títulos `Tipo | descrição` desde a última tag `vX.Y.Z`.

Feat sobe o minor; Fix, Chore, Infra, Data e Sinc sobem o patch; Doc e o resto não geram release.
`Tipo!` no título ou um rodapé `BREAKING CHANGE:` no início de linha sobe o major.
"""
import os
import re
import subprocess
import sys

NIVEL = {"feat": 2, "fix": 1, "chore": 1, "infra": 1, "data": 1, "sinc": 1}
SECAO = {2: "Features", 1: "Fixes and maintenance"}
TAG = re.compile(r"^v(\d+)\.(\d+)\.(\d+)$")


def _git(*args):
    return subprocess.run(["git", *args], check=True, capture_output=True, text=True).stdout


def ultima_tag():
    for tag in _git("tag", "--merged", "HEAD", "--sort=-v:refname").split():
        if TAG.match(tag):
            return tag
    return None


def commits_desde(tag):
    faixa = f"{tag}..HEAD" if tag else "HEAD"
    bruto = _git("log", "--no-merges", "--format=%h%x1f%s%x1f%b%x1e", faixa)
    return [c.strip("\n").split("\x1f") for c in bruto.split("\x1e") if c.strip()]


def nivel(titulo, corpo):
    prefixo = titulo.split("|", 1)[0] if "|" in titulo else ""
    tipos = re.findall(r"([A-Za-z]+)(!?)", prefixo)
    if any(excl for _, excl in tipos) or re.search(r"(?m)^BREAKING CHANGE:", corpo):
        return 3
    return max((NIVEL.get(t.lower(), 0) for t, _ in tipos), default=0)


def proxima(tag, maior):
    x, y, z = map(int, TAG.match(tag).groups()) if tag else (0, 0, 0)
    if maior == 3:
        return f"v{x + 1}.0.0"
    if maior == 2:
        return f"v{x}.{y + 1}.0"
    return f"v{x}.{y}.{z + 1}"


def notas(classificados):
    linhas = []
    for n, rotulo in [(3, "Breaking changes"), *SECAO.items()]:
        itens = [f"- {t} ({h})" for h, t, c in classificados if c == n]
        if itens:
            linhas += [f"## {rotulo}", "", *itens, ""]
    return "\n".join(linhas)


def main():
    tag = ultima_tag()
    classificados = [(h, t, nivel(t, b)) for h, t, b in commits_desde(tag)]
    maior = max((c for _, _, c in classificados), default=0)
    saida = os.environ.get("GITHUB_OUTPUT")
    versao = proxima(tag, maior) if maior else ""
    if versao:
        with open("release_notes.md", "w", encoding="utf-8") as fh:
            fh.write(notas(classificados))
    print(f"anterior={tag or '-'} proxima={versao or '-'}", file=sys.stderr)
    if saida:
        with open(saida, "a", encoding="utf-8") as fh:
            fh.write(f"version={versao}\n")


if __name__ == "__main__":
    main()

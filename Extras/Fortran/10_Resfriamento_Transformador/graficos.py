"""
graficos.py

Figura do resfriamento do transformador (regressão + RK4 + integração).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    resfriamento.png   temperatura por RK4 (h = 1 min) e solução exata na primeira hora

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 10_Resfriamento_Transformador):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt

PASTA_DE_SAIDA = "outputs"
# Cores na mesma ordem em todas as figuras do repositório (a cor segue a grandeza ou o método)
CORES = ["#257de0", "#f47230", "#00b894", "#6c5ce7"]
ESPESSURA_LINHA = 2.0


def ler_colunas(caminho):
    """Lê um arquivo de números separados por espaços e devolve uma lista por coluna.

    Linhas vazias e linhas que começam com '#' são ignoradas.
    """
    colunas = []
    with open(caminho, encoding="utf-8") as arquivo:
        # Uma linha do arquivo por vez
        for linha in arquivo:
            linha = linha.strip()
            # Pula linhas vazias e linhas de comentário do arquivo
            if not linha or linha.startswith("#"):
                continue
            valores = [float(valor.replace("D", "E")) for valor in linha.split()]
            # Primeira linha de dados: cria uma lista vazia para cada coluna
            if not colunas:
                colunas = [[] for _ in valores]
            # Distribui cada valor na sua coluna
            for coluna, valor in zip(colunas, valores):
                coluna.append(valor)
    return colunas


def salvar(figura, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(PASTA_DE_SAIDA, nome_arquivo), dpi=150)
    plt.close(figura)


TEMPERATURA_AMBIENTE = 25.0       # T_infinito [°C], o mesmo do transformador.f90


def figura_resfriamento():
    """Temperatura do transformador: RK4 sobre a solução exata."""
    tempo, rk4, exata = ler_colunas(os.path.join(PASTA_DE_SAIDA, "resfriamento.dat"))
    figura, ax = plt.subplots(figsize=(8, 5))
    ax.plot(tempo, exata, color="black", linewidth=ESPESSURA_LINHA, label="exata")
    ax.plot(tempo[::3], rk4[::3], "o", color=CORES[0], markersize=6, label="RK4 ($h$ = 1 min)")
    ax.fill_between(tempo, exata, TEMPERATURA_AMBIENTE, color=CORES[1], alpha=0.15,
                    label=r"área entre $T$ e $T_\infty$ (proporcional à energia liberada)")
    ax.set_xlabel("$t$ [min]")
    ax.set_ylabel("$T$ [°C]")
    ax.set_title("Transformador desligado: resfriamento na primeira hora")
    ax.grid(True, alpha=0.3)
    ax.legend()
    salvar(figura, "resfriamento.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_resfriamento()
    print("Figura salva em outputs/resfriamento.png")

"""
graficos.py

Figura da temperatura na placa (método de Liebmann).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    placa.png   isotermas da placa com a lateral direita a 0 °C e com a lateral direita isolada

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 09_Liebmann_Placa_Laplace):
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



def ler_malha(caminho):
    """Lê x, y, T e monta as matrizes X, Y, T (uma linha da matriz por valor de y)."""
    x, y, temperatura = ler_colunas(caminho)
    n_lado = int(round(len(x) ** 0.5))           # malha quadrada: n_lado x n_lado nós
    X = [x[j * n_lado:(j + 1) * n_lado] for j in range(n_lado)]
    Y = [y[j * n_lado:(j + 1) * n_lado] for j in range(n_lado)]
    T = [temperatura[j * n_lado:(j + 1) * n_lado] for j in range(n_lado)]
    return X, Y, T


def figura_placa():
    """Isotermas dos dois casos lado a lado, na mesma escala de cores."""
    figura, eixos = plt.subplots(1, 2, figsize=(11, 4.8))
    niveis = [5 * k for k in range(21)]          # 0, 5, ..., 100 °C
    casos = [("placa_dirichlet.dat", "(a) Direita a 0 °C (Dirichlet)"),
             ("placa_neumann.dat", "(b) Direita isolada (Neumann)")]
    # Um mapa de temperatura por caso (Dirichlet e Neumann)
    for ax, (arquivo, titulo) in zip(eixos, casos):
        X, Y, T = ler_malha(os.path.join(PASTA_DE_SAIDA, arquivo))
        preenchido = ax.contourf(X, Y, T, levels=niveis, cmap="inferno")
        linhas = ax.contour(X, Y, T, levels=[10, 25, 50, 75], colors="white", linewidths=0.8)
        ax.clabel(linhas, fmt="%d °C", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ [m]")
        ax.set_ylabel("$y$ [m]")
        ax.set_title(titulo)
    figura.colorbar(preenchido, ax=eixos, label="$T$ [°C]", shrink=0.9)
    figura.savefig(os.path.join(PASTA_DE_SAIDA, "placa.png"), dpi=150, bbox_inches="tight")
    plt.close(figura)


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_placa()
    print("Figura salva em outputs/placa.png")

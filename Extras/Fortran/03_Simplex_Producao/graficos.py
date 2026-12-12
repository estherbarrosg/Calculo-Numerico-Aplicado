"""
graficos.py

Figura do SIMPLEX (plano de produção): região viável e caminho do método.

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    regiao_viavel.png   restrições, região viável, reta de lucro ótimo e vértices visitados

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 03_Simplex_Producao):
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


# Mesmas restrições do simplex.f90: a1*x1 + a2*x2 <= b
RESTRICOES = [
    (7.0, 11.0, 77.0, "gás bruto: $7x_1 + 11x_2 \\leq 77$"),
    (10.0, 8.0, 80.0, "horas: $10x_1 + 8x_2 \\leq 80$"),
    (1.0, 0.0, 9.0, "armazenamento: $x_1 \\leq 9$"),
    (0.0, 1.0, 6.0, "armazenamento: $x_2 \\leq 6$"),
]
LUCRO = (150.0, 175.0)            # Z = 150 x1 + 175 x2
X1_MAXIMO = 10.0                  # janela do gráfico


def figura_regiao_viavel():
    """Retas das restrições, região viável, reta Z = Z* e o caminho do SIMPLEX."""
    iteracoes, x1_vertices, x2_vertices, lucros = ler_colunas(
        os.path.join(PASTA_DE_SAIDA, "caminho_simplex.dat"))
    figura, ax = plt.subplots(figsize=(8, 6))

    # região viável: vértices visitados mais o vértice (8; 0), em ordem anti-horária
    poligono_x = [0.0, 8.0, x1_vertices[-1], x1_vertices[2], 0.0]
    poligono_y = [0.0, 0.0, x2_vertices[-1], x2_vertices[2], 6.0]
    ax.fill(poligono_x, poligono_y, color=CORES[2], alpha=0.25, label="região viável")

    # retas das restrições
    x1_reta = [X1_MAXIMO * k / 100 for k in range(101)]
    estilos = ["-", "--", "-.", ":"]
    # Uma reta por restrição, com o estilo de linha correspondente
    for (a1, a2, b, nome), estilo in zip(RESTRICOES, estilos):
        if a2 == 0.0:                                   # reta vertical x1 = b/a1
            ax.axvline(b / a1, color="gray", linestyle=estilo, label=nome)
        else:
            ax.plot(x1_reta, [(b - a1 * x) / a2 for x in x1_reta], color="gray",
                    linestyle=estilo, label=nome)

    # reta de lucro máximo: 150 x1 + 175 x2 = Z*
    lucro_otimo = lucros[-1]
    ax.plot(x1_reta, [(lucro_otimo - LUCRO[0] * x) / LUCRO[1] for x in x1_reta], color=CORES[1],
            linewidth=ESPESSURA_LINHA, label=f"$Z = {lucro_otimo:.1f}$ (lucro máximo)".replace(".", "{,}"))

    # caminho do SIMPLEX de vértice em vértice
    ax.plot(x1_vertices, x2_vertices, "o-", color=CORES[0], linewidth=ESPESSURA_LINHA,
            markersize=7, label="caminho do SIMPLEX")
    # Anota cada vértice visitado pelo SIMPLEX com o lucro Z
    for k, x, y, z in zip(iteracoes, x1_vertices, x2_vertices, lucros):
        ax.annotate(f"it. {int(k)}: Z = {z:.0f}", (x, y), textcoords="offset points", xytext=(8, 6))

    ax.set_xlim(0, X1_MAXIMO)
    ax.set_ylim(0, 9)
    ax.set_xlabel("$x_1$: gás regular [t]")
    ax.set_ylabel("$x_2$: gás premium [t]")
    ax.set_title("SIMPLEX: de vértice em vértice até o lucro máximo")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)
    salvar(figura, "regiao_viavel.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_regiao_viavel()
    print("Figura salva em outputs/regiao_viavel.png")

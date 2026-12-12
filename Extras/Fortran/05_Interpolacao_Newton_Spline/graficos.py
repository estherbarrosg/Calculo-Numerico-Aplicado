"""
graficos.py

Figura da interpolação de Newton e da spline cúbica natural.

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    interpolacao.png   (a) ln x e os polinômios de Newton de grau 1, 2 e 3; (b) spline cúbica natural

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 05_Interpolacao_Newton_Spline):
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


X_NEWTON = [1.0, 4.0, 6.0, 5.0]                  # mesmos pontos do newton_diferencas.f90
X_SPLINE = [3.0, 4.5, 7.0, 9.0]                  # mesmos pontos do spline_cubica.f90
Y_SPLINE = [2.5, 1.0, 2.5, 0.5]


def figura_interpolacao():
    """Polinômios de Newton de grau crescente (a) e a spline natural (b)."""
    x, ln_x, grau1, grau2, grau3 = ler_colunas(os.path.join(PASTA_DE_SAIDA, "curvas_newton.dat"))
    x_spline, s = ler_colunas(os.path.join(PASTA_DE_SAIDA, "curva_spline.dat"))
    import math
    figura, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.plot(x, ln_x, color="black", linewidth=ESPESSURA_LINHA, label=r"$\ln x$ (exata)")
    # Uma curva por grau do polinômio de Newton
    for curva, cor, nome in zip([grau1, grau2, grau3], CORES, ["grau 1", "grau 2", "grau 3"]):
        ax1.plot(x, curva, color=cor, linewidth=1.5, linestyle="--", label=nome)
    ax1.plot(X_NEWTON, [math.log(v) for v in X_NEWTON], "ko", label="pontos tabelados")
    ax1.axvline(2.0, color="gray", linestyle=":", alpha=0.8)
    ax1.set_xlabel("$x$")
    ax1.set_ylabel("$f(x)$")
    ax1.set_title(r"(a) Newton: estimativa de $\ln 2$ melhora com o grau")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(x_spline, s, color=CORES[0], linewidth=ESPESSURA_LINHA, label="spline cúbica natural")
    ax2.plot(X_SPLINE, Y_SPLINE, "ko", label="pontos dados")
    ax2.set_xlabel("$x$")
    ax2.set_ylabel("$s(x)$")
    ax2.set_title("(b) Spline: curva suave que passa por todos os pontos")
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    salvar(figura, "interpolacao.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_interpolacao()
    print("Figura salva em outputs/interpolacao.png")

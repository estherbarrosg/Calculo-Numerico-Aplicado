"""
graficos.py

Figura da razão áurea em Fortran (espessura ótima de isolamento).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    convergencia.png   largura do intervalo b - a por iteração (escala logarítmica)

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 01_Razao_Aurea_Isolamento):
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


TAU = (5 ** 0.5 - 1) / 2          # razão áurea: o intervalo encolhe por este fator a cada iteração
LARGURA_INICIAL = 0.12            # b - a no início [m] (intervalo [0; 0,12] m)


def figura_convergencia():
    """Largura do intervalo b - a em cada iteração, com a reta teórica tau^k."""
    iteracoes, larguras = ler_colunas(os.path.join(PASTA_DE_SAIDA, "convergencia.dat"))
    teorica = [LARGURA_INICIAL * TAU ** k for k in iteracoes]
    figura, ax = plt.subplots(figsize=(8, 5))
    ax.semilogy(iteracoes, larguras, "o", color=CORES[0], label="programa em Fortran")
    ax.semilogy(iteracoes, teorica, color=CORES[1], linewidth=ESPESSURA_LINHA,
                label=r"teoria: $0{,}12\,\tau^k$, com $\tau = 0{,}618$")
    ax.set_xlabel("iteração $k$")
    ax.set_ylabel("largura do intervalo $b - a$ [m]")
    ax.set_title("Razão áurea: o intervalo encolhe pelo mesmo fator a cada iteração")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    salvar(figura, "convergencia.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_convergencia()
    print("Figura salva em outputs/convergencia.png")

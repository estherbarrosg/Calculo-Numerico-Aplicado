"""
graficos.py

Figura da integração numérica (trapézio e Simpson).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    integracao.png   (a) erro x passo em escala log-log; (b) potência do painel e área (energia)

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 06_Integracao_Trapezio_Simpson):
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



def figura_integracao():
    """Ordem de convergência (a) e energia do painel solar como área sob P(t) (b)."""
    passos, erro_trapezio, erro_simpson = ler_colunas(os.path.join(PASTA_DE_SAIDA, "refinamento.dat"))
    hora, potencia = ler_colunas(os.path.join("inputs", "painel.dat"))
    figura, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.loglog(passos, erro_trapezio, "o-", color=CORES[0], linewidth=ESPESSURA_LINHA, label="trapézio")
    ax1.loglog(passos, erro_simpson, "s-", color=CORES[1], linewidth=ESPESSURA_LINHA, label="Simpson 1/3")
    # retas de referência com inclinação 2 e 4 (deslocadas para baixo, para não cobrir os dados)
    ax1.loglog(passos, [0.3 * erro_trapezio[0] * (h / passos[0]) ** 2 for h in passos], ":",
               color=CORES[0], label="referência: inclinação 2")
    ax1.loglog(passos, [0.3 * erro_simpson[0] * (h / passos[0]) ** 4 for h in passos], ":",
               color=CORES[1], label="referência: inclinação 4")
    ax1.set_xlabel("passo $h$")
    ax1.set_ylabel(r"erro em $\int_0^\pi \sin x\,dx = 2$")
    ax1.set_title("(a) Ordem: trapézio 2, Simpson 4")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend()

    ax2.fill_between(hora, potencia, color=CORES[2], alpha=0.3, label="área = energia")
    ax2.plot(hora, potencia, "o-", color=CORES[2], linewidth=ESPESSURA_LINHA, label="potência medida")
    ax2.set_xlabel("hora do dia [h]")
    ax2.set_ylabel("potência [W]")
    ax2.set_title("(b) Painel solar: energia = integral de $P(t)$")
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    salvar(figura, "integracao.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_integracao()
    print("Figura salva em outputs/integracao.png")

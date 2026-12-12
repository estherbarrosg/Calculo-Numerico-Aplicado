"""
graficos.py

Figuras do RK4 para o sistema massa-mola-amortecedor.

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    oscilador.png   (a) x(t) por RK4 e exato; (b) retrato de fase (x, v); (c) energia mecânica

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 08_RK4_Sistema_Massa_Mola):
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



def figura_oscilador():
    """Posição ao longo do tempo, retrato de fase e decaimento da energia."""
    tempo, posicao, velocidade, posicao_exata, energia = ler_colunas(
        os.path.join(PASTA_DE_SAIDA, "trajetoria.dat"))
    figura, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14, 4.3))

    ax1.plot(tempo, posicao_exata, color="black", linewidth=ESPESSURA_LINHA, label="exata")
    ax1.plot(tempo[::3], posicao[::3], "o", color=CORES[0], markersize=4, label="RK4 ($h$ = 0,1 s)")
    ax1.set_xlabel("$t$ [s]")
    ax1.set_ylabel("$x$ [m]")
    ax1.set_title("(a) Oscilação amortecida")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(posicao, velocidade, color=CORES[1], linewidth=ESPESSURA_LINHA)
    ax2.plot(posicao[0], velocidade[0], "ko", label="início ($x_0$, 0)")
    ax2.set_xlabel("$x$ [m]")
    ax2.set_ylabel("$v$ [m/s]")
    ax2.set_title("(b) Retrato de fase: espiral para a origem")
    ax2.grid(True, alpha=0.3)
    ax2.legend()

    ax3.semilogy(tempo, energia, color=CORES[2], linewidth=ESPESSURA_LINHA)
    ax3.set_xlabel("$t$ [s]")
    ax3.set_ylabel("energia mecânica [J]")
    ax3.set_title("(c) Energia dissipada pelo amortecedor")
    ax3.grid(True, which="both", alpha=0.3)
    salvar(figura, "oscilador.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_oscilador()
    print("Figura salva em outputs/oscilador.png")

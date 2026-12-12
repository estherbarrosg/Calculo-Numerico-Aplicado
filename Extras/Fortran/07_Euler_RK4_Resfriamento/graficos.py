"""
graficos.py

Figura de Euler x RK4 no resfriamento de Newton.

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    euler_rk4.png   temperatura por Euler, por RK4 (h = 5 s) e solução exata

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 07_Euler_RK4_Resfriamento):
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



def figura_euler_rk4():
    """Euler, RK4 e solução exata com o mesmo passo h = 5 s."""
    tempo, euler, rk4, exata = ler_colunas(os.path.join(PASTA_DE_SAIDA, "curvas_h5.dat"))
    figura, ax = plt.subplots(figsize=(8, 5))
    ax.plot(tempo, exata, color="black", linewidth=ESPESSURA_LINHA, label="exata")
    ax.plot(tempo, euler, "s--", color=CORES[1], linewidth=1.5, label="Euler ($h$ = 5 s)")
    ax.plot(tempo, rk4, "o", color=CORES[0], markersize=8, markerfacecolor="none", markeredgewidth=2,
            label="RK4 ($h$ = 5 s)")
    ax.set_xlabel("$t$ [s]")
    ax.set_ylabel("$T$ [°C]")
    ax.set_title("Mesmo passo: Euler se afasta da curva, RK4 fica em cima dela")
    ax.grid(True, alpha=0.3)
    ax.legend()
    salvar(figura, "euler_rk4.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_euler_rk4()
    print("Figura salva em outputs/euler_rk4.png")

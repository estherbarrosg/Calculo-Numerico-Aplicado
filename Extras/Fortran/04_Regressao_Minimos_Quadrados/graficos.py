"""
graficos.py

Figura da regressão por mínimos quadrados (reta e exponencial linearizada).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    ajustes.png   (a) ensaio Q x dT com a reta; (b) medições T x t com a exponencial

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 04_Regressao_Minimos_Quadrados):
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



def figura_ajustes():
    """Dados medidos e curvas ajustadas pelo programa em Fortran."""
    delta_t, potencia = ler_colunas(os.path.join("inputs", "ensaio.dat"))
    x_reta, y_reta = ler_colunas(os.path.join(PASTA_DE_SAIDA, "ajuste_linear.dat"))
    tempo, temperatura = ler_colunas(os.path.join("inputs", "medicoes.dat"))
    t_curva, temperatura_curva = ler_colunas(os.path.join(PASTA_DE_SAIDA, "ajuste_exponencial.dat"))
    figura, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.plot(delta_t, potencia, "o", color=CORES[0], label="ensaio")
    ax1.plot(x_reta, y_reta, color=CORES[1], linewidth=ESPESSURA_LINHA, label="reta de mínimos quadrados")
    ax1.set_xlabel(r"$\Delta T$ [K]")
    ax1.set_ylabel("$Q$ [W]")
    ax1.set_title("(a) Caso A: reta $Q = a_0 + hA\\,\\Delta T$")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(tempo, temperatura, "o", color=CORES[0], label="medições")
    ax2.plot(t_curva, temperatura_curva, color=CORES[1], linewidth=ESPESSURA_LINHA,
             label="exponencial ajustada (via ln)")
    ax2.set_xlabel("$t$ [min]")
    ax2.set_ylabel("$T$ [°C]")
    ax2.set_title("(b) Caso B: $T = T_\\infty + \\theta_0 e^{-kt}$")
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    salvar(figura, "ajustes.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_ajustes()
    print("Figura salva em outputs/ajustes.png")

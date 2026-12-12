"""
graficos.py

Figura do aclive máximo x gradiente conjugado (equilíbrio de três molas).

Lê os arquivos gerados pelo programa em Fortran (rode o programa antes) e salva em outputs/:
    convergencia.png   norma do gradiente e deslocamento do bloco 3 por iteração, nos dois métodos

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 02_Gradiente_Conjugado_Molas):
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


DESLOCAMENTO_EXATO_BLOCO3 = 7.2   # x3 exato [mm]: 10 N/50 + 10 N/5 + 10 N/2


def figura_convergencia():
    """Norma do gradiente (a) e deslocamento do bloco 3 (b) a cada iteração."""
    it_aclive, g_aclive, x3_aclive = ler_colunas(os.path.join(PASTA_DE_SAIDA, "historico_aclive.dat"))
    it_conj, g_conj, x3_conj = ler_colunas(os.path.join(PASTA_DE_SAIDA, "historico_conjugado.dat"))
    figura, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    # (a) norma do gradiente; um gradiente exatamente nulo não aparece em escala log
    ax1.semilogy(it_aclive, g_aclive, color=CORES[0], linewidth=ESPESSURA_LINHA,
                 label=f"aclive máximo ({int(it_aclive[-1])} iterações)")
    pontos_conj = [(k, g) for k, g in zip(it_conj, g_conj) if g > 0]
    ax1.semilogy([k for k, _ in pontos_conj], [g for _, g in pontos_conj], "o-", color=CORES[1],
                 linewidth=ESPESSURA_LINHA, label=f"gradiente conjugado ({int(it_conj[-1])} iterações)")
    ax1.axvline(it_conj[-1], color=CORES[1], linestyle=":", alpha=0.8)
    ax1.set_xlabel("iteração")
    ax1.set_ylabel(r"$\|g\| = \|Kx - f\|$ [N]")
    ax1.set_title("(a) Norma do gradiente")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend()

    # (b) deslocamento do bloco 3 indo para o valor exato
    ax2.plot(it_aclive, x3_aclive, color=CORES[0], linewidth=ESPESSURA_LINHA, label="aclive máximo")
    ax2.plot(it_conj, x3_conj, "o-", color=CORES[1], linewidth=ESPESSURA_LINHA, label="gradiente conjugado")
    ax2.axhline(DESLOCAMENTO_EXATO_BLOCO3, color="gray", linestyle="--", label="exato: 7,2 mm")
    ax2.set_xscale("symlog", linthresh=10)
    ax2.set_xlim(left=0)
    ax2.set_xlabel("iteração (escala linear até 10, depois logarítmica)")
    ax2.set_ylabel("deslocamento do bloco 3, $x_3$ [mm]")
    ax2.set_title("(b) Aproximação do deslocamento")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="lower right")
    salvar(figura, "convergencia.png")


# Roda só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    figura_convergencia()
    print("Figura salva em outputs/convergencia.png")

"""
graficos.py

Gera a figura da atividade prática 05b e salva em outputs/:
    sensibilidade_2x2.png : para as configurações A, B e C do nó com duas barras,
                            compara o número de condição da matriz com a
                            amplificação REAL de uma perturbação nas cargas,
                            ||dF|| / ||db||, nas direções vertical e horizontal

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 05_Eliminacao_Gaussiana):
    python graficos.py
"""

import os

import matplotlib.pyplot as plt

from problema_barras import (
    configuracoes_angulares,
    forcas_referencia_2x2,
    montar_matriz_2x2,
)
from sistemas_lineares import produto_matriz_vetor, numero_condicao_infinito_2x2
# A configuração e a função de sensibilidade vêm do main_barras.py, para que o
# gráfico use exatamente os mesmos dados da simulação.
from main_barras import perturbacao, variacao_por_perturbacao


def main():
    """Calcula as grandezas de cada configuração e desenha a figura."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    nomes = []
    condicoes = []
    amplificacoes_verticais = []
    amplificacoes_horizontais = []

    # Uma curva de sensibilidade por configuração de ângulos das barras
    for nome, theta1, theta2 in configuracoes_angulares:
        matriz = montar_matriz_2x2(theta1, theta2)
        vetor_b = produto_matriz_vetor(matriz, forcas_referencia_2x2)

        nomes.append(nome.split(":")[0])  # só a letra da configuração: A, B ou C
        condicoes.append(numero_condicao_infinito_2x2(matriz))
        # Amplificação = variação da solução / variação aplicada em b
        amplificacoes_verticais.append(
            variacao_por_perturbacao(matriz, vetor_b, 1, perturbacao) / perturbacao)
        amplificacoes_horizontais.append(
            variacao_por_perturbacao(matriz, vetor_b, 0, perturbacao) / perturbacao)

    posicoes = list(range(len(nomes)))
    largura_barra = 0.26

    plt.figure(figsize=(7.5, 4.8))
    plt.bar([p - largura_barra for p in posicoes], condicoes, largura_barra,
            label="número de condição (limite superior)", color="tab:gray")
    plt.bar(posicoes, amplificacoes_verticais, largura_barra,
            label="amplificação real: perturbação vertical", color="tab:blue")
    plt.bar([p + largura_barra for p in posicoes], amplificacoes_horizontais, largura_barra,
            label="amplificação real: perturbação horizontal", color="tab:orange")

    plt.yscale("log")
    plt.xticks(posicoes, [f"Configuração {nome}" for nome in nomes])
    plt.ylabel(r"$\|\Delta F\| \,/\, \|\Delta b\|$  (escala log)")
    plt.title("Nó com duas barras: condicionamento x sensibilidade real")
    plt.grid(True, axis="y", which="both", alpha=0.3)
    plt.legend(fontsize=8, loc="upper left")
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "sensibilidade_2x2.png"), dpi=150)
    plt.close()

    print("Figura salva em outputs/: sensibilidade_2x2.png")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()

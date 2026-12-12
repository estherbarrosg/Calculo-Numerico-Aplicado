"""
graficos.py

Gera as figuras da atividade prática 03 e salva em outputs/:
    plano_vazoes.png         : curvas F1 = 0 e F2 = 0 no plano (Q1, Q2), as duas
                               soluções e o caminho do Newton-Raphson
    convergencia_sistema.png : maior correção por iteração, para várias
                               estimativas iniciais

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 03_Newton_Sistemas_Tubulacoes):
    python graficos.py
"""

import math
import os

import matplotlib.pyplot as plt

from problema_tubulacoes import (
    funcoes_sistema,
    jacobiana_sistema,
    resistencia_ramo1,
    resistencia_ramo2,
    vazao_total,
    vazoes_analiticas,
)
from metodos_sistemas import newton_raphson_sistema_2x2
# A configuração vem do main.py, para que os gráficos usem exatamente os
# mesmos dados da simulação.
from main import (chute_inicial_ramo1, chute_inicial_ramo2, tolerancia,
                  max_iteracoes, chutes_alternativos)


def main():
    """Resolve o sistema e desenha as figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    # Solução a partir da estimativa inicial do enunciado
    _, _, historico_base, _ = newton_raphson_sistema_2x2(
        funcoes_sistema, jacobiana_sistema, chute_inicial_ramo1, chute_inicial_ramo2,
        tolerancia, max_iteracoes)

    # As duas soluções matemáticas do sistema (física e sem sentido físico)
    solucao_fisica = vazoes_analiticas(sinal=1)
    solucao_nao_fisica = vazoes_analiticas(sinal=-1)

    # ------------------------------------------------------------------
    # Figura 1: plano das vazões (Q1 no eixo x, Q2 no eixo y)
    # ------------------------------------------------------------------
    vazao1_minima = -0.02  # limites do gráfico em Q1 [m^3/s]
    vazao1_maxima = 0.12

    # F1 = 0  ->  Q2 = Q - Q1 (uma reta)
    # F2 = 0  ->  R1*Q1^2 = R2*Q2^2  ->  Q2 = +/- Q1*sqrt(R1/R2) (duas retas pela origem)
    inclinacao_f2 = math.sqrt(resistencia_ramo1 / resistencia_ramo2)
    extremos_q1 = [vazao1_minima, vazao1_maxima]

    plt.figure(figsize=(7, 5))
    plt.plot(extremos_q1, [vazao_total - q1 for q1 in extremos_q1],
             color="tab:blue", label=r"$F_1 = 0$ (conservação da vazão)")
    plt.plot(extremos_q1, [inclinacao_f2 * q1 for q1 in extremos_q1],
             color="tab:green", label=r"$F_2 = 0$ ($h_{L1} = h_{L2}$)")
    plt.plot(extremos_q1, [-inclinacao_f2 * q1 for q1 in extremos_q1],
             color="tab:green")

    # Caminho do Newton-Raphson: aproximações no início de cada iteração
    # mais a solução final
    caminho_q1 = [registro[1] for registro in historico_base]
    caminho_q2 = [registro[2] for registro in historico_base]
    caminho_q1.append(solucao_fisica[0])
    caminho_q2.append(solucao_fisica[1])
    plt.plot(caminho_q1, caminho_q2, "o--", color="tab:orange", markersize=5,
             label="caminho do Newton-Raphson")

    plt.plot(*solucao_fisica, "o", color="tab:red", markersize=9,
             label=f"solução física: Q1 = {solucao_fisica[0]:.5f}, Q2 = {solucao_fisica[1]:.5f}")
    plt.plot(*solucao_nao_fisica, "x", color="black", markersize=9,
             label="solução sem sentido físico (Q2 < 0)")

    plt.axhline(0.0, color="gray", linewidth=0.6)
    plt.axvline(0.0, color="gray", linewidth=0.6)
    plt.xlim(vazao1_minima, vazao1_maxima)
    plt.ylim(-0.075, 0.075)
    plt.xlabel(r"$Q_1$ [m$^3$/s]")
    plt.ylabel(r"$Q_2$ [m$^3$/s]")
    plt.title("Soluções do sistema no plano das vazões")
    plt.grid(True, alpha=0.3)
    plt.legend(fontsize=8, loc="lower left")
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "plano_vazoes.png"), dpi=150)
    plt.close()

    # ------------------------------------------------------------------
    # Figura 2: convergência para várias estimativas iniciais
    # ------------------------------------------------------------------
    plt.figure(figsize=(7, 4.5))
    todos_os_chutes = [(chute_inicial_ramo1, chute_inicial_ramo2)] + chutes_alternativos

    # Roda Newton a partir de cada chute inicial para comparar as trajetórias no plano (Q1, Q2)
    for chute_ramo1, chute_ramo2 in todos_os_chutes:
        _, _, historico, _ = newton_raphson_sistema_2x2(
            funcoes_sistema, jacobiana_sistema, chute_ramo1, chute_ramo2,
            tolerancia, max_iteracoes)
        iteracoes = [registro[0] for registro in historico]
        maiores_correcoes = [max(abs(registro[5]), abs(registro[6])) for registro in historico]
        plt.semilogy(iteracoes, maiores_correcoes, marker="o",
                     label=f"({chute_ramo1:.3f}; {chute_ramo2:.3f})")

    plt.axhline(tolerancia, color="gray", linestyle="--", label="tolerância")
    plt.xlabel("Iteração k")
    plt.ylabel(r"$\max(|\Delta Q_1|, |\Delta Q_2|)$ [m$^3$/s]")
    plt.title("Convergência para diferentes estimativas iniciais $(Q_1; Q_2)$")
    plt.grid(True, which="both", alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "convergencia_sistema.png"), dpi=150)
    plt.close()

    print("Figuras salvas em outputs/: plano_vazoes.png e convergencia_sistema.png")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()

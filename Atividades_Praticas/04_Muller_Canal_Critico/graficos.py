"""
graficos.py

Gera as figuras da atividade prática 04 e salva em outputs/:
    curva_polinomio.png : polinômio f(H) para Q = 20 m^3/s, com as raízes reais
    hc_vs_vazao.png     : profundidade crítica Hc em função da vazão Q

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 04_Muller_Canal_Critico):
    python graficos.py
"""

import os

import matplotlib.pyplot as plt

from problema_canal_trapezoidal import (
    largura_fundo_canal,
    inclinacao_lateral_canal,
    aceleracao_gravidade,
    funcao_polinomial,
)
# A configuração e as funções de cálculo vêm do main.py, para que os gráficos
# usem exatamente os mesmos dados da simulação.
from main import (vazao_teste, chute_inicial, vazoes_varredura,
                  resolver_vazao, varrer_vazoes)

# Aproximações iniciais que levam à raiz negativa (sem sentido físico)
chute_raiz_negativa = (0.1, 0.3, 0.6)


def main():
    """Resolve o problema e desenha as figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    raiz_positiva, _, _ = resolver_vazao(
        vazao_teste, largura_fundo_canal, inclinacao_lateral_canal,
        aceleracao_gravidade, *chute_inicial)
    raiz_negativa, _, _ = resolver_vazao(
        vazao_teste, largura_fundo_canal, inclinacao_lateral_canal,
        aceleracao_gravidade, *chute_raiz_negativa)

    # ------------------------------------------------------------------
    # Figura 1: polinômio f(H) com as duas raízes reais
    # ------------------------------------------------------------------
    profundidade_minima = -2.0  # limites do gráfico [m]
    profundidade_maxima = 2.0
    n_pontos = 400              # quantidade de pontos usados para desenhar a curva
    passo = (profundidade_maxima - profundidade_minima) / (n_pontos - 1)
    profundidades = [profundidade_minima + i * passo for i in range(n_pontos)]
    valores_f = [funcao_polinomial(profundidade, vazao_teste, largura_fundo_canal,
                                   inclinacao_lateral_canal, aceleracao_gravidade)
                 for profundidade in profundidades]

    plt.figure(figsize=(7, 4.5))
    plt.plot(profundidades, valores_f, color="tab:blue", label=r"$f(H)$, $Q = 20$ m$^3$/s")
    plt.axhline(0.0, color="black", linewidth=0.8)
    plt.plot(raiz_positiva.real, 0.0, "o", color="tab:red", markersize=8,
             label=f"raiz admissível: Hc = {raiz_positiva.real:.4f} m")
    plt.plot(raiz_negativa.real, 0.0, "x", color="black", markersize=8,
             label=f"raiz sem sentido físico: H = {raiz_negativa.real:.4f} m")
    plt.ylim(-2500, 2500)
    plt.xlabel("Profundidade H [m]")
    plt.ylabel(r"$f(H)$")
    plt.title("Polinômio de sexta ordem e suas raízes reais")
    plt.grid(True, alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "curva_polinomio.png"), dpi=150)
    plt.close()

    # ------------------------------------------------------------------
    # Figura 2: Hc em função de Q
    # ------------------------------------------------------------------
    varredura = varrer_vazoes(vazoes_varredura)
    vazoes = [resultado[0] for resultado in varredura]
    profundidades_criticas = [resultado[1] for resultado in varredura]

    plt.figure(figsize=(7, 4.5))
    plt.plot(vazoes, profundidades_criticas, marker="o", color="tab:blue")
    plt.xlabel(r"Vazão $Q$ [m$^3$/s]")
    plt.ylabel(r"Profundidade crítica $H_c$ [m]")
    plt.title("Profundidade crítica em função da vazão (b = 4 m, z = 1,5)")
    plt.grid(True, linestyle="--", alpha=0.7)
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "hc_vs_vazao.png"), dpi=150)
    plt.close()

    print("Figuras salvas em outputs/: curva_polinomio.png e hc_vs_vazao.png")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()

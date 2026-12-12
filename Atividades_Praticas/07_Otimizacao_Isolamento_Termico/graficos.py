"""
graficos.py

Gera as figuras da Atividade Prática 07 e salva em outputs/:
    custo_vs_espessura.png        C, C_E e C_I em função da espessura, com o ótimo (itens 3, 4 e 6)
    parabola_e_convergencia.png   primeira parábola da interpolação (item 7) e largura do
                                  intervalo por avaliação de C, nos dois métodos (item 9)
    espessura_otima_vs_preco.png  espessura ótima em função de p_E e de t (itens 10 e 12f)

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 07_Otimizacao_Isolamento_Termico):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt

# Os cálculos vêm do main.py, para que os gráficos usem exatamente os dados do relatório.
from main import (
    tripla_inicial, tolerancia_espessura, max_iteracoes, estudar_precos, estudar_tempos,
)
from metodos_otimizacao import razao_aurea, interpolacao_quadratica, coeficientes_da_parabola
from problema_isolamento import (
    espessura_minima, espessura_maxima, preco_energia_base, tempo_operacao_base,
    custo_de_energia, custo_do_isolante, criar_funcao_custo,
)

# Cores na mesma ordem em todas as figuras (a cor segue a grandeza ou o método)
CORES = ["#257de0", "#f47230", "#00b894"]
ESPESSURA_LINHA = 2.0
PONTOS_DAS_CURVAS = 241          # resolução das curvas desenhadas
PONTOS_DO_ESTUDO_CONTINUO = 25   # pontos da curva contínua dos estudos de p_E e t


def salvar(figura, pasta_de_saida, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, nome_arquivo), dpi=150)
    plt.close(figura)


def malha_de_espessuras(minimo=espessura_minima, maximo=espessura_maxima, n_pontos=PONTOS_DAS_CURVAS):
    """Pontos igualmente espaçados de minimo a maximo (para desenhar curvas)."""
    return [minimo + i * (maximo - minimo) / (n_pontos - 1) for i in range(n_pontos)]


def figura_custo(funcao_custo, espessura_otima, pasta_de_saida):
    """C, C_E e C_I em função de e, com o mínimo marcado."""
    espessuras = malha_de_espessuras()
    figura, ax = plt.subplots(figsize=(8, 5))
    ax.plot(espessuras, [custo_de_energia(e, preco_energia_base, tempo_operacao_base) for e in espessuras],
            color=CORES[1], linewidth=ESPESSURA_LINHA, label="$C_E$ (energia perdida)")
    ax.plot(espessuras, [custo_do_isolante(e) for e in espessuras],
            color=CORES[2], linewidth=ESPESSURA_LINHA, label="$C_I$ (isolante)")
    ax.plot(espessuras, [funcao_custo(e) for e in espessuras],
            color=CORES[0], linewidth=ESPESSURA_LINHA, label="$C = C_E + C_I$")
    ax.plot([espessura_otima], [funcao_custo(espessura_otima)], marker="o", markersize=9,
            markeredgecolor="white", markeredgewidth=2, color=CORES[0], linestyle="none",
            label=f"mínimo: $e$ = {espessura_otima * 1000:.2f} mm")
    ax.set_ylim(0, 60000)    # o trecho e ~ 0 chega a R$ 177 mil e esconderia o mínimo
    ax.set_xlabel("espessura do isolante $e$ (m)")
    ax.set_ylabel("custo total (R$)")
    ax.set_title("Custo de energia, custo de isolante e custo total")
    ax.grid(True, alpha=0.3)
    ax.legend()
    salvar(figura, pasta_de_saida, "custo_vs_espessura.png")


def figura_parabola_e_convergencia(funcao_custo, res_aurea, res_quadratica, res_estrito, pasta_de_saida):
    """Esquerda: C(e) e a primeira parábola. Direita: largura do intervalo x avaliações de C."""
    figura, (ax_parabola, ax_largura) = plt.subplots(1, 2, figsize=(12, 4.8))

    # Primeira parábola: pelos três pontos iniciais
    x1, x2, x3 = tripla_inicial
    f1, f2, f3 = funcao_custo(x1), funcao_custo(x2), funcao_custo(x3)
    d1, a_parabola, b_parabola = coeficientes_da_parabola(x1, f1, x2, f2, x3, f3)
    vertice = -b_parabola / (2.0 * a_parabola)
    espessuras = malha_de_espessuras(0.03, 0.12)
    ax_parabola.plot(espessuras, [funcao_custo(e) for e in espessuras],
                     color=CORES[0], linewidth=ESPESSURA_LINHA, label="$C(e)$")
    ax_parabola.plot(espessuras, [f1 + d1 * (e - x1) + a_parabola * (e - x1) * (e - x2) for e in espessuras],
                     color=CORES[1], linewidth=ESPESSURA_LINHA, linestyle="--", label="1ª parábola")
    ax_parabola.plot([x1, x2, x3], [f1, f2, f3], marker="o", markersize=8, linestyle="none",
                     markeredgecolor="white", markeredgewidth=1.5, color=CORES[2], label="tripla inicial")
    ax_parabola.axvline(vertice, color="gray", linestyle=":", linewidth=1.5,
                        label=f"vértice: {vertice * 1000:.2f} mm")
    ax_parabola.set_ylim(21500, 26500)
    ax_parabola.set_xlabel("espessura $e$ (m)")
    ax_parabola.set_ylabel("custo total (R$)")
    ax_parabola.set_title("Primeira parábola da interpolação quadrática")
    ax_parabola.grid(True, alpha=0.3)
    ax_parabola.legend()

    # Largura do intervalo (b - a ou x3 - x1) depois de cada iteração, contra avaliações de C
    larguras_aurea = [(2, espessura_maxima - espessura_minima)]
    larguras_aurea += [(avaliacoes, b - a) for _, a, b, avaliacoes in res_aurea["historico"]][1:]
    larguras_quadratica = [(3, x3 - x1)] + [(h["avaliacoes"], h["largura"]) for h in res_quadratica["historico"]]
    larguras_estrito = [(3, x3 - x1)] + [(h["avaliacoes"], h["largura"]) for h in res_estrito["historico"]]
    series = [("razão áurea", larguras_aurea, CORES[0]),
              ("interpolação quadrática (para pelo vértice)", larguras_quadratica, CORES[1]),
              ("interpolação quadrática (modo estrito)", larguras_estrito, CORES[2])]
    # As duas versões da interpolação coincidem nas oito primeiras avaliações; a versão que para
    # pelo vértice é desenhada por cima (zorder maior) e o ponto de parada é destacado.
    for ordem, (nome, pontos, cor) in enumerate(series):
        ax_largura.semilogy([p[0] for p in pontos], [p[1] for p in pontos], marker="o", markersize=4,
                            color=cor, linewidth=ESPESSURA_LINHA, label=nome,
                            zorder=3 if ordem == 1 else 2)
    ax_largura.semilogy([larguras_quadratica[-1][0]], [larguras_quadratica[-1][1]], marker="s", markersize=10,
                        markerfacecolor="none", markeredgecolor=CORES[1], markeredgewidth=2, linestyle="none",
                        zorder=4, label="parada pelo vértice")
    ax_largura.axhline(tolerancia_espessura, color="gray", linestyle="--", linewidth=1.5, label="tolerância")
    ax_largura.set_xlabel("avaliações de $C(e)$ acumuladas")
    ax_largura.set_ylabel("largura do intervalo (m)")
    ax_largura.set_title("Redução do intervalo de busca")
    ax_largura.grid(True, which="both", alpha=0.3)
    ax_largura.legend(fontsize=8)
    salvar(figura, pasta_de_saida, "parabola_e_convergencia.png")


def espessura_otima_para(**parametros):
    """Espessura ótima pela razão áurea, para o preço e/ou tempo dados (sem alterar globais)."""
    funcao_custo = criar_funcao_custo(**parametros)
    return razao_aurea(funcao_custo, espessura_minima, espessura_maxima,
                       tolerancia_espessura, max_iteracoes)["ponto_otimo"]


def figura_estudos_parametricos(pasta_de_saida):
    """Espessura ótima em função do preço da energia (esquerda) e do tempo de operação (direita)."""
    figura, (ax_preco, ax_tempo) = plt.subplots(1, 2, figsize=(12, 4.8))

    precos = [0.2 + i * (1.6 - 0.2) / (PONTOS_DO_ESTUDO_CONTINUO - 1) for i in range(PONTOS_DO_ESTUDO_CONTINUO)]
    ax_preco.plot(precos, [1000.0 * espessura_otima_para(preco_energia=p) for p in precos],
                  color=CORES[0], linewidth=ESPESSURA_LINHA, label="razão áurea (curva)")
    estudo_precos = estudar_precos()
    ax_preco.plot([linha["preco"] for linha in estudo_precos],
                  [1000.0 * linha["espessura_otima"] for linha in estudo_precos],
                  marker="o", markersize=8, linestyle="none", markeredgecolor="white", markeredgewidth=1.5,
                  color=CORES[1], label="pontos do item 10")
    ax_preco.set_xlabel("preço da energia $p_E$ (R\\$/kWh)")
    ax_preco.set_ylabel("espessura ótima (mm)")
    ax_preco.set_title("Efeito do preço da energia ($t$ = 30 000 h)")
    ax_preco.grid(True, alpha=0.3)
    ax_preco.legend()

    tempos = [1000.0 + i * (40000.0 - 1000.0) / (PONTOS_DO_ESTUDO_CONTINUO - 1) for i in range(PONTOS_DO_ESTUDO_CONTINUO)]
    ax_tempo.plot(tempos, [1000.0 * espessura_otima_para(tempo_operacao=t) for t in tempos],
                  color=CORES[0], linewidth=ESPESSURA_LINHA, label="razão áurea (curva)")
    estudo_tempos = estudar_tempos()
    ax_tempo.plot([linha["tempo"] for linha in estudo_tempos],
                  [1000.0 * linha["espessura_otima"] for linha in estudo_tempos],
                  marker="o", markersize=8, linestyle="none", markeredgecolor="white", markeredgewidth=1.5,
                  color=CORES[1], label="pontos da questão 12f")
    ax_tempo.set_xlabel("tempo de operação $t$ (h)")
    ax_tempo.set_ylabel("espessura ótima (mm)")
    ax_tempo.set_title("Efeito do tempo de operação ($p_E$ = 0,70 R\\$/kWh)")
    ax_tempo.grid(True, alpha=0.3)
    ax_tempo.legend()
    salvar(figura, pasta_de_saida, "espessura_otima_vs_preco.png")


def main():
    """Calcula o que as figuras precisam (via main.py) e grava os PNGs em outputs/."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    funcao_custo = criar_funcao_custo()
    res_aurea = razao_aurea(funcao_custo, espessura_minima, espessura_maxima, tolerancia_espessura, max_iteracoes)
    res_quadratica = interpolacao_quadratica(funcao_custo, *tripla_inicial, tolerancia_espessura, max_iteracoes, True)
    res_estrito = interpolacao_quadratica(funcao_custo, *tripla_inicial, tolerancia_espessura, max_iteracoes, False)

    figura_custo(funcao_custo, res_aurea["ponto_otimo"], pasta_de_saida)
    figura_parabola_e_convergencia(funcao_custo, res_aurea, res_quadratica, res_estrito, pasta_de_saida)
    figura_estudos_parametricos(pasta_de_saida)
    print("Figuras salvas em", pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
